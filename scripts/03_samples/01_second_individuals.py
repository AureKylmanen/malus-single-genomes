#!/usr/bin/env python3
"""
01_second_individuals.py - replicate-individual validation of the single-genome estimates.

Used for: Second individuals (Supplementary Table: pairs); processing of all further samples.

Question: does a second, independent individual of the same species give the same
genome-wide piN/piS (and piS) as the individual used in the paper?

Each replicate is processed exactly like the original sample of its species:
same reference FASTA and annotation (species_table.tsv), same repeat mask, same
bcftools mpileup | call -c, same het-only filter as 01_het_only_vcf.sh (INFO/DP 5 .. 2x mean depth on
the longest chromosome), same pin_pis.py piN/piS. Duplicates are MARKED
(samtools markdup) but by default NOT skipped by mpileup, because the original
SwarmGenomics runs had no duplicate marking; --dedup gives the deduplicated version
(sensitivity analysis + duplication rate).

Steps
  1. discover   query ENA for all paired-end WGS runs of Malus in every project (taxon 3749;
                or --project ...) and the original runs; --merge keeps an existing candidates.tsv; match samples to the species in species_table.tsv;
                estimate depth; propose one replicate per species.
                -> replicates/candidates.tsv   (EDIT the 'use' column, then run)
                -> replicates/unmatched_names.tsv (scientific names that matched no species)
  2. run        for every row with use = yes. Background by default; resumable.
                --engine swarm (default): your SwarmGenomics script, swarmgenomics_sample.bash
                  (fasterq-dump, Trimmomatic, bwa mem, mpileup -C50 | call -c, repeats.bed,
                  vcftools; same chromosomes as the original) -> 01_het_only_vcf.sh filter (het only, INFO/DP
                  5..2x mean) -> pin_pis.py; duplication rate counted without changing the reads.
                --engine internal: ENA download (md5) -> fastp -> bwa mem | fixmate | sort |
                  markdup -> mpileup -C50 | call -c per chromosome -> mask -> 01_het_only_vcf.sh filter -> pin_pis.py.
  3. compare    original vs replicate: piS, piN/piS with a paired gene-bootstrap CI of the
                difference, hom-ALT/het vs the reference, callable fraction, duplication
                rate, and whether the replicate is the same genotype as the original
                (share of the original's het sites that are also het in the replicate:
                clone ~0.9+, independent individual much lower). Background by default.
                -> replicates/compare/replicate_comparison.tsv, replicate_comparison.png/.pdf
  add           add samples by accession for one species (runs whose ENA organism is just
                'Malus', or from other projects):
                  add --species ioensis --accessions SRR23531235 SRR36479810
                  add --species ioensis --accessions PRJNA293976 --top 4   (deepest 4 of a project)
                appends to candidates.tsv with use = yes (unless flagged); other rows untouched.
  status        progress of every replicate.

Run from the working directory (or --base). Needs pin_pis.py in the same folder as this script.
Tools: bwa or bwa-mem2, samtools >= 1.10, bcftools, tabix, bgzip, fastp (or --trim none),
       curl or wget. Python: pysam, numpy, matplotlib.

Examples
  python3 scripts/03_samples/01_second_individuals.py discover
  #   ... edit replicates/candidates.tsv (use = yes/no) ...
  python3 scripts/03_samples/01_second_individuals.py run --jobs 2 --threads 24
  python3 scripts/03_samples/01_second_individuals.py status
  python3 scripts/03_samples/01_second_individuals.py compare
"""
import argparse
import csv
import datetime as dt
import glob
import gzip
import hashlib
import math
import os
import re
import shutil
import signal
import subprocess
import sys
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT_08 = os.path.join(HERE, "../01_pinpis/pin_pis.py")

# tree grouping (BUSCO species tree)
CORE = {"baccata", "domestica", "floribunda", "halliana", "melliana", "micromalus",
        "prunifolia", "sargentii", "spectabilis", "sylvestris"}
# ENA / USDA names that mean a species in species_table.tsv
SYNONYMS = {"pumila": "domestica"}

ENA_URL = "https://www.ebi.ac.uk/ena/portal/api/filereport"
ENA_SEARCH = "https://www.ebi.ac.uk/ena/portal/api/search"
MALUS_TAXID = "3749"   # NCBI taxonomy: genus Malus
ENA_FIELDS = ["run_accession", "library_name", "sample_accession", "secondary_sample_accession", "sample_title",
              "sample_alias", "scientific_name", "base_count", "read_count", "instrument_model",
              "library_strategy", "library_source", "library_selection", "library_layout",
              "fastq_ftp", "fastq_md5", "fastq_bytes"]
CAND_COLS = ["use", "species", "lineage", "replicate_id", "sample_accession", "sample_title",
             "sample_alias", "scientific_name", "runs", "gbases", "est_depth", "instrument",
             "strategy", "layout", "selection", "fastq_bytes_gb", "original_run", "original_sample",
             "fastq_urls", "fastq_md5", "note"]
MIN_DP = 5
MAXDP_FACTOR = 2
STAGES = ["download", "map", "call", "pinpis"]          # --engine internal
SWARM_STAGES = ["swarm", "call", "pinpis"]             # --engine swarm (default)
ALL_STAGES = ["download", "map", "swarm", "call", "pinpis"]


# ====================================================================== helpers
def now():
    return dt.datetime.now().strftime("%H:%M:%S")


def say(msg, fh=None):
    line = f"[{now()}] {msg}"
    print(line, flush=True)
    if fh:
        fh.write(line + "\n")
        fh.flush()


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, rows, cols):
    tmp = path + ".tmp"
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    os.replace(tmp, path)


def epithet(species):
    return species.replace("Malus_", "")


def lineage_of(species):
    return "core" if epithet(species) in CORE else "outside"


def tool(name, required=True):
    p = shutil.which(name)
    if not p and required:
        raise SystemExit(f"'{name}' not found on PATH")
    return p


def system_curl():
    # conda curl on the server fails with OpenSSL 'unexpected eof' -> prefer system curl
    return "/usr/bin/curl" if os.path.exists("/usr/bin/curl") else shutil.which("curl")


def sh(cmd, log, shell=False, cwd=None):
    """Run a command (list, or string with shell=True + pipefail); log it; raise on failure."""
    show = cmd if shell else " ".join(cmd)
    log.write(f"$ {show}\n")
    log.flush()
    if shell:
        r = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], stdout=log, stderr=subprocess.STDOUT, cwd=cwd)
    else:
        r = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, cwd=cwd)
    if r.returncode != 0:
        raise RuntimeError(f"command failed ({r.returncode}): {show[:200]}")


def out_of(cmd, shell=False):
    if shell:
        return subprocess.run(["bash", "-o", "pipefail", "-c", cmd], capture_output=True, text=True,
                              check=True).stdout
    return subprocess.run(cmd, capture_output=True, text=True, check=True).stdout


def free_gb(path):
    st = os.statvfs(path)
    return st.f_bavail * st.f_frsize / 1e9


def md5sum(path, chunk=1 << 24):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(chunk), b""):
            h.update(b)
    return h.hexdigest()


# ---------------------------------------------------------------- base layout
class Base:
    def __init__(self, base, table, orig_outdir, repdir):
        self.base = os.path.abspath(base)
        self.table_path = os.path.join(self.base, table)
        self.orig_outdir = os.path.join(self.base, orig_outdir)
        self.rep = os.path.join(self.base, repdir)
        os.makedirs(self.rep, exist_ok=True)
        if not os.path.exists(self.table_path):
            raise SystemExit(f"no {self.table_path} (02_run_pinpis_all.py table)")
        self.table = {r["species"]: r for r in read_tsv(self.table_path)}
        hs = os.path.join(self.base, "het_only_summary.tsv")
        self.het = {r["species"]: r for r in read_tsv(hs)} if os.path.exists(hs) else {}

    def included(self):
        return [sp for sp, r in sorted(self.table.items())
                if r["include"].strip().lower() == "yes" and sp.startswith("Malus_")]

    def sp_dir(self, sp):
        return os.path.join(self.base, sp)

    def targets(self, sp):
        f = os.path.join(self.sp_dir(sp), "target_len.lst")
        if not os.path.exists(f):
            raise RuntimeError(f"no {f}")
        with open(f) as fh:
            return [l.split()[0] for l in fh if l.strip()]

    def target_bp(self, sp):
        fai = self.table[sp]["fasta"] + ".fai"
        lens = {}
        with open(fai) as fh:
            for l in fh:
                c = l.split("\t")
                lens[c[0]] = int(c[1])
        return sum(lens.get(c, 0) for c in self.targets(sp))

    def original_allsites(self, sp):
        hits = sorted(glob.glob(os.path.join(self.sp_dir(sp), f"{sp}_*.vcf.gz")))
        return hits[0] if len(hits) == 1 else ""

    def original_run(self, sp):
        a = self.original_allsites(sp)
        if not a:
            return ""
        return os.path.basename(a)[len(sp) + 1:].replace(".vcf.gz", "")


# ====================================================================== discover
def ena_get(url, what):
    curl = system_curl()
    if curl:
        r = subprocess.run([curl, "-sS", "--retry", "5", "--retry-delay", "10", "-m", "900", url],
                           capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError(f"ENA query failed for {what}: {r.stderr.strip()}")
        txt = r.stdout
    else:
        import urllib.request
        txt = urllib.request.urlopen(url, timeout=900).read().decode()
    lines = [l for l in txt.splitlines() if l.strip()]
    if not lines or not lines[0].startswith("run_accession"):
        raise RuntimeError(f"unexpected ENA answer for {what}: {txt[:200]}")
    return list(csv.DictReader(lines, delimiter="\t"))


def ena_query(accession, log=None):
    """All runs of a run / experiment / sample / study accession."""
    url = (f"{ENA_URL}?accession={accession}&result=read_run&fields={','.join(ENA_FIELDS)}"
           f"&format=tsv&download=false&limit=0")
    return ena_get(url, accession)


def ena_search_taxon(taxid):
    """All paired-end WGS runs below a taxon, from every project in ENA/SRA."""
    from urllib.parse import quote
    q = f'tax_tree({taxid}) AND library_strategy="WGS" AND library_layout="PAIRED"'
    url = (f"{ENA_SEARCH}?result=read_run&query={quote(q)}&fields={','.join(ENA_FIELDS)}"
           f"&format=tsv&limit=0")
    return ena_get(url, f"taxon {taxid}")


MATE_PAIR = re.compile(r"(^|[^0-9])\d+(_\d+)?\s*kb", re.I)


def name_to_epithet(sci):
    """'Malus prunifolia' / 'Malus x prunifolia' / 'Malus ×prunifolia' / 'Malus pumila' -> epithet."""
    if not sci.strip().lower().startswith("malus"):
        return ""
    toks = [t.lstrip("×").strip() for t in re.split(r"[\s_]+", sci.strip().lower())[1:]]
    toks = [t for t in toks if t and t not in ("x", "var.", "subsp.")]
    if not toks:
        return ""
    return SYNONYMS.get(toks[0], toks[0])


def build_candidate(B, sp, sample, rr, orig_sp, min_depth, gsize):
    """One candidates.tsv row for the runs rr (ENA filereport rows) of one sample.
    Mate-pair / long-insert libraries (library name like '2_4kb', '8_10kb') are dropped."""
    mp = [r for r in rr if MATE_PAIR.search(r.get("library_name", "") or "")]
    rr = [r for r in rr if r not in mp] or rr
    r0 = rr[0]
    gb = sum(int(r["base_count"] or 0) for r in rr) / 1e9
    if sp not in gsize:
        try:
            gsize[sp] = B.target_bp(sp)
        except Exception:
            gsize[sp] = 0
    depth = gb * 1e9 / gsize[sp] if gsize[sp] else float("nan")
    urls, md5s, nbytes = [], [], 0
    for r in rr:
        fq = [u for u in r["fastq_ftp"].split(";") if u]
        m5 = r["fastq_md5"].split(";") if r["fastq_md5"] else [""] * len(fq)
        by = r["fastq_bytes"].split(";") if r["fastq_bytes"] else ["0"] * len(fq)
        for u, m, b in zip(fq, m5, by):
            if re.search(r"_[12]\.f(ast)?q\.gz$", u):  # paired files only
                urls.append(u if u.startswith(("http", "ftp://", "file://")) else "https://" + u)
                md5s.append(m)
                nbytes += int(b or 0)
    notes = []
    strat = {r["library_strategy"] for r in rr}
    layout = {r["library_layout"] for r in rr}
    sel = {r["library_selection"] for r in rr}
    if strat != {"WGS"}:
        notes.append(f"strategy {','.join(sorted(strat))}")
    if layout != {"PAIRED"}:
        notes.append(f"layout {','.join(sorted(layout))}")
    if sel & {"Hi-C", "other", "ChIP", "unspecified"} and "RANDOM" not in sel:
        notes.append(f"selection {','.join(sorted(sel))}")
    runs = [r["run_accession"] for r in rr]
    if (orig_sp["sample"] and sample == orig_sp["sample"]) or orig_sp["run"] in runs:
        notes.append("same sample as original")
    if mp and all(r in mp for r in rr):
        notes.append("mate-pair libraries only")
    if not urls:
        notes.append("no paired fastq")
    if not math.isnan(depth) and depth < min_depth:
        notes.append(f"depth {depth:.0f}x < {min_depth}")
    return dict(
        use="no", species=sp, lineage=lineage_of(sp), replicate_id=f"{sp}__{sample}",
        sample_accession=sample, sample_title=r0.get("sample_title", ""),
        sample_alias=r0.get("sample_alias", ""), scientific_name=r0["scientific_name"],
        runs=",".join(runs), gbases=f"{gb:.1f}", est_depth=f"{depth:.0f}",
        instrument=",".join(sorted({r["instrument_model"] for r in rr})),
        strategy=",".join(sorted(strat)), layout=",".join(sorted(layout)),
        selection=",".join(sorted(sel)), fastq_bytes_gb=f"{nbytes / 1e9:.1f}",
        original_run=orig_sp["run"], original_sample=orig_sp["sample"],
        fastq_urls=";".join(urls), fastq_md5=";".join(md5s), note="; ".join(notes))


def show_candidates(cands, verbose=True):
    print(f"\n{'use':4s} {'species':22s} {'sample':14s} {'alias / title':34s} {'Gb':>6s} {'depth':>6s}  note")
    for c in cands:
        if c["use"] == "yes" or verbose:
            t = (c["sample_alias"] if c["sample_alias"] and c["sample_alias"] != c["sample_accession"]
                 else c["sample_title"])[:34]
            print(f"{c['use']:4s} {c['species']:22s} {c['sample_accession']:14s} {t:34s} "
                  f"{c['gbases']:>6s} {c['est_depth']:>5s}x  {c['note']}")


def resolve_species(B, name):
    for sp in B.table:
        if name in (sp, epithet(sp)):
            return sp
    raise SystemExit(f"species {name} not in {B.table_path}")


def cmd_add(args):
    """Add replicates by accession (run, sample or project) for one species, e.g. runs whose
    ENA organism is just 'Malus' or that come from other projects."""
    B = Base(args.base, args.table, args.orig_outdir, args.repdir)
    if not args.species or not (args.accessions or args.ena_tsv):
        raise SystemExit("add needs --species and --accessions (runs / samples / projects) or --ena-tsv")
    sp = resolve_species(B, args.species)
    out = os.path.join(B.rep, "candidates.tsv")
    existing = read_tsv(out) if os.path.exists(out) else []
    orig_sp = {"run": B.original_run(sp), "sample": ""}
    if args.ena_tsv:
        rows = [r for f in args.ena_tsv for r in read_tsv(f)]
        if args.accessions:
            acc = set(args.accessions)
            rows = [r for r in rows if acc & {r["run_accession"], r["sample_accession"]}]
        orig_rows = rows
    else:
        rows = []
        for a in args.accessions:
            say(f"ENA: {a}")
            rows += ena_query(a)
        orig_rows = ena_query(orig_sp["run"]) if orig_sp["run"] else []
    for r in orig_rows:
        if r["run_accession"] == orig_sp["run"]:
            orig_sp["sample"] = r["sample_accession"]
    # a project accession returns all its species: keep rows named as this species or just 'Malus'
    ep = epithet(sp)
    skipped = defaultdict(int)
    keep = []
    # explicit run / experiment / sample accessions are taken as given (the user chose them);
    # the name filter only applies to project accessions (PRJ*, SRP/ERP/DRP*)
    is_project = any(re.match(r"^(PRJ|SRP|ERP|DRP)", a) for a in (args.accessions or []))
    for r in rows:
        name = r["scientific_name"].strip()
        if not is_project or name.lower() == "malus" or name_to_epithet(name) == ep:
            keep.append(r)
        else:  # other Malus species and other genera (e.g. Gillenia in PRJNA293976)
            skipped[name] += 1
    if skipped:
        say(f"skipped runs of other species: {dict(skipped)}")
    by_sample = defaultdict(list)
    for r in keep:
        by_sample[r["sample_accession"]].append(r)
    new = [build_candidate(B, sp, s, rr, orig_sp, args.min_depth, {}) for s, rr in by_sample.items()]
    new.sort(key=lambda c: -float(c["gbases"]))
    if args.top:
        new = new[:args.top]
    for c in new:
        c["use"] = "yes" if (not c["note"] or args.force_use) else "no"
    ids = {c["replicate_id"] for c in new}
    merged = [c for c in existing if c["replicate_id"] not in ids] + new
    merged.sort(key=lambda c: (c["lineage"], c["species"], c["use"] != "yes", -float(c["gbases"] or 0)))
    write_tsv(out, merged, CAND_COLS)
    show_candidates(new)
    print(f"\nadded/updated {len(new)} sample(s) for {sp} ({sum(c['use'] == 'yes' for c in new)} with use = yes) -> {out}")
    print("(--force-use sets use = yes despite notes such as low depth; check before running)")


def cmd_discover(args):
    B = Base(args.base, args.table, args.orig_outdir, args.repdir)
    out = os.path.join(B.rep, "candidates.tsv")
    if os.path.exists(out) and not (args.force or args.merge):
        raise SystemExit(f"{out} exists (your edits!). --merge to add new samples and keep your rows, "
                         f"--force to rebuild from scratch")
    existing = read_tsv(out) if (os.path.exists(out) and args.merge) else []
    species = B.included()
    ep2sp = {epithet(s): s for s in species}

    # original runs -> their samples
    orig = {}
    for sp in species:
        orig[sp] = {"run": B.original_run(sp), "sample": ""}
    if args.ena_tsv:
        rows = [r for f in args.ena_tsv for r in read_tsv(f)]
        orig_rows = rows
        src = "local ENA table"
    else:
        rows = []
        if args.project:
            for p in args.project:
                say(f"ENA: project {p}")
                rows += ena_query(p)
            src = ", ".join(args.project)
        else:
            say(f"ENA: all paired-end WGS runs of taxon {args.taxon} (all projects; may take a minute)")
            rows += ena_search_taxon(args.taxon)
            src = f"taxon {args.taxon}, all projects"
        orig_rows = []
        for sp in species:
            if orig[sp]["run"]:
                try:
                    orig_rows += ena_query(orig[sp]["run"])
                except RuntimeError as e:
                    say(f"  WARNING {sp}: {e}")
    seen, uniq = set(), []
    for r in rows:
        if r["run_accession"] not in seen:
            seen.add(r["run_accession"])
            uniq.append(r)
    rows = uniq
    run2sample = {r["run_accession"]: r["sample_accession"] for r in orig_rows + rows}
    for sp in species:
        orig[sp]["sample"] = run2sample.get(orig[sp]["run"], "")
    say(f"{len(rows)} runs ({src})")

    # group runs by sample
    by_sample = defaultdict(list)
    for r in rows:
        by_sample[r["sample_accession"]].append(r)

    gsize = {}
    cands, unmatched = [], defaultdict(lambda: [0, 0.0])
    for sample, rr in by_sample.items():
        r0 = rr[0]
        sp = ep2sp.get(name_to_epithet(r0["scientific_name"]))
        if not sp:
            u = unmatched[r0["scientific_name"]]
            u[0] += 1
            u[1] = max(u[1], sum(int(r["base_count"] or 0) for r in rr) / 1e9)
            continue
        cands.append(build_candidate(B, sp, sample, rr, orig[sp], args.min_depth, gsize))

    # merge: keep the user's rows untouched, add only new samples
    have_ids = {c["replicate_id"] for c in existing}
    cands = [c for c in cands if c["replicate_id"] not in have_ids]
    already = {c["species"] for c in existing if c["use"].strip().lower() == "yes"}
    # propose: deepest eligible per species (only species without a chosen replicate yet)
    eligible = lambda c: not c["note"]
    for sp in species:
        if sp in already:
            continue
        cs = sorted([c for c in cands if c["species"] == sp and eligible(c)],
                    key=lambda c: -float(c["gbases"]))
        for c in cs[:args.max_per_species]:
            c["use"] = "yes"
    new_rows = cands
    cands = existing + cands
    cands.sort(key=lambda c: (c["lineage"], c["species"], c["use"] != "yes", -float(c["gbases"] or 0)))
    write_tsv(out, cands, CAND_COLS)
    write_tsv(os.path.join(B.rep, "unmatched_names.tsv"),
              [dict(scientific_name=k, n_samples=v[0], max_gbases=f"{v[1]:.1f}")
               for k, v in sorted(unmatched.items(), key=lambda kv: -kv[1][0])],
              ["scientific_name", "n_samples", "max_gbases"])

    show_candidates(new_rows if existing else cands, args.verbose)
    if existing:
        print(f"\nmerged: {len(new_rows)} new sample(s) added, your {len(existing)} existing rows kept as they were")
    have = {c["species"] for c in cands if c["use"] == "yes"}
    print(f"\nproposed: {len(have)} species "
          f"({sum(lineage_of(s) == 'core' for s in have)} core, {sum(lineage_of(s) != 'core' for s in have)} outside)")
    print(f"no replicate found: {' '.join(epithet(s) for s in species if s not in have) or '-'}")
    print(f"-> {out}\n   all candidates per species: --verbose, or open the file; set use = yes/no by hand")
    print(f"-> {os.path.join(B.rep, 'unmatched_names.tsv')} (check for synonyms, e.g. 'Malus pumila')")


# ====================================================================== background
def launch_background(args, step):
    logdir = os.path.join(os.path.abspath(args.base), args.repdir, "logs")
    os.makedirs(logdir, exist_ok=True)
    ts = dt.datetime.now().strftime("%Y%m%d_%H%M%S")
    log = os.path.join(logdir, f"{step}_{ts}.log")
    marker = os.path.join(os.path.abspath(args.base), args.repdir, step)
    for ext in (".done", ".failed"):
        if os.path.exists(marker + ext):
            os.remove(marker + ext)
    if os.path.exists(marker + ".running"):
        pid = open(marker + ".running").read().split()[0]
        try:
            os.kill(int(pid), 0)
            raise SystemExit(f"{step} already running (PID {pid}); see {logdir}")
        except (ProcessLookupError, ValueError):
            os.remove(marker + ".running")
    argv = [sys.executable, os.path.abspath(__file__)] + sys.argv[1:] + ["--fg", "--marker", marker]
    with open(log, "w") as fh:
        p = subprocess.Popen(argv, stdout=fh, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                             start_new_session=True, cwd=os.getcwd())
    print(f"{step} started in the background (PID {p.pid}); it keeps running after logout.")
    print(f"  log:    tail -f {log}")
    print(f"  status: python3 {os.path.relpath(__file__)} status" if step == "run" else
          f"  done when {marker}.done exists")
    print(f"  stop:   kill -- -{p.pid}")


def with_marker(fn):
    def wrapped(args):
        if not args.fg:
            return launch_background(args, args.step)
        m = args.marker
        if m:
            with open(m + ".running", "w") as fh:
                fh.write(f"{os.getpid()} {dt.datetime.now().isoformat()}\n")
        try:
            fn(args)
        except BaseException:
            if m:
                os.replace(m + ".running", m + ".failed")
            raise
        if m:
            os.replace(m + ".running", m + ".done")
    return wrapped


# ====================================================================== run
def mapper_for(fasta, choice):
    has_mem2 = os.path.exists(fasta + ".bwt.2bit.64")
    has_bwa = os.path.exists(fasta + ".bwt") and os.path.exists(fasta + ".sa")
    if choice == "bwa-mem2" or (choice == "auto" and has_mem2 and shutil.which("bwa-mem2")):
        return "bwa-mem2", has_mem2
    if choice == "bwa" or (choice == "auto" and has_bwa):
        return "bwa", has_bwa
    if shutil.which("bwa-mem2"):
        return "bwa-mem2", has_mem2
    return "bwa", has_bwa


def reference_for_mapping(B, sp, mapper, have_index, log):
    """Use the existing index next to the reference; otherwise build one in replicates/refindex/."""
    fasta = B.table[sp]["fasta"]
    if have_index:
        return fasta
    d = os.path.join(B.rep, "refindex", sp)
    os.makedirs(d, exist_ok=True)
    link = os.path.join(d, os.path.basename(fasta))
    if not os.path.exists(link):
        os.symlink(fasta, link)
    done = link + f".{mapper}.indexed"
    if not os.path.exists(done):
        say(f"{sp}: building {mapper} index (once per species; can take 1-2 h)", log)
        sh([mapper, "index", link], log)
        open(done, "w").close()
    return link


def repeat_mask(B, sp, mode, log):
    """Return (bcftools -T argument or None, mode used). Cached per species."""
    mdir = os.path.join(B.rep, "masks")
    os.makedirs(mdir, exist_ok=True)
    targets = B.targets(sp)
    if mode == "none":
        return None, "none"
    low_bed = os.path.join(mdir, f"{sp}.lowercase.bed")
    orig_bed = os.path.join(mdir, f"{sp}.original_sites.bed")
    choice_f = os.path.join(mdir, f"{sp}.mask_choice")
    if mode == "auto" and os.path.exists(choice_f):
        mode = open(choice_f).read().strip()
    if mode in ("auto", "lowercase") and not os.path.exists(low_bed):
        import pysam
        fa = pysam.FastaFile(B.table[sp]["fasta"])
        n = 0
        with open(low_bed + ".tmp", "w") as fh:
            for c in targets:
                s = fa.fetch(c)
                for m in re.finditer(r"[a-z]+", s):
                    fh.write(f"{c}\t{m.start()}\t{m.end()}\n")
                    n += m.end() - m.start()
        os.replace(low_bed + ".tmp", low_bed)
        say(f"{sp}: soft-masked (lowercase) bp on target chromosomes: {n:,}", log)
    if mode == "auto":
        low_bp = 0
        with open(low_bed) as fh:
            for l in fh:
                c = l.split("\t")
                low_bp += int(c[2]) - int(c[1])
        het = os.path.join(B.sp_dir(sp), "vcf", "het_only.vcf.gz")
        frac = None
        if low_bp and os.path.exists(het):
            tot = int(out_of(f"bcftools view -H {het} | wc -l", shell=True))
            inm = int(out_of(f"bcftools view -H -T {low_bed} {het} | wc -l", shell=True))
            frac = inm / tot if tot else 0
        if low_bp and frac is not None and frac < 0.01:
            mode = "lowercase"
            say(f"{sp}: original hets inside lowercase mask: {100 * frac:.2f}% -> lowercase mask "
                f"(= SwarmGenomics repeats.bed)", log)
        else:
            mode = "original"
            say(f"{sp}: lowercase mask {'empty' if not low_bp else f'does not match original ({100 * (frac or 0):.1f}% of original hets inside)'}"
                f" -> restrict to sites present in the original all-sites VCF", log)
        with open(choice_f, "w") as fh:
            fh.write(mode + "\n")
    if mode == "lowercase":
        return "^" + low_bed, "lowercase"
    # mode original: intervals of positions present in the original all-sites VCF
    if not os.path.exists(orig_bed):
        allsites = B.original_allsites(sp)
        if not allsites:
            raise RuntimeError(f"{sp}: no original all-sites VCF for --mask original")
        say(f"{sp}: building site mask from {os.path.basename(allsites)} (once; ~10-30 min)", log)
        regions = ",".join(targets)
        awk = ("awk 'BEGIN{OFS=\"\\t\"} {p=$2-1; if($1==c && p<=e){if(p+1>e)e=p+1} "
               "else {if(c!=\"\")print c,s,e; c=$1; s=p; e=p+1}} END{if(c!=\"\")print c,s,e}'")
        sh(f"bcftools query -r {regions} -f '%CHROM\\t%POS\\n' {allsites} | {awk} > {orig_bed}.tmp", log,
           shell=True)
        os.replace(orig_bed + ".tmp", orig_bed)
    return orig_bed, "original"


def stage_download(B, c, rdir, args, log):
    fq = os.path.join(rdir, "fastq")
    os.makedirs(fq, exist_ok=True)
    urls = [u for u in c["fastq_urls"].split(";") if u]
    md5s = c["fastq_md5"].split(";") if c["fastq_md5"] else [""] * len(urls)
    curl, wget = system_curl(), shutil.which("wget")
    for u, m in zip(urls, md5s):
        f = os.path.join(fq, os.path.basename(u))
        if os.path.exists(f + ".ok") and os.path.exists(f):
            continue
        for attempt in range(1, 4):
            if curl:
                sh([curl, "-fL", "-sS", "-C", "-", "--retry", "10", "--retry-delay", "30", "-o", f, u], log)
            elif wget:
                sh([wget, "-c", "-q", "--tries=10", "--waitretry=30", "-O", f, u], log)
            else:
                raise RuntimeError("neither curl nor wget found")
            if not m or args.no_md5:
                break
            got = md5sum(f)
            if got == m:
                break
            say(f"  md5 mismatch for {os.path.basename(f)} (attempt {attempt}); re-downloading", log)
            os.remove(f)
        else:
            raise RuntimeError(f"md5 still wrong after 3 attempts: {f}")
        open(f + ".ok", "w").close()
    return {"n_files": len(urls)}


def pairs_in(rdir, runs):
    fq = os.path.join(rdir, "fastq")
    out = []
    for r in runs:
        r1 = sorted(glob.glob(os.path.join(fq, f"{r}_1.f*q.gz")))
        r2 = sorted(glob.glob(os.path.join(fq, f"{r}_2.f*q.gz")))
        if len(r1) != 1 or len(r2) != 1:
            raise RuntimeError(f"run {r}: expected one _1 and one _2 fastq in {fq}")
        out.append((r, r1[0], r2[0]))
    return out


def parse_markdup(path):
    d = {}
    if os.path.exists(path):
        for l in open(path):
            if ":" in l:
                k, v = l.split(":", 1)
                try:
                    d[k.strip()] = int(v.strip().split()[0])
                except ValueError:
                    pass
    return d


def stage_map(B, c, rdir, args, log, threads):
    sp, rid = c["species"], c["replicate_id"]
    mapper, have = mapper_for(B.table[sp]["fasta"], args.mapper)
    tool(mapper)
    ref = reference_for_mapping(B, sp, mapper, have, log)
    bams = []
    tmp = os.path.join(rdir, "tmp")
    os.makedirs(tmp, exist_ok=True)
    sort_t = max(1, min(8, threads // 4))
    for run, r1, r2 in pairs_in(rdir, c["runs"].split(",")):
        bam = os.path.join(rdir, f"{run}.bam")
        if os.path.exists(bam + ".ok") and os.path.exists(bam):
            bams.append(bam)
            continue
        if args.trim == "fastp":
            t1, t2 = os.path.join(rdir, f"{run}_1.trim.fq.gz"), os.path.join(rdir, f"{run}_2.trim.fq.gz")
            sh(["fastp", "-i", r1, "-I", r2, "-o", t1, "-O", t2, "-w", str(min(16, threads)),
                "-j", os.path.join(rdir, f"{run}.fastp.json"), "-h", os.path.join(rdir, f"{run}.fastp.html")], log)
            r1, r2 = t1, t2
        rg = f"@RG\\tID:{run}\\tSM:{rid}\\tPL:ILLUMINA\\tLB:{c['sample_accession']}"
        stats = os.path.join(rdir, f"{run}.markdup.txt")
        cmd = (f"{mapper} mem -t {threads} -R '{rg}' {ref} {r1} {r2} 2>> {rdir}/{run}.{mapper}.log "
               f"| samtools fixmate -m -u - - "
               f"| samtools sort -u -@ {sort_t} -m 2G -T {tmp}/{run} - "
               f"| samtools markdup -@ {sort_t} -T {tmp}/{run}md -f {stats} - {bam}")
        say(f"  mapping {run} ({mapper}, {threads} threads)", log)
        sh(cmd, log, shell=True)
        open(bam + ".ok", "w").close()
        if args.trim == "fastp" and not args.keep_fastq:
            for f in (r1, r2):
                os.remove(f)
        bams.append(bam)
    final = os.path.join(rdir, f"{rid}.bam")
    if len(bams) == 1:
        os.replace(bams[0], final)
    else:
        sh(["samtools", "merge", "-f", "-@", str(threads), "-o", final] + bams, log)
        for b in bams:
            os.remove(b)
    for b in bams:
        if os.path.exists(b + ".ok"):
            os.remove(b + ".ok")
    sh(["samtools", "index", "-@", str(threads), final], log)
    fs = out_of(["samtools", "flagstat", "-@", str(threads), final])
    with open(os.path.join(rdir, f"{rid}.flagstat.txt"), "w") as fh:
        fh.write(fs)
    # duplication rate over all runs
    tot = defaultdict(int)
    for f in glob.glob(os.path.join(rdir, "*.markdup.txt")):
        for k, v in parse_markdup(f).items():
            tot[k] += v
    reads = tot.get("READ", 0)
    dups = tot.get("DUPLICATE TOTAL", 0)
    mpct = ""
    for l in fs.splitlines():
        if " mapped (" in l and "primary" not in l:
            mpct = l.split("(")[1].split("%")[0]
            break
    if not args.keep_fastq:
        shutil.rmtree(os.path.join(rdir, "fastq"), ignore_errors=True)
    shutil.rmtree(tmp, ignore_errors=True)
    return {"dup_rate": f"{dups / reads:.4f}" if reads else "", "mapped_pct": mpct}


def mean_dp(vcf, region):
    s = n = 0
    p = subprocess.Popen(["bcftools", "query", "-r", region, "-f", "%INFO/DP\n", vcf],
                         stdout=subprocess.PIPE, text=True)
    for l in p.stdout:
        l = l.strip()
        if l and l != ".":
            s += int(l)
            n += 1
    p.wait()
    return round(s / n) if n else 0


def count(cmd):
    return int(out_of(cmd + " | wc -l", shell=True).strip())


def stage_call(B, c, rdir, args, log, threads, out_id, bam):
    sp, rid = c["species"], out_id
    fasta = B.table[sp]["fasta"]
    vdir = os.path.join(rdir, "vcf")
    os.makedirs(vdir, exist_ok=True)
    targets = B.targets(sp)
    targ, mode = repeat_mask(B, sp, args.mask, log)
    ff = "UNMAP,SECONDARY,QCFAIL,DUP" if args.dedup else "UNMAP,SECONDARY,QCFAIL"

    def one(chrom):
        o = os.path.join(vdir, f"{chrom}.allsites.vcf.gz")
        if os.path.exists(o + ".ok"):
            return
        mask = f"| bcftools view -T {targ} -Oz -o {o}" if targ else f"| bcftools view -Oz -o {o}"
        cmd = (f"bcftools mpileup -C50 -f {fasta} -r {chrom} --ff {ff} -a AD,DP -Ou {bam} 2>/dev/null "
               f"| bcftools call -c -Ou {mask}")
        with open(os.path.join(vdir, f"{chrom}.log"), "w") as lg:
            sh(cmd, lg, shell=True)
        open(o + ".ok", "w").close()

    say(f"  calling {len(targets)} chromosomes ({threads} in parallel; mask {mode}; skip {ff})", log)
    with ThreadPoolExecutor(max_workers=max(1, threads)) as ex:
        for f in as_completed([ex.submit(one, ch) for ch in targets]):
            f.result()
    allsites = os.path.join(rdir, f"{rid}.allsites.vcf.gz")
    parts = [os.path.join(vdir, f"{ch}.allsites.vcf.gz") for ch in targets]
    sh(["bcftools", "concat", "--threads", str(min(threads, 8)), "-Oz", "-o", allsites] + parts, log)
    sh(["tabix", "-f", "-p", "vcf", allsites], log)
    for p in parts:
        for f in (p, p + ".ok"):
            if os.path.exists(f):
                os.remove(f)
    info = filter_like_07(B, sp, rdir, allsites, log, threads)
    info.update({"mask": mode, "dedup": "yes" if args.dedup else "no"})
    return info


def filter_like_07(B, sp, rdir, allsites, log, threads, filtered_chr_vcfs=None):
    """Exactly 01_het_only_vcf.sh: concat the biallelic per-chromosome VCFs (or -m2 -M2 of the
    all-sites VCF), mean INFO/DP over all sites of the longest chromosome, het SNPs with
    INFO/DP 5 .. 2x mean. Plus hom-ALT and callable counts."""
    targets = B.targets(sp)
    vdir = os.path.join(rdir, "vcf")
    os.makedirs(vdir, exist_ok=True)
    mdp = mean_dp(allsites, targets[0])
    if not mdp:
        raise RuntimeError("mean depth 0 on the longest chromosome")
    maxdp = mdp * MAXDP_FACTOR
    concat = os.path.join(vdir, "concat.vcf.gz")
    het = os.path.join(vdir, "het_only.vcf.gz")
    if filtered_chr_vcfs:
        sh(f"bcftools concat {' '.join(filtered_chr_vcfs)} -Ou | bcftools sort -T {vdir} -Oz -o {concat}",
           log, shell=True)
    else:
        sh(["bcftools", "view", "-m2", "-M2", "-Oz", "-o", concat, allsites], log)
    sh(["tabix", "-f", "-p", "vcf", concat], log)
    sh(["bcftools", "view", "-v", "snps", "-i",
        f'GT="het" && INFO/DP>={MIN_DP} && INFO/DP<={maxdp}', "-Oz", "-o", het, concat], log)
    sh(["tabix", "-f", "-p", "vcf", het], log)
    regions = ",".join(targets)
    n_het = count(f"bcftools view -H {het}")
    n_concat = count(f"bcftools view -H {concat}")
    n_homalt = count(f"bcftools view -H -i 'GT=\"AA\"' {concat}")
    n_sites = count(f"bcftools view -H -r {regions} {allsites}")
    callable_bp = count(f"bcftools view -H -r {regions} -i 'INFO/DP>={MIN_DP} && INFO/DP<={maxdp}' {allsites}")
    return {"mean_dp": mdp, "max_dp": maxdp, "n_sites_allsites": n_sites, "callable_bp": callable_bp,
            "target_bp": B.target_bp(sp), "n_concat": n_concat, "n_het": n_het, "n_homalt": n_homalt,
            "homalt_het": f"{n_homalt / n_het:.3f}" if n_het else ""}


# ---------------------------------------------------------------- engine: SwarmGenomics script
def swarm_dir(B, rid):
    return os.path.join(B.rep, "swarm", rid)


def stage_swarm(B, c, rdir, args, log, threads):
    """Run the SwarmGenomics replicate script (swarmgenomics_sample.bash) for this individual."""
    sp, rid = c["species"], c["replicate_id"]
    script = args.swarm_script
    if not os.path.exists(script):
        raise RuntimeError(f"SwarmGenomics script not found: {script} (--swarm-script)")
    fasta = B.table[sp]["fasta"]
    ref = fasta + ".gz" if os.path.exists(fasta + ".gz") else fasta
    sdir = swarm_dir(B, rid)
    done_vcf = os.path.join(sdir, f"{rid}_{c['runs'].split(',')[0]}.vcf.gz")
    if os.path.exists(done_vcf) and os.path.exists(done_vcf + ".tbi"):
        say(f"{rid}: SwarmGenomics output already there, not rerunning", log)
    else:
        env = dict(os.environ, SG_WORKDIR=os.path.join(B.rep, "swarm"), THREADS=str(threads),
                   TARGET_LEN_FROM=os.path.join(B.sp_dir(sp), "target_len.lst"),
                   MODULES="0" if args.no_modules else "1", CLEANUP="0" if args.keep_fastq else "1")
        slog = os.path.join(rdir, "swarmgenomics.log")
        say(f"{rid}: SwarmGenomics ({os.path.basename(script)}) on {os.path.basename(ref)}, "
            f"runs {c['runs']}, {threads} threads; log {slog}", log)
        with open(slog, "a") as fh:
            fh.write(f"$ bash {script} {rid} {ref} {c['runs']}\n")
            fh.flush()
            r = subprocess.run(["bash", script, rid, ref, c["runs"]], stdout=fh, stderr=subprocess.STDOUT,
                               env=env, cwd=B.base)
        if r.returncode != 0 or not os.path.exists(done_vcf):
            tail = "".join(open(slog).readlines()[-5:])
            raise RuntimeError(f"SwarmGenomics script failed ({r.returncode}); last lines:\n{tail}")
    return {"swarm_dir": sdir, "allsites": done_vcf}


def dup_stats(bam, threads, tmp, log):
    """Duplication rate of a coordinate-sorted BAM without duplicate marking (does not change it)."""
    os.makedirs(tmp, exist_ok=True)
    stats = os.path.join(tmp, "markdup_stats.txt")
    t = max(1, min(8, threads))
    sh(f"samtools collate -@ {t} -O -u {bam} {tmp}/collate | samtools fixmate -m -u - - "
       f"| samtools sort -u -@ {t} -m 1G -T {tmp}/srt - | samtools markdup -@ {t} -s -f {stats} - /dev/null",
       log, shell=True)
    d = parse_markdup(stats)
    reads, dups = d.get("READ", 0), d.get("DUPLICATE TOTAL", 0)
    shutil.rmtree(tmp, ignore_errors=True)
    return f"{dups / reads:.4f}" if reads else ""


def stage_call_swarm(B, c, rdir, args, log, threads):
    sp, rid = c["species"], c["replicate_id"]
    sdir = swarm_dir(B, rid)
    allsites = os.path.join(sdir, f"{rid}_{c['runs'].split(',')[0]}.vcf.gz")
    files = [os.path.join(sdir, "vcf", f"{ch}_filtered.recode.vcf.gz") for ch in B.targets(sp)]
    miss = [f for f in files if not os.path.exists(f)]
    if miss:
        raise RuntimeError(f"{len(miss)} per-chromosome VCFs missing, e.g. {miss[0]}")
    info = filter_like_07(B, sp, rdir, allsites, log, threads, filtered_chr_vcfs=files)
    for ext in ("", ".tbi"):
        link = os.path.join(rdir, f"{rid}.allsites.vcf.gz{ext}")
        if os.path.lexists(link):
            os.remove(link)
        os.symlink(allsites + ext, link)
    bam = os.path.join(sdir, "bwa.sorted.bam")
    info.update({"mask": "swarmgenomics repeats.bed", "dedup": "no"})
    if os.path.exists(bam):
        fs = out_of(["samtools", "flagstat", "-@", str(min(threads, 8)), bam])
        for l in fs.splitlines():
            if " mapped (" in l and "primary" not in l:
                info["mapped_pct"] = l.split("(")[1].split("%")[0]
                break
        if not args.no_dup_stats:
            say(f"{rid}: duplication rate (samtools markdup -s, reads not changed)", log)
            info["dup_rate"] = dup_stats(bam, threads, os.path.join(rdir, "tmp_dup"), log)
    return info


def stage_pinpis(B, c, rdir, args, log, out_id):
    sp, rid = c["species"], out_id
    outdir = os.path.join(B.rep, "selection")
    os.makedirs(outdir, exist_ok=True)
    het = os.path.join(rdir, "vcf", "het_only.vcf.gz")
    if not os.path.exists(SCRIPT_08):
        raise RuntimeError(f"{SCRIPT_08} not found (needs to be next to this script)")
    sh([sys.executable, SCRIPT_08, "--species", rid, "--fasta", B.table[sp]["fasta"], "--gff",
        B.table[sp]["gff"], "--vcf", het, "--outdir", outdir, "--boot", str(args.boot)], log)
    s = read_tsv(os.path.join(outdir, f"{rid}.pinpis_summary.tsv"))[0]
    return {"piS": s["piS"], "piN_piS": s["piN_piS"]}


def stage_file(rdir, st):
    return os.path.join(rdir, f"{st}.done")


def read_stage(rdir, st):
    f = stage_file(rdir, st)
    if not os.path.exists(f):
        return None
    d = {}
    for l in open(f):
        if "\t" in l:
            k, v = l.rstrip("\n").split("\t", 1)
            d[k] = v
    return d


def write_stage(rdir, st, info):
    with open(stage_file(rdir, st), "w") as fh:
        fh.write(f"finished\t{dt.datetime.now().isoformat(timespec='seconds')}\n")
        for k, v in (info or {}).items():
            fh.write(f"{k}\t{v}\n")


def out_id_of(c, dedup):
    return c["replicate_id"] + ("__dedup" if dedup else "")


def process(B, c, args, threads, redo):
    rid = c["replicate_id"]
    base_dir = os.path.join(B.rep, rid)
    oid = out_id_of(c, args.dedup)
    rdir = os.path.join(B.rep, oid)
    os.makedirs(rdir, exist_ok=True)
    engine_stages = SWARM_STAGES if args.engine == "swarm" else STAGES
    stages = ["call", "pinpis"] if args.dedup else engine_stages
    if args.dedup and args.engine == "swarm":
        raise RuntimeError("--dedup needs --engine internal (the SwarmGenomics BAM has no duplicate "
                           "marking); with --engine swarm the duplication rate is reported instead")
    if args.dedup and read_stage(base_dir, "map") is None:
        raise RuntimeError(f"{rid}: --dedup reuses the BAM of the main run; run without --dedup first")
    if redo:
        if redo not in engine_stages:
            raise SystemExit(f"--redo {redo}: stages of --engine {args.engine} are {engine_stages}")
        for st in engine_stages[engine_stages.index(redo):]:
            if os.path.exists(stage_file(rdir, st)):
                os.remove(stage_file(rdir, st))
    bam = os.path.join(base_dir, f"{rid}.bam")
    with open(os.path.join(rdir, f"{oid}.log"), "a") as log:
        say(f"== {oid} ({c['est_depth']}x, runs {c['runs']}, engine {args.engine})", log)
        prev = os.path.join(rdir, "engine.txt")
        if os.path.exists(prev) and open(prev).read().strip() != args.engine and not redo:
            raise RuntimeError(f"{oid} was started with --engine {open(prev).read().strip()}; "
                               f"use the same engine (or --redo {stages[0]})")
        with open(prev, "w") as fh:
            fh.write(args.engine + "\n")
        for st in stages:
            if read_stage(rdir, st) is not None:
                continue
            if st == "download" and read_stage(rdir, "map") is not None:
                continue
            if st == "download" and not c["fastq_urls"]:
                raise RuntimeError("no fastq URLs")
            say(f"{oid}: {st}", log)
            t0 = time.time()
            if os.path.exists(os.path.join(rdir, f"{st}.failed")):
                os.remove(os.path.join(rdir, f"{st}.failed"))
            try:
                if st == "download":
                    info = stage_download(B, c, rdir, args, log)
                elif st == "map":
                    for f in glob.glob(os.path.join(rdir, "*.bam.ok")):
                        if not os.path.exists(f[:-3]):
                            os.remove(f)
                    try:
                        pairs_in(rdir, c["runs"].split(","))
                    except RuntimeError:
                        say(f"{oid}: fastq not present (deleted after an earlier mapping) -> downloading again", log)
                        stage_download(B, c, rdir, args, log)
                    info = stage_map(B, c, rdir, args, log, threads)
                elif st == "swarm":
                    info = stage_swarm(B, c, rdir, args, log, threads)
                elif st == "call" and args.engine == "swarm":
                    info = stage_call_swarm(B, c, rdir, args, log, threads)
                elif st == "call":
                    info = stage_call(B, c, rdir, args, log, threads, oid, bam)
                else:
                    info = stage_pinpis(B, c, rdir, args, log, oid)
            except Exception as e:
                with open(os.path.join(rdir, f"{st}.failed"), "w") as fh:
                    fh.write(str(e) + "\n")
                say(f"{oid}: {st} FAILED: {e}", log)
                raise
            info["minutes"] = f"{(time.time() - t0) / 60:.0f}"
            write_stage(rdir, st, info)
            say(f"{oid}: {st} done ({info['minutes']} min) "
                f"{dict((k, v) for k, v in info.items() if k != 'minutes')}", log)
    return oid


def selected(B, args):
    path = os.path.join(B.rep, "candidates.tsv")
    if not os.path.exists(path):
        raise SystemExit(f"no {path}; run: discover")
    rows = [r for r in read_tsv(path) if r["use"].strip().lower() == "yes"]
    if args.only:
        rows = [r for r in rows if r["replicate_id"] in args.only or r["species"] in args.only
                or epithet(r["species"]) in args.only or r["sample_accession"] in args.only]
    bad = [r["replicate_id"] for r in rows if r["species"] not in B.table]
    if bad:
        raise SystemExit(f"species not in species_table.tsv: {bad}")
    return rows


def precheck(args, rows, B):
    if args.engine == "swarm":
        need = ["samtools", "bcftools", "tabix", "bgzip", "bwa", "fasterq-dump", "trimmomatic", "vcftools",
                "bedtools"]
        if not args.no_modules:
            need.append("Rscript")
        hint = "(the same tools your SwarmGenomics runs used; activate that environment)"
    else:
        need = ["samtools", "bcftools", "tabix", "bgzip"] + (["fastp"] if args.trim == "fastp" else [])
        hint = "e.g. conda install -c bioconda -c conda-forge bwa samtools bcftools htslib fastp pysam"
    missing = [t for t in need if not shutil.which(t)]
    if args.engine == "internal":
        if not (shutil.which("bwa") or shutil.which("bwa-mem2")):
            missing.append("bwa (or bwa-mem2)")
        if not (system_curl() or shutil.which("wget")):
            missing.append("curl or wget")
    else:
        if not os.path.exists(args.swarm_script):
            missing.append(f"SwarmGenomics replicate script {args.swarm_script} (--swarm-script)")
    try:
        import pysam  # noqa: F401
    except ImportError:
        missing.append("python pysam")
    if missing:
        raise SystemExit("missing: " + ", ".join(missing) + "\n  " + hint)
    v = out_of(["samtools", "--version"]).split()[1]
    if tuple(int(x) for x in re.findall(r"\d+", v)[:2]) < (1, 10):
        raise SystemExit(f"samtools {v} too old (markdup -f needs >= 1.10)")
    for r in rows:
        sp = r["species"]
        for k in ("fasta", "gff"):
            if not os.path.exists(B.table[sp][k]):
                raise SystemExit(f"{sp}: {k} {B.table[sp][k]} not found")
        B.targets(sp)
    if args.dedup:
        return
    if args.engine == "swarm":
        # fasterq-dump writes uncompressed fastq (~3x the .fastq.gz size) + trimmed copies + SAM
        # + uncompressed all-sites VCF while a job runs; ~2x the fastq.gz size stays per replicate (BAM, VCFs)
        pending = [r for r in rows if read_stage(os.path.join(B.rep, r["replicate_id"]), "swarm") is None]
        peak = sorted((float(r["fastq_bytes_gb"] or 0) * 7 for r in pending), reverse=True)[:args.jobs]
        kept = sum(float(r["fastq_bytes_gb"] or 0) * 2 for r in pending)   # BAM + VCFs stay
        need_gb = sum(peak) + kept
        what = (f"peak of {min(args.jobs, len(pending))} running SwarmGenomics job(s) + ~{kept:.0f} GB "
                f"kept for {len(pending)} replicate(s): BAMs and VCFs")
    else:
        pending = [r for r in rows if read_stage(os.path.join(B.rep, r["replicate_id"]), "map") is None]
        need_gb = sum(sorted((float(r["fastq_bytes_gb"] or 0) * 1.9 for r in pending), reverse=True)[:args.jobs])
        what = f"{min(args.jobs, len(pending))} replicate(s) mapping at once"
    fg = free_gb(B.rep)
    print(f"free disk {fg:.0f} GB; ~{need_gb:.0f} GB needed ({what})")
    if fg - need_gb < args.min_free_gb:
        raise SystemExit(f"not enough disk (keep {args.min_free_gb} GB free): lower --jobs or free space")


def _run(args):
    B = Base(args.base, args.table, args.orig_outdir, args.repdir)
    rows = selected(B, args)
    precheck(args, rows, B)
    threads = max(1, args.threads // max(1, args.jobs))
    say(f"{len(rows)} replicate(s), {args.jobs} at a time, {threads} threads each")
    failed = []
    with ThreadPoolExecutor(max_workers=args.jobs) as ex:
        futs = {ex.submit(process, B, r, args, threads, args.redo): r["replicate_id"] for r in rows}
        for f in as_completed(futs):
            rid = futs[f]
            try:
                f.result()
                say(f"OK {rid}")
            except Exception as e:
                failed.append(rid)
                say(f"FAILED {rid}: {e}")
    if failed:
        say(f"failed: {' '.join(failed)} (see replicates/<id>/<id>.log; rerun resumes)")
        raise SystemExit(1)
    say("all replicates done -> next: compare")


cmd_run = with_marker(_run)


def cmd_status(args):
    B = Base(args.base, args.table, args.orig_outdir, args.repdir)
    rows = selected(B, args)
    print(f"{'replicate':42s} " + " ".join(f"{s:>9s}" for s in ALL_STAGES) + "  info")
    for r, oid in ((r, oid) for r in rows for oid in (r["replicate_id"], r["replicate_id"] + "__dedup")
                   if oid == r["replicate_id"] or os.path.isdir(os.path.join(B.rep, oid))):
        rdir = os.path.join(B.rep, oid)
        cells, info = [], ""
        eng_f = os.path.join(rdir, "engine.txt")
        eng = open(eng_f).read().strip() if os.path.exists(eng_f) else args.engine
        used = SWARM_STAGES if eng == "swarm" else STAGES
        for st in ALL_STAGES:
            if st not in used:
                cells.append("")
                continue
            d = read_stage(rdir, st)
            if d is not None:
                cells.append("done")
                if st == "call":
                    info = f"DP {d.get('mean_dp')}, homALT/het {d.get('homalt_het')}"
                    if d.get("dup_rate"):
                        info += f", dup {float(d['dup_rate']) * 100:.1f}%"
                if st == "pinpis":
                    info += f", piN/piS {float(d.get('piN_piS', 'nan')):.3f}"
            elif os.path.exists(os.path.join(rdir, f"{st}.failed")):
                cells.append("FAILED")
            else:
                cells.append("-")
        print(f"{oid:42s} " + " ".join(f"{c:>9s}" for c in cells) + f"  {info}")
    m = os.path.join(B.rep, "run")
    for ext in (".running", ".done", ".failed"):
        if os.path.exists(m + ext):
            print(f"\nrun: {ext[1:]}  ({open(m + ext).read().strip()})")


# ====================================================================== compare
def genes_table(path):
    d = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            d[r["gene"]] = tuple(int(r[k]) for k in ("0fold_het", "0fold_sites", "4fold_het", "4fold_sites"))
    return d


def paired_bootstrap(go, gr, boot, seed=1):
    import numpy as np
    genes = sorted(set(go) & set(gr))
    a = np.array([go[g] for g in genes], dtype=float)
    b = np.array([gr[g] for g in genes], dtype=float)

    def stats(ix):
        A, Bv = a[ix].sum(0), b[ix].sum(0)
        wa = (A[0] / A[1]) / (A[2] / A[3])
        wb = (Bv[0] / Bv[1]) / (Bv[2] / Bv[3])
        return wa, wb, wb - wa, wb / wa, (Bv[2] / Bv[3]) / (A[2] / A[3])

    full = stats(np.arange(len(genes)))
    rng = np.random.default_rng(seed)
    bs = np.array([stats(rng.integers(0, len(genes), len(genes))) for _ in range(boot)])
    lo, hi = np.nanpercentile(bs, [2.5, 97.5], axis=0)
    # per-gene agreement of 4-fold het counts (genes with >= 1 het in either)
    use = (a[:, 2] + b[:, 2]) > 0
    from scipy.stats import spearmanr
    rho = spearmanr(a[use, 2], b[use, 2]).correlation if use.sum() > 10 else float("nan")
    return dict(n_shared_genes=len(genes), w_orig=full[0], w_rep=full[1], diff=full[2],
                diff_lo=lo[2], diff_hi=hi[2], ratio=full[3], ratio_lo=lo[3], ratio_hi=hi[3],
                piS_ratio=full[4], piS_ratio_lo=lo[4], piS_ratio_hi=hi[4], rho_4fold_het=rho)


def het_concordance(orig_het, rep_allsites, maxdp, log):
    """Of the original's het SNPs that are callable in the replicate (DP 5..max), the share
    that is also heterozygous in the replicate."""
    cmd = (f"bcftools view -T {orig_het} -i 'INFO/DP>={MIN_DP} && INFO/DP<={maxdp}' {rep_allsites} "
           f"| bcftools query -f '[%GT]\\n' | sort | uniq -c")
    log.write(f"$ {cmd}\n")
    txt = out_of(cmd, shell=True)
    n = defaultdict(int)
    for l in txt.split("\n"):
        if l.strip():
            k, gt = l.split()
            a = re.split(r"[/|]", gt)
            n["het" if len(set(a)) == 2 else "hom"] += int(k)
    tot = n["het"] + n["hom"]
    return (n["het"] / tot if tot else float("nan")), tot


def orig_callable(B, sp, cache_dir, log):
    f = os.path.join(cache_dir, f"{sp}.original_callable.txt")
    if os.path.exists(f):
        return int(open(f).read().strip())
    allsites = B.original_allsites(sp)
    h = B.het.get(sp, {})
    if not allsites or not h.get("max_dp"):
        return ""
    regions = ",".join(B.targets(sp))
    n = count(f"bcftools view -H -r {regions} -i 'INFO/DP>={MIN_DP} && INFO/DP<={h['max_dp']}' {allsites}")
    with open(f, "w") as fh:
        fh.write(f"{n}\n")
    return n


def classify(conc, orig_ha="", rep_ha=""):
    """Same genotype if the replicate shares most of the original's hets, or if both samples are
    the reference tree itself (hom-ALT/het vs reference ~0). Low-depth replicates miss hets, so
    concordance of a clone can fall to ~0.8 (seen for floribunda/melliana at DP 14-17)."""
    if conc != conc:
        return ""
    try:
        both_ref = float(orig_ha) < 0.02 and float(rep_ha) < 0.02
    except ValueError:
        both_ref = False
    if conc >= 0.75 or both_ref:
        return "same genotype (clone)"
    if conc >= 0.6:
        return "close relative / unclear"
    return "independent individual"


def _compare(args):
    import numpy as np
    B = Base(args.base, args.table, args.orig_outdir, args.repdir)
    rows = selected(B, args)
    cdir = os.path.join(B.rep, "compare")
    os.makedirs(cdir, exist_ok=True)
    sel = os.path.join(B.rep, "selection")
    orig_sum = {}
    allsum = os.path.join(B.orig_outdir, "pinpis_all_species.tsv")
    if os.path.exists(allsum):
        orig_sum = {r["species"]: r for r in read_tsv(allsum)}
    out = []
    log = open(os.path.join(cdir, "compare.log"), "a")

    def one(r, rid):
        sp = r["species"]
        rdir = os.path.join(B.rep, rid)
        call, pin = read_stage(rdir, "call"), read_stage(rdir, "pinpis")
        mp = read_stage(os.path.join(B.rep, r["replicate_id"]), "map") or {}
        if call is None or pin is None:
            say(f"skip {rid}: not finished")
            return None
        og = os.path.join(B.orig_outdir, f"{sp}.pinpis_genes.tsv")
        rg = os.path.join(sel, f"{rid}.pinpis_genes.tsv")
        if not os.path.exists(og):
            say(f"skip {rid}: no original {og}")
            return None
        st = paired_bootstrap(genes_table(og), genes_table(rg), args.boot)
        conc, nconc = het_concordance(os.path.join(B.sp_dir(sp), "vcf", "het_only.vcf.gz"),
                                      os.path.join(rdir, f"{rid}.allsites.vcf.gz"), call["max_dp"], log)
        os_ = read_tsv(os.path.join(B.orig_outdir, f"{sp}.pinpis_summary.tsv"))[0]
        rs = read_tsv(os.path.join(sel, f"{rid}.pinpis_summary.tsv"))[0]
        o = orig_sum.get(sp, {})
        ocall = orig_callable(B, sp, cdir, log) if not args.no_callable else ""
        tbp = int(call["target_bp"])
        res = dict(
            species=sp, lineage=lineage_of(sp), replicate_id=rid, replicate_title=r["sample_title"] or r["sample_alias"],
            original_run=r["original_run"], replicate_runs=r["runs"],
            orig_mean_dp=B.het.get(sp, {}).get("mean_dp", ""), rep_mean_dp=call["mean_dp"],
            rep_dup_rate=mp.get("dup_rate", "") or call.get("dup_rate", ""),
            rep_mapped_pct=mp.get("mapped_pct", "") or call.get("mapped_pct", ""), mask=call["mask"],
            dedup=call["dedup"],
            orig_callable_frac=f"{ocall / tbp:.3f}" if ocall != "" and tbp else "",
            rep_callable_frac=f"{int(call['callable_bp']) / tbp:.3f}" if tbp else "",
            orig_homalt_het=o.get("homalt_het_ratio", ""), rep_homalt_het=call["homalt_het"],
            het_concordance=f"{conc:.3f}", het_concordance_n=nconc,
            relation=classify(conc, o.get("homalt_het_ratio", ""), call["homalt_het"]),
            orig_piS=f"{float(os_['piS']):.5f}", rep_piS=f"{float(rs['piS']):.5f}",
            orig_piN_piS=f"{float(os_['piN_piS']):.4f}", orig_ci=f"{os_['ci_low']}-{os_['ci_high']}",
            rep_piN_piS=f"{float(rs['piN_piS']):.4f}", rep_ci=f"{rs['ci_low']}-{rs['ci_high']}",
            n_shared_genes=st["n_shared_genes"],
            shared_orig_piN_piS=f"{st['w_orig']:.4f}", shared_rep_piN_piS=f"{st['w_rep']:.4f}",
            diff=f"{st['diff']:+.4f}", diff_ci=f"{st['diff_lo']:+.4f} to {st['diff_hi']:+.4f}",
            ratio=f"{st['ratio']:.3f}", ratio_ci=f"{st['ratio_lo']:.3f}-{st['ratio_hi']:.3f}",
            diff_excludes_0="yes" if st["diff_lo"] > 0 or st["diff_hi"] < 0 else "no",
            piS_ratio=f"{st['piS_ratio']:.3f}", piS_ratio_ci=f"{st['piS_ratio_lo']:.3f}-{st['piS_ratio_hi']:.3f}",
            rho_4fold_het=f"{st['rho_4fold_het']:.3f}")
        say(f"{rid}: piN/piS {res['orig_piN_piS']} -> {res['rep_piN_piS']} (diff {res['diff']}, "
            f"{res['diff_ci']}); piS x{res['piS_ratio']}; het concordance {res['het_concordance']} "
            f"({res['relation']})")
        return res

    with ThreadPoolExecutor(max_workers=args.jobs) as ex:
        jobs = [ex.submit(one, r, oid) for r in rows for oid in (r["replicate_id"], r["replicate_id"] + "__dedup")
                if os.path.isdir(os.path.join(B.rep, oid))]
        for f in as_completed(jobs):
            res = f.result()
            if res:
                out.append(res)
    if not out:
        raise SystemExit("nothing to compare yet")
    out.sort(key=lambda r: (r["lineage"], r["species"], r["replicate_id"]))
    cols = list(out[0].keys())
    tsv = os.path.join(cdir, "replicate_comparison.tsv")
    write_tsv(tsv, out, cols)

    # summary lines for the notes / manuscript
    main_rows = [r for r in out if r["dedup"] == "no"]
    indep = [r for r in main_rows if r["relation"] == "independent individual"]
    d = np.array([float(r["diff"]) for r in main_rows]) if main_rows else np.array([np.nan])
    print(f"\n{'replicate':40s} {'relation':12s} {'DP o/r':>9s} {'piS o -> r (xratio)':>28s} "
          f"{'piN/piS o -> r':>16s} {'diff [95% CI]':>28s}")
    for r in out:
        print(f"{r['replicate_id']:40s} {r['relation'][:12]:12s} {r['orig_mean_dp']:>4s}/{r['rep_mean_dp']:<4s} "
              f"{r['orig_piS']:>9s} -> {r['rep_piS']:<8s} (x{r['piS_ratio']}) "
              f"{r['orig_piN_piS']:>7s} -> {r['rep_piN_piS']:<7s} {r['diff']:>8s} [{r['diff_ci']}]")
    print(f"\n|diff| piN/piS: median {np.median(np.abs(d)):.4f}, max {np.max(np.abs(d)):.4f}; "
          f"CI excludes 0 in {sum(r['diff_excludes_0'] == 'yes' for r in main_rows)}/{len(main_rows)}; "
          f"independent individuals: {len(indep)}/{len(main_rows)} (--dedup runs not counted)")
    print(f"core-outside gap in the main data: ~0.057 (core 0.334-0.345, outside 0.378-0.434)")
    # within species: does piN/piS follow piS between individuals? (across species: slope ~ -0.12)
    if len(indep) >= 4:
        dx = np.log10([float(r["rep_piS"]) / float(r["orig_piS"]) for r in indep])
        dy = np.log10([float(r["rep_piN_piS"]) / float(r["orig_piN_piS"]) for r in indep])
        b = float(np.sum(dx * dy) / np.sum(dx * dx))
        rng = np.random.default_rng(1)
        bs = []
        for _ in range(10000):
            i = rng.integers(0, len(dx), len(dx))
            if np.sum(dx[i] ** 2) > 0:
                bs.append(np.sum(dx[i] * dy[i]) / np.sum(dx[i] ** 2))
        lo, hi = np.percentile(bs, [2.5, 97.5])
        print(f"within species (independent pairs, n {len(indep)}): log piN/piS change vs log piS change, "
              f"slope {b:+.3f} (95% bootstrap CI {lo:+.3f} to {hi:+.3f}); piS ratio replicate/original "
              f"{10 ** dx.min():.2f}-{10 ** dx.max():.2f}; SD of log10 piN/piS difference {np.std(dy, ddof=1):.4f}")
    plot_compare(main_rows or out, os.path.join(cdir, "replicate_comparison"))
    print(f"-> {tsv}\n-> {os.path.join(cdir, 'replicate_comparison')}.png/.pdf")


cmd_compare = with_marker(_compare)


def plot_compare(rows, prefix):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    col = {"core": "#2b6cb0", "outside": "#c05621"}
    fig, ax = plt.subplots(1, 2, figsize=(9, 4.2))
    for r in rows:
        c = col[r["lineage"]]
        filled = r["relation"] == "independent individual"
        kw = dict(color=c, mfc=c if filled else "white", mec=c, ms=6, marker="o", ls="none")
        ax[0].plot(float(r["orig_piS"]), float(r["rep_piS"]), **kw)
        lo, hi = (float(x) for x in r["orig_ci"].split("-"))
        rlo, rhi = (float(x) for x in r["rep_ci"].split("-"))
        x, y = float(r["orig_piN_piS"]), float(r["rep_piN_piS"])
        ax[1].errorbar(x, y, xerr=[[x - lo], [hi - x]], yerr=[[y - rlo], [rhi - y]], elinewidth=0.8,
                       capsize=0, **kw)
        for a, (xx, yy) in zip(ax, ((float(r["orig_piS"]), float(r["rep_piS"])), (x, y))):
            a.annotate(epithet(r["species"]), (xx, yy), xytext=(4, 3), textcoords="offset points", fontsize=7,
                       color="#444")
    for a, t, log in zip(ax, ("π$_S$ (4-fold heterozygosity)", "π$_N$/π$_S$"), (True, False)):
        lims = [min(a.get_xlim()[0], a.get_ylim()[0]), max(a.get_xlim()[1], a.get_ylim()[1])]
        a.plot(lims, lims, color="#999", lw=0.8, zorder=0)
        a.set_xlim(lims)
        a.set_ylim(lims)
        if log:
            a.set_xscale("log")
            a.set_yscale("log")
        a.set_xlabel(f"original individual: {t}")
        a.set_ylabel(f"replicate individual: {t}")
        a.spines[["top", "right"]].set_visible(False)
    ax[1].axhspan(0.334, 0.345, color=col["core"], alpha=0.08, zorder=-1)
    ax[1].axhspan(0.378, 0.434, color=col["outside"], alpha=0.08, zorder=-1)
    ax[1].text(0.02, 0.3395, "core range (main data)", transform=ax[1].get_yaxis_transform(), fontsize=6.5,
               color=col["core"], va="center")
    ax[1].text(0.02, 0.406, "outside-core range", transform=ax[1].get_yaxis_transform(), fontsize=6.5,
               color=col["outside"], va="center")
    from matplotlib.lines import Line2D
    h = [Line2D([], [], marker="o", ls="none", color=col["core"], label="core"),
         Line2D([], [], marker="o", ls="none", color=col["outside"], label="outside core"),
         Line2D([], [], marker="o", ls="none", color="#555", mfc="white", label="same genotype / unclear"),
         Line2D([], [], marker="o", ls="none", color="#555", label="independent individual")]
    ax[0].legend(handles=h, frameon=False, fontsize=7, loc="upper left")
    ax[0].set_title("A", loc="left", fontweight="bold")
    ax[1].set_title("B", loc="left", fontweight="bold")
    fig.tight_layout()
    fig.savefig(prefix + ".png", dpi=200)
    fig.savefig(prefix + ".pdf")
    plt.close(fig)


# ====================================================================== main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["discover", "add", "run", "status", "compare"])
    ap.add_argument("--base", default=".", help="malus working dir (default: current dir)")
    ap.add_argument("--table", default="species_table.tsv")
    ap.add_argument("--orig-outdir", default="selection/v2", help="original pin_pis.py/run_pinpis_all.py outputs (relative to --base)")
    ap.add_argument("--repdir", default="replicates")
    ap.add_argument("--only", nargs="+", help="replicate ids, sample accessions, species (Malus_x) or epithets")
    ap.add_argument("--fg", action="store_true", help="run/compare in the foreground")
    ap.add_argument("--marker", help=argparse.SUPPRESS)
    # discover
    ap.add_argument("--project", nargs="+", help="discover: only these projects (default: all projects, "
                    "by taxon)")
    ap.add_argument("--taxon", default=MALUS_TAXID, help="discover: NCBI taxon id searched (default 3749 = Malus)")
    ap.add_argument("--merge", action="store_true", help="discover: keep existing candidates.tsv rows, add new samples")
    ap.add_argument("--ena-tsv", nargs="+", help="use saved ENA filereport TSV(s) instead of querying")
    ap.add_argument("--min-depth", type=float, default=15)
    ap.add_argument("--max-per-species", type=int, default=1)
    ap.add_argument("--verbose", action="store_true")
    # add
    ap.add_argument("--species", help="add: species (Malus_x or epithet) the accessions belong to")
    ap.add_argument("--accessions", nargs="+", help="add: ENA/SRA run, sample or project accessions")
    ap.add_argument("--top", type=int, help="add: keep only the N deepest samples")
    ap.add_argument("--force-use", action="store_true", help="add: use = yes even if flagged (e.g. depth)")
    ap.add_argument("--force", action="store_true")
    # run
    ap.add_argument("--jobs", type=int, default=2, help="replicates processed at the same time")
    ap.add_argument("--threads", type=int, default=max(1, min(24, (os.cpu_count() or 4) - 3)))
    ap.add_argument("--engine", choices=["swarm", "internal"], default="swarm",
                    help="swarm (default): your SwarmGenomics script (swarmgenomics_sample.bash) for download..calling, then 01_het_only_vcf.sh + pin_pis.py; "
                         "internal: built-in fastp/bwa/markdup/per-chromosome calling")
    ap.add_argument("--swarm-script", default=os.path.join(HERE, "swarmgenomics_sample.bash"))
    ap.add_argument("--no-modules", action="store_true",
                    help="swarm: skip nQuire/idxstats/heterozygosity/RoH modules (not needed for piN/piS)")
    ap.add_argument("--no-dup-stats", action="store_true", help="swarm: skip the duplication-rate count")
    ap.add_argument("--mapper", choices=["auto", "bwa", "bwa-mem2"], default="auto")
    ap.add_argument("--trim", choices=["fastp", "none"], default="fastp")
    ap.add_argument("--mask", choices=["auto", "lowercase", "original", "none"], default="auto",
                    help="auto: soft-mask (as SwarmGenomics) if it matches the original; else sites of the original")
    ap.add_argument("--dedup", action="store_true", help="skip duplicate reads in mpileup (sensitivity run; "
                    "use with a different --repdir)")
    ap.add_argument("--redo", choices=ALL_STAGES, help="redo from this stage on")
    ap.add_argument("--keep-fastq", action="store_true")
    ap.add_argument("--no-md5", action="store_true")
    ap.add_argument("--min-free-gb", type=float, default=100)
    ap.add_argument("--boot", type=int, default=1000)
    # compare
    ap.add_argument("--no-callable", action="store_true", help="skip callable fraction of the original (slow)")
    args = ap.parse_args()
    {"discover": cmd_discover, "add": cmd_add, "run": cmd_run, "status": cmd_status, "compare": cmd_compare}[args.step](args)


if __name__ == "__main__":
    main()
