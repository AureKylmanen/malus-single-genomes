#!/usr/bin/env python3
"""
02_orthogroups_constraint_go.py - is the outside-core vs core piN/piS shift spread evenly across genes,
or concentrated in particular gene categories (GO terms, gene families, constraint bins)?

Used for: OrthoFinder orthogroups; lineage difference by constraint class and GO term (Supplementary Note S4).

Steps (Run from the working directory; output in category/)
  orthofinder, repair and divergence run in the BACKGROUND by default (detached, survive logout):
  the command returns at once and prints the log (category/logs/<step>_<time>.log) and a status
  file category/logs/<step>.running -> .done / .failed. Add --fg to run in the terminal.
  --threads defaults to cores - 3 (max 24); more than the machine has is refused.

  orthofinder  OrthoFinder on tree/<sp>.faa (longest valid CDS per gene from `01_species_tree.py extract`,
               same gene IDs as the pin_pis.py per-gene tables) -> category/Orthogroups.tsv
               --outgroup (Pyrus) is always included, even with include = no in species_table.
               Refuses to start with < --min-free-gb free disk. If OrthoFinder fails, the
               DIAMOND result files are checked automatically.
  check-blast  scan the newest OrthoFinder WorkingDirectory (or --wd) for damaged/missing
               Blast*_*.txt.gz files (quick, foreground). A file cut off mid-line gives
               "IndexError: list index out of range" in blast_file_processor.GetBLAST6Scores.
  repair       re-run DIAMOND only for damaged/missing pairs (same command as OrthoFinder,
               from its config.json), then restart OrthoFinder from the saved results (-b).
               Avoids redoing all n^2 searches.
  divergence   per orthogroup: dN, dS, dN/dS between --ref and --outgroup (MAFFT protein
               alignment, back-translated, Nei-Gojobori 1986 + Jukes-Cantor)
               -> category/divergence_<ref>_<outgroup>.tsv
               This is gene constraint measured from DIVERGENCE, independent of the polymorphism
               data being tested (binning on piN/piS itself would be circular).
  test         per-category lineage shift with an orthogroup-permutation null, TSV + forest plot

Categories for `test` (one source per run, --tag names the output):
  --go FILE        eggNOG-mapper *.emapper.annotations run on tree/<--go-ref>.faa (GOs column);
                   terms with --min-size..--max-size orthogroups are tested; --obo go-basic.obo
                   adds term names. Terms overlap -> each is tested against all other orthogroups.
  --catfile FILE   two columns: id <tab> category; id = orthogroup ID or a gene ID of --go-ref.
                   Any list works (NLRs from NLR-Annotator, Pfam families, KEGG pathways ...).
  --constraint FILE  divergence table from the divergence step; orthogroups split into --bins
                   quantile bins of divergence dN/dS (disjoint partition).

Statistic
  Species s, gene set C: omega_sC = ((0fold_het + 0.5)/0fold_sites) / ((4fold_het + 0.5)/4fold_sites),
  summed over the orthogroups in C (ratio of sums, as in pin_pis.py and 03_gene_sets.py).
  Lineage shift  L_C = mean_{s in outside} log omega_sC - mean_{s in core} log omega_sC
  (species weighted equally). exp(L_C) = outside/core omega ratio; genome-wide ~1.12.
  D_C = L_C - L_rest, rest = all other tested orthogroups: does C shift more (D > 0) or less
  (D < 0) than the rest of the genome?
  Null: orthogroup labels permuted --perm times. Each orthogroup keeps its counts in all species
  together, so gene-to-gene overdispersion and the cross-species correlation of a gene are kept
  (a binomial GLM would ignore both and give p-values that are far too small).
  Two-sided empirical p, BH q across categories.
  Disjoint partitions (constraint bins, a catfile with one category per id) also get an overall
  heterogeneity test: Q = sum_C n_C (L_C - L_all)^2, permutation p.
  Gene-bootstrap 95% CI on exp(L_C) for plotted categories.
  Caveat: species are not phylogenetically independent; the test asks WHERE in the genome the
  lineage shift sits, the lineage shift itself is tested by pgls.py (PGLS).

Nearly-neutral expectation for constraint bins: the shift should be small in the most constrained
bin (strongly deleterious mutations are purged at any Ne), larger in intermediate bins, and small
again near omega ~ 1 (mutations neutral at any Ne). A category-specific (e.g. NLR) signal is one
that exceeds what its constraint level predicts.

Lineage groups: --groups TSV (species <tab> core|outside), otherwise the tree grouping: Li et al.
2025 clades I+II = core, V-VII = outside, with fusca outside (with komarovii, as in our tree).
Species without a group (e.g. Pyrus) are not used in the test. CHECK the printed assignment.

Examples
  python3 02_orthogroups_constraint_go.py orthofinder                 # background, cores - 3 threads
  python3 02_orthogroups_constraint_go.py check-blast                 # after a failed run
  python3 02_orthogroups_constraint_go.py repair                      # background
  python3 02_orthogroups_constraint_go.py divergence --ref Malus_domestica --outgroup Pyrus_betulifolia
  python3 02_orthogroups_constraint_go.py test --constraint category/divergence_Malus_domestica_Pyrus_betulifolia.tsv --tag constraint
  python3 02_orthogroups_constraint_go.py test --go domestica.emapper.annotations --obo go-basic.obo --tag go
  python3 02_orthogroups_constraint_go.py test --catfile nlr_genes.tsv --tag nlr

Needs numpy, scipy, matplotlib, biopython; orthofinder / mafft on PATH for those steps.
"""
import argparse
import csv
import glob
import gzip
import itertools
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
import zlib
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy import sparse

# Li et al. 2025 Fig. 1c (as in 03_gene_sets.py) + coronaria (clade VII), EXCEPT fusca:
# our fusca (Mansfeld et al. 2023, wild N. American) groups with komarovii outside the core in
# the species tree -> main "tree grouping", 10 core vs 8 outside.
# Li et al. labels (fusca in core): pass --groups.
CLADE = {"domestica": "I", "fusca": "V", "sylvestris": "I", "spectabilis": "I", "melliana": "I",
         "micromalus": "I", "sieversii": "I", "orientalis": "I", "zumi": "I",
         "baccata": "II", "prunifolia": "II", "halliana": "II", "sargentii": "II", "floribunda": "II",
         "mandshurica": "II", "komarovii": "V", "yunnanensis": "VI", "honanensis": "VI",
         "ombrophila": "VI", "ioensis": "VII", "doumeri": "VII", "florentina": "VII", "coronaria": "VII"}
CORE_CLADES, OUTSIDE_CLADES = {"I", "II"}, {"V", "VI", "VII"}


def clean_id(g):
    """Gene ID as written to tree/<sp>.faa by 01_species_tree.py extract."""
    return re.sub(r"[^A-Za-z0-9_.-]", "_", g.replace("gene-", ""))


def species_list(args):
    with open(os.path.join(args.base, args.table)) as fh:
        return [r["species"] for r in csv.DictReader(fh, delimiter="\t") if r["include"].strip().lower() == "yes"]


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            elif line:
                buf.append(line)
    if name:
        seqs[name] = "".join(buf)
    return seqs


def read_orthogroups(path):
    """OrthoFinder Orthogroups.tsv -> {og: {species: [genes]}}."""
    ogs = {}
    with open(path) as fh:
        rd = csv.reader(fh, delimiter="\t")
        header = next(rd)
        sps = header[1:]
        for row in rd:
            d = {}
            for sp, cell in zip(sps, row[1:]):
                genes = [g.strip() for g in cell.split(",") if g.strip()]
                if genes:
                    d[sp] = genes
            ogs[row[0]] = d
    return ogs


# ================================================================== orthofinder
DIAMOND_DEFAULT = ("diamond blastp --ignore-warnings -d DATABASE -q INPUT -o OUTPUT --more-sensitive "
                   "-p 1 --quiet -e 0.001 --compress 1")   # OrthoFinder 2.5.x config.json


def find_orthofinder():
    of = shutil.which("orthofinder") or shutil.which("orthofinder.py")
    if not of:
        sys.exit("orthofinder not on PATH (conda install -c bioconda orthofinder)")
    return of


def preflight(args, need_gb):
    ncpu = os.cpu_count() or 1
    if args.threads > ncpu:
        sys.exit(f"--threads {args.threads} > {ncpu} cores on this machine; use at most {max(1, ncpu - 2)}")
    free = shutil.disk_usage(args.out).free / 1e9
    print(f"  cores {ncpu}, using {args.threads}; free disk in {args.out}: {free:.0f} GB")
    if free < need_gb:
        sys.exit(f"only {free:.0f} GB free; need ~{need_gb} GB (a full disk truncates DIAMOND output). "
                 f"Free space or pass --min-free-gb to override.")


def of_input_dir(args):
    inp = os.path.join(args.out, "orthofinder_input")
    os.makedirs(inp, exist_ok=True)
    sps = species_list(args)
    if args.outgroup not in sps:   # Pyrus has include = no for 03_gene_sets.py/pgls.py but is needed here
        sps.append(args.outgroup)
    n = 0
    for sp in sps:
        src = os.path.join(args.base, args.treedir, f"{sp}.faa")
        if not os.path.exists(src):
            print(f"  WARNING: no {src} (run 01_species_tree.py extract); {sp} left out")
            continue
        dst = os.path.join(inp, f"{sp}.faa")
        if os.path.lexists(dst):
            os.remove(dst)
        os.symlink(src, dst)
        n += 1
    for f in glob.glob(os.path.join(inp, "*.faa")):
        if os.path.basename(f)[:-4] not in sps:
            print(f"  removing stale {f}")
            os.remove(f)
    print(f"  {n} proteomes in {inp}")
    return inp


def latest_wd(args):
    if args.wd:
        return os.path.abspath(args.wd)
    wds = glob.glob(os.path.join(args.out, "orthofinder_input", "OrthoFinder", "Results_*", "WorkingDirectory"))
    wds = [w for w in wds if glob.glob(os.path.join(w, "Blast*_*.txt.gz"))]
    if not wds:
        sys.exit("no OrthoFinder WorkingDirectory with Blast files found (give --wd)")
    return max(wds, key=os.path.getmtime)


def _check_one(path):
    """-> (path, problem or None)."""
    size = os.path.getsize(path)
    if size == 0:
        return path, "empty file (0 bytes)"
    n = 0
    try:
        with gzip.open(path, "rt") as fh:
            for line in fh:
                n += 1
                c = line.rstrip("\n").split("\t")
                if len(c) < 12 or "_" not in c[0] or "_" not in c[1]:
                    return path, f"broken line {n} ({len(c)} columns; file {size:,} bytes)"
                float(c[10]), float(c[11])
    except (EOFError, OSError, zlib.error) as e:
        return path, f"truncated gzip after {n} lines ({type(e).__name__}; file {size:,} bytes)"
    except ValueError:
        return path, f"broken number on line {n} (file {size:,} bytes)"
    return path, None


def scan_blast(wd, threads):
    files = sorted(glob.glob(os.path.join(wd, "Blast*_*.txt.gz")))
    nsp = len(glob.glob(os.path.join(wd, "Species*.fa")))
    expected = {f"Blast{i}_{j}.txt.gz" for i in range(nsp) for j in range(nsp)}
    missing = sorted(expected - {os.path.basename(f) for f in files})
    with ProcessPoolExecutor(max_workers=threads) as ex:
        bad = [(p, why) for p, why in ex.map(_check_one, files) if why]
    print(f"  {wd}\n  {nsp} species, {len(files)}/{len(expected)} Blast files present, "
          f"{len(bad)} damaged, {len(missing)} missing")
    for p, why in bad:
        print(f"    damaged: {os.path.basename(p)}  {why}")
    for m in missing[:20]:
        print(f"    missing: {m}")
    return [os.path.basename(p) for p, _ in bad] + missing


def diamond_cmd_template(of):
    """search_cmd from OrthoFinder's config.json (same settings as the original run)."""
    d = os.path.dirname(os.path.realpath(of))
    for c in (os.path.join(d, "config.json"), os.path.join(d, "scripts_of", "config.json"),
              os.path.join(os.path.dirname(d), "config.json")):
        if os.path.exists(c):
            try:
                with open(c) as fh:
                    cmd = json.load(fh)["diamond"]["search_cmd"]
                print(f"  DIAMOND command from {c}")
                return cmd
            except (KeyError, ValueError):
                pass
    print("  config.json not found; using OrthoFinder 2.5.x default DIAMOND command")
    return DIAMOND_DEFAULT


def diamond_selftest(of, faa, workdir):
    """Run OrthoFinder's DIAMOND command on 300 proteins with and without --compress and compare.
    DIAMOND 0.9.19 (bioconda, 2018) writes broken .gz output (leading garbage, half lines, lost hits),
    which OrthoFinder reports as IndexError in GetBLAST6Scores."""
    dmd = shutil.which("diamond")
    if not dmd:
        sys.exit("diamond not on PATH")
    v = subprocess.run([dmd, "version"], capture_output=True, text=True).stdout.strip()
    print(f"  {v} ({dmd})")
    tdir = os.path.join(workdir, "diamond_selftest")
    shutil.rmtree(tdir, ignore_errors=True)
    os.makedirs(tdir)
    seqs = read_fasta(faa)
    q = os.path.join(tdir, "q.fa")
    with open(q, "w") as fh:
        for i, k in enumerate(list(seqs)[:300]):
            fh.write(f">0_{i}\n{seqs[k]}\n")
    db = os.path.join(tdir, "db")
    subprocess.run([dmd, "makedb", "--in", q, "-d", db], capture_output=True, check=True)
    template = diamond_cmd_template(of)
    out_c, out_p = os.path.join(tdir, "c.txt"), os.path.join(tdir, "p.txt")
    for out, extra in ((out_c, []), (out_p, ["--compress", "0"])):
        cmd = [x for x in template.replace("DATABASE", db).replace("INPUT", q).replace("OUTPUT", out).split()]
        if extra:
            i = cmd.index("--compress") if "--compress" in cmd else None
            cmd = cmd[:i] + cmd[i + 2:] if i is not None else cmd
        subprocess.run(cmd, capture_output=True)
    gz = out_c + ".gz" if os.path.exists(out_c + ".gz") else out_c
    problem = _check_one(gz)[1] if gz.endswith(".gz") else "no .gz output"
    n_p = sum(1 for _ in open(out_p)) if os.path.exists(out_p) else -1
    n_c = -1
    if problem is None:
        with gzip.open(gz, "rt") as fh:
            n_c = sum(1 for _ in fh)
        if n_c != n_p:
            problem = f"compressed output has {n_c} hits, uncompressed {n_p}"
    shutil.rmtree(tdir, ignore_errors=True)
    if problem:
        sys.exit(f"DIAMOND self-test FAILED: {problem}.\n  This DIAMOND writes broken compressed output "
                 f"(known for 0.9.19), so OrthoFinder cannot read its results.\n"
                 f"  Fix: conda install -c bioconda -c conda-forge 'diamond>=2.0' (in the env with orthofinder), "
                 f"then start a fresh `orthofinder` run.")
    print(f"  DIAMOND self-test ok ({n_c} hits, compressed = uncompressed)")


def _rerun_pair(job):
    name, wd, template = job
    i, j = re.match(r"Blast(\d+)_(\d+)\.txt", name).groups()
    db = os.path.join(wd, f"diamondDBSpecies{j}")
    q = os.path.join(wd, f"Species{i}.fa")
    out = os.path.join(wd, f"Blast{i}_{j}.txt")
    for f in (out, out + ".gz"):
        if os.path.exists(f):
            os.remove(f)
    # --quiet dropped so DIAMOND's own error messages reach the log
    cmd = [x for x in template.replace("DATABASE", db).replace("INPUT", q).replace("OUTPUT", out).split()
           if x != "--quiet"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    err = " | ".join(l for l in r.stderr.strip().splitlines()[-3:])
    if r.returncode != 0:
        return name, f"diamond exit {r.returncode}: {err}"
    if not os.path.exists(out + ".gz"):
        return name, f"diamond wrote no {os.path.basename(out)}.gz; stderr: {err}"
    why = _check_one(out + ".gz")[1]
    return name, (f"{why}; diamond stderr: {err}" if why else None)


def copy_orthogroups(args, after):
    res = [r for r in glob.glob(os.path.join(args.out, "orthofinder_input", "OrthoFinder", "**",
                                             "Orthogroups", "Orthogroups.tsv"), recursive=True)
           if os.path.getmtime(r) >= after]
    if not res:
        sys.exit("OrthoFinder finished but no new Orthogroups.tsv found")
    src = max(res, key=os.path.getmtime)
    shutil.copy(src, os.path.join(args.out, "Orthogroups.tsv"))
    print(f"  -> {os.path.join(args.out, 'Orthogroups.tsv')} (from {src})")


def run_of(args, of, extra):
    a = max(1, min(args.threads // 4, 8))
    cmd = [of] + extra + ["-t", str(args.threads), "-a", str(a), "-og"]
    print("  " + " ".join(cmd), flush=True)
    t0 = time.time()
    r = subprocess.run(cmd)
    if r.returncode != 0:
        print("\nOrthoFinder failed. Checking DIAMOND result files ...", flush=True)
        try:
            bad = scan_blast(latest_wd(args), args.threads)
        except SystemExit as e:
            print(e)
            bad = []
        if bad:
            print("  -> damaged files usually mean a search was killed (full disk or memory).\n"
                  "     Check `df -h .` and `dmesg -T | grep -i kill`, then run the `repair` step.")
        sys.exit(1)
    copy_orthogroups(args, t0)


def cmd_orthofinder(args):
    of = find_orthofinder()
    preflight(args, args.min_free_gb)
    inp = of_input_dir(args)
    diamond_selftest(of, sorted(glob.glob(os.path.join(inp, "*.faa")))[0], args.out)
    run_of(args, of, ["-f", inp])


def cmd_check_blast(args):
    bad = scan_blast(latest_wd(args), args.threads)
    if bad:
        print("  -> run: python3 02_orthogroups_constraint_go.py repair")


def cmd_repair(args):
    """Redo only the damaged/missing DIAMOND searches, then restart OrthoFinder from the saved results."""
    of = find_orthofinder()
    preflight(args, args.min_free_gb)
    wd = latest_wd(args)
    bad = scan_blast(wd, args.threads)
    if bad:
        diamond_selftest(of, os.path.join(wd, "Species0.fa"), args.out)
        n_all = len(glob.glob(os.path.join(wd, "Species*.fa"))) ** 2
        if len(bad) > n_all / 2:
            print(f"  NOTE: {len(bad)}/{n_all} searches to redo - a fresh `orthofinder` run is about as fast "
                  f"and also rebuilds the DIAMOND databases with the current DIAMOND.")
        template = diamond_cmd_template(of)
        if not shutil.which(template.split()[0]):
            sys.exit(f"{template.split()[0]} not on PATH (it is installed with orthofinder in the same conda env)")
        print(f"  re-running {len(bad)} DIAMOND searches", flush=True)
        failed, done = [], 0
        stop_gb = max(10.0, args.min_free_gb / 5)
        abort = None
        ex = ProcessPoolExecutor(max_workers=args.threads)
        try:
            for name, why in ex.map(_rerun_pair, [(b, wd, template) for b in bad]):
                done += 1
                print(f"    {name}: {'ok' if why is None else 'FAILED ' + why}", flush=True)
                if why:
                    failed.append(name)
                free = shutil.disk_usage(wd).free / 1e9
                if free < stop_gb:
                    abort = f"free disk dropped to {free:.1f} GB (< {stop_gb:.0f} GB)"
                elif done == min(len(bad), args.threads) and len(failed) == done:
                    abort = (f"the first {done} reruns all failed - a systematic problem (disk full, quota, "
                             f"or another OrthoFinder/DIAMOND job writing the same files), not bad luck")
                if abort:
                    break
        finally:
            ex.shutdown(wait=True, cancel_futures=True)
        if abort:
            sys.exit(f"STOPPED: {abort}.\n  Check: df -h {wd}; ps aux | grep -E 'diamond|orthofinder'")
        if failed:
            sys.exit(f"{len(failed)} searches still failing; not starting OrthoFinder")
    else:
        print("  all Blast files intact")
    run_of(args, of, ["-b", wd])


# ================================================================== divergence (NG86)
BASES = "TCAG"
CODONS = [a + b + c for a in BASES for b in BASES for c in BASES]
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODE = dict(zip(CODONS, AA))


def _syn_sites(c):
    s = 0.0
    for i in range(3):
        for b in "ACGT":
            if b != c[i]:
                m = c[:i] + b + c[i + 1:]
                if CODE[m] == CODE[c]:
                    s += 1 / 3
    return s


SYN_SITES = {c: _syn_sites(c) for c in CODONS if CODE[c] != "*"}


def _codon_diffs(c1, c2):
    """(syn, nonsyn) differences averaged over mutational pathways that avoid stop codons."""
    pos = [i for i in range(3) if c1[i] != c2[i]]
    if not pos:
        return 0.0, 0.0
    tot_s = tot_n = 0.0
    npath = 0
    for order in itertools.permutations(pos):
        cur, s, n, ok = c1, 0, 0, True
        for i in order:
            nxt = cur[:i] + c2[i] + cur[i + 1:]
            if CODE[nxt] == "*":
                ok = False
                break
            if CODE[nxt] == CODE[cur]:
                s += 1
            else:
                n += 1
            cur = nxt
        if ok:
            tot_s += s
            tot_n += n
            npath += 1
    if npath == 0:
        return None
    return tot_s / npath, tot_n / npath


DIFFS = {(a, b): _codon_diffs(a, b) for a in SYN_SITES for b in SYN_SITES}


def _jc(p):
    return -0.75 * math.log(1 - 4 * p / 3) if p < 0.75 else float("nan")


def ng86(a, b):
    """Codon-aligned sequences -> codons, S, N, Sd, Nd, dN, dS. Gapped/ambiguous/stop codons skipped."""
    S = N = Sd = Nd = 0.0
    nc = 0
    for i in range(0, min(len(a), len(b)) - 2, 3):
        c1, c2 = a[i:i + 3], b[i:i + 3]
        if c1 not in SYN_SITES or c2 not in SYN_SITES:
            continue
        d = DIFFS[(c1, c2)]
        if d is None:
            continue
        s = (SYN_SITES[c1] + SYN_SITES[c2]) / 2
        S += s
        N += 3 - s
        Sd += d[0]
        Nd += d[1]
        nc += 1
    if S == 0 or N == 0:
        return nc, S, N, Sd, Nd, float("nan"), float("nan")
    return nc, S, N, Sd, Nd, _jc(Nd / N), _jc(Sd / S)


def backtranslate(aln_prot, cds):
    out, i = [], 0
    for x in aln_prot:
        if x == "-":
            out.append("---")
        else:
            out.append(cds[i:i + 3])
            i += 3
    return "".join(out)


def diverge_one(job):
    og, g1, s1, g2, s2, tmpdir = job
    from Bio.Seq import Seq
    p1, p2 = str(Seq(s1).translate()), str(Seq(s2).translate())
    fa = os.path.join(tmpdir, f"{og}.faa")
    with open(fa, "w") as fh:
        fh.write(f">a\n{p1}\n>b\n{p2}\n")
    r = subprocess.run(["mafft", "--auto", "--quiet", "--thread", "1", fa], capture_output=True, text=True)
    os.remove(fa)
    if r.returncode != 0:
        return None
    aln, name = {}, None
    for line in r.stdout.splitlines():
        if line.startswith(">"):
            name = line[1:].strip()
            aln[name] = []
        elif name:
            aln[name].append(line.strip().upper())
    try:
        a = backtranslate("".join(aln["a"]), s1)
        b = backtranslate("".join(aln["b"]), s2)
    except KeyError:
        return None
    return (og, g1, g2) + ng86(a, b)


def cmd_divergence(args):
    if not shutil.which("mafft"):
        sys.exit("mafft not on PATH")
    ogs = read_orthogroups(os.path.join(args.out, "Orthogroups.tsv"))
    cds1 = read_fasta(os.path.join(args.base, args.treedir, f"{args.ref}.cds.fna"))
    cds2 = read_fasta(os.path.join(args.base, args.treedir, f"{args.outgroup}.cds.fna"))
    tmp = os.path.join(args.out, "tmp_div")
    os.makedirs(tmp, exist_ok=True)
    jobs = []
    for og, d in ogs.items():
        a, b = d.get(args.ref, []), d.get(args.outgroup, [])
        if len(a) == 1 and len(b) == 1 and a[0] in cds1 and b[0] in cds2:
            jobs.append((og, a[0], cds1[a[0]], b[0], cds2[b[0]], tmp))
    print(f"  {len(jobs)} orthogroups single-copy in both {args.ref} and {args.outgroup}")
    out = os.path.join(args.out, f"divergence_{args.ref}_{args.outgroup}.tsv")
    n = 0
    with open(out, "w") as fh, ProcessPoolExecutor(max_workers=args.threads) as ex:
        fh.write("og\tref_gene\toutgroup_gene\tcodons\tS\tN\tSd\tNd\tdN\tdS\tomega\n")
        for r in ex.map(diverge_one, jobs, chunksize=50):
            if r is None:
                continue
            og, g1, g2, nc, S, N, Sd, Nd, dN, dS = r
            w = dN / dS if dS and dS > 0 and not math.isnan(dN) else float("nan")
            fh.write(f"{og}\t{g1}\t{g2}\t{nc}\t{S:.2f}\t{N:.2f}\t{Sd:.2f}\t{Nd:.2f}\t{dN:.6f}\t{dS:.6f}\t{w:.5f}\n")
            n += 1
    shutil.rmtree(tmp, ignore_errors=True)
    print(f"  {n} written -> {out}")


# ================================================================== emapper (GO annotation)
def emapper_paths(args):
    em = args.emapper or shutil.which("emapper.py")
    if not em or not os.path.exists(em):
        sys.exit("emapper.py not found. Install eggNOG-mapper in its OWN env (keeps orthofinder 2.5.5 intact):\n"
                 "  conda create -n emapper -c bioconda -c conda-forge eggnog-mapper\n"
                 "then pass --emapper emapper.py")
    dl = os.path.join(os.path.dirname(em), "download_eggnog_data.py")
    return em, dl


EGGNOG_FILES = [  # (download, unpacked file that must exist afterwards, unpack command)
    ("eggnog.db.gz", "eggnog.db", ["gunzip", "-f"]),
    ("eggnog.taxa.tar.gz", "eggnog.taxa.db", ["tar", "-zxf"]),
    ("eggnog_proteins.dmnd.gz", "eggnog_proteins.dmnd", ["gunzip", "-f"]),
]


def download_eggnog(url, data):
    """Fetch the eggNOG-mapper 5.0.2 databases ourselves: download_eggnog_data.py in eggnog-mapper
    <= 2.1.12 still points at eggnogdb.embl.de, which no longer resolves (files moved to
    eggnog5.embl.de). Resumable (wget -c); empty leftovers from failed attempts are removed."""
    for gz, final, unpack in EGGNOG_FILES:
        fpath, gpath = os.path.join(data, final), os.path.join(data, gz)
        if os.path.exists(fpath) and os.path.getsize(fpath) > 1_000_000:
            print(f"  {final}: present ({os.path.getsize(fpath) / 1e9:.1f} GB)")
            continue
        for p in (fpath, gpath):
            if os.path.exists(p) and os.path.getsize(p) == 0:
                os.remove(p)
        print(f"  downloading {url}/{gz}", flush=True)
        r = subprocess.run(["wget", "-c", "-nv", "--progress=dot:giga", "-O", gpath, f"{url}/{gz}"])
        if r.returncode != 0 or not os.path.exists(gpath) or os.path.getsize(gpath) < 1_000_000:
            sys.exit(f"download of {url}/{gz} failed (exit {r.returncode}). Check the URL in a browser; "
                     f"pass another base with --eggnog-url.")
        print(f"  unpacking {gz} ({os.path.getsize(gpath) / 1e9:.1f} GB)", flush=True)
        subprocess.run(unpack + [gpath], cwd=data, check=True)
        if gz.endswith(".tar.gz") and os.path.exists(gpath):
            os.remove(gpath)
        if not os.path.exists(fpath) or os.path.getsize(fpath) < 1_000_000:
            sys.exit(f"{final} missing or tiny after unpacking {gz}")
        print(f"  {final}: {os.path.getsize(fpath) / 1e9:.1f} GB", flush=True)


def cmd_emapper(args):
    """GO annotation of the --go-ref proteins in the tested orthogroups (or all, --emapper-all)."""
    em, dl = emapper_paths(args)
    data = os.path.abspath(args.emapper_data)
    os.makedirs(data, exist_ok=True)
    download_eggnog(args.eggnog_url.rstrip("/"), data)
    ref = args.go_ref
    prot = read_fasta(os.path.join(args.base, args.treedir, f"{ref}.faa"))
    ogs = read_orthogroups(os.path.join(args.out, "Orthogroups.tsv"))
    if args.emapper_all:
        genes = [g for g in prot]
    else:
        sps = species_list(args)
        keep, _, _, _ = build_matrix(args, sps, read_groups(args, sps))
        genes = [ogs[o][ref][0] for o in keep if len(ogs[o].get(ref, [])) == 1]
    outdir = os.path.join(args.out, "emapper")
    os.makedirs(outdir, exist_ok=True)
    faa = os.path.join(outdir, f"{ref}.{'all' if args.emapper_all else 'tested'}.faa")
    with open(faa, "w") as fh:
        for g in genes:
            if g in prot:
                fh.write(f">{g}\n{prot[g].rstrip('*')}\n")
    print(f"  {len(genes)} {ref} proteins -> {faa}", flush=True)
    prefix = os.path.basename(faa)[:-4]
    subprocess.run([em, "-i", faa, "--itype", "proteins", "-m", "diamond", "--cpu", str(args.threads),
                    "--data_dir", data, "-o", prefix, "--output_dir", outdir, "--override"], check=True)
    ann = os.path.join(outdir, f"{prefix}.emapper.annotations")
    n_go = 0
    with open(ann) as fh:
        hdr = None
        for line in fh:
            if line.startswith("#query"):
                hdr = line.lstrip("#").rstrip("\n").split("\t")
            elif hdr and not line.startswith("#"):
                r = dict(zip(hdr, line.rstrip("\n").split("\t")))
                n_go += r.get("GOs", "-") not in ("-", "")
    print(f"  {n_go}/{len(genes)} proteins with GO terms -> {ann}")
    obo = os.path.join(outdir, "go-basic.obo")
    if not os.path.exists(obo):
        try:
            import urllib.request
            urllib.request.urlretrieve("http://purl.obolibrary.org/obo/go/go-basic.obo", obo)
            print(f"  GO term names -> {obo}")
        except Exception as e:
            print(f"  could not download go-basic.obo ({e}); get it from purl.obolibrary.org/obo/go/go-basic.obo")


# ================================================================== test
def read_groups(args, sps):
    groups = {}
    if args.groups:
        with open(args.groups) as fh:
            for line in fh:
                c = line.split()
                if len(c) >= 2 and not line.startswith("#"):
                    groups[c[0]] = c[1].lower()
    else:
        for sp in sps:
            cl = CLADE.get(sp.replace("Malus_", ""))
            if cl in CORE_CLADES:
                groups[sp] = "core"
            elif cl in OUTSIDE_CLADES:
                groups[sp] = "outside"
    bad = {g for g in groups.values() if g not in ("core", "outside")}
    if bad:
        sys.exit(f"--groups: group must be core or outside, got {bad}")
    return groups


def load_pinpis(path):
    out = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out[clean_id(r["gene"])] = (int(r["0fold_het"]), int(r["0fold_sites"]),
                                        int(r["4fold_het"]), int(r["4fold_sites"]))
    return out


def build_matrix(args, sps, groups):
    """X[g, s, :] = (0fold_het, 0fold_sites, 4fold_het, 4fold_sites) for retained orthogroups."""
    ogs = read_orthogroups(os.path.join(args.out, "Orthogroups.tsv"))
    use = [sp for sp in sps if sp in groups]
    data = {}
    for sp in use:
        f = os.path.join(args.base, args.seldir, f"{sp}.pinpis_genes.tsv")
        if not os.path.exists(f):
            print(f"  WARNING: {f} missing; {sp} left out")
            continue
        data[sp] = load_pinpis(f)
    use = [sp for sp in use if sp in data]
    need = max(1, int(math.ceil(args.min_frac * len(use))))
    keep, rows = [], []
    n_multi = n_few = 0
    for og, d in ogs.items():
        if any(len(d.get(sp, [])) > 1 for sp in use):
            n_multi += 1
            continue
        vals = []
        for sp in use:
            g = d.get(sp, [None])[0]
            vals.append(data[sp].get(g, (0, 0, 0, 0)) if g else (0, 0, 0, 0))
        present = sum(1 for v in vals if v[1] > 0 and v[3] > 0)
        if present < need:
            n_few += 1
            continue
        keep.append(og)
        rows.append(vals)
    X = np.array(rows, dtype=float)
    print(f"  orthogroups: {len(ogs)} total, {n_multi} multi-copy in an analysed species, "
          f"{n_few} with counts in < {need}/{len(use)} species, {len(keep)} kept")
    return keep, use, X, ogs


def go_categories(args, ogs, keep):
    ref = args.go_ref
    gene2og = {d[ref][0]: og for og, d in ogs.items() if len(d.get(ref, [])) == 1}
    keepset = set(keep)
    cats = defaultdict(set)
    with open(args.go) as fh:
        header = None
        for line in fh:
            if line.startswith("##"):
                continue
            c = line.rstrip("\n").split("\t")
            if line.startswith("#query"):
                header = [x.lstrip("#") for x in c]
                continue
            if header is None:
                continue
            r = dict(zip(header, c))
            og = gene2og.get(r["query"]) or gene2og.get(clean_id(r["query"]))
            if og is None or og not in keepset:
                continue
            for t in r.get("GOs", "-").split(","):
                if t.startswith("GO:"):
                    cats[t].add(og)
    names = {}
    if args.obo:
        cur = None
        with open(args.obo) as fh:
            for line in fh:
                if line.startswith("id: GO:"):
                    cur = line[4:].strip()
                elif line.startswith("name: ") and cur:
                    names[cur] = line[6:].strip()
                    cur = None
    return cats, names


def file_categories(args, ogs, keep):
    gene2og = {}
    if args.go_ref:
        gene2og = {d[args.go_ref][0]: og for og, d in ogs.items() if len(d.get(args.go_ref, [])) == 1}
    keepset = set(keep)
    cats = defaultdict(set)
    n_unmatched = 0
    with open(args.catfile) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 2:
                continue
            i = c[0]
            og = i if i in ogs else gene2og.get(i) or gene2og.get(clean_id(i))
            if og is None:
                n_unmatched += 1
                continue
            if og in keepset:
                cats[c[1]].add(og)
    if n_unmatched:
        print(f"  {n_unmatched} ids in --catfile matched no orthogroup or {args.go_ref} gene")
    return cats, {}


def read_divergence(path):
    out = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out[r["og"]] = (int(r["codons"]), float(r["S"]), float(r["N"]), float(r["Sd"]), float(r["Nd"]))
    return out


def constraint_categories(args, keep):
    w = pooled_constraint(args, args.constraint, keep)
    if len(w) < args.bins * 30:
        sys.exit(f"only {len(w)} orthogroups with a divergence omega; too few for {args.bins} bins")
    ogl = sorted(w, key=w.get)
    edges = np.quantile([w[o] for o in ogl], np.linspace(0, 1, args.bins + 1))
    cats, names = {}, {}
    chunks = np.array_split(np.array(ogl), args.bins)
    for k, ch in enumerate(chunks, 1):
        lab = f"bin{k:02d}"
        cats[lab] = set(ch)
        lo, hi = w[ch[0]], w[ch[-1]]
        names[lab] = f"dN/dS {lo:.3f}-{hi:.3f}"
    print(f"  {len(w)} orthogroups binned by divergence dN/dS; quantile edges "
          + ", ".join(f"{e:.3f}" for e in edges))
    return cats, names


def strata_for(args, univ_ogs):
    """Constraint stratum (quantile of pooled divergence dN/dS) per universe orthogroup;
    orthogroups without a divergence estimate form their own stratum (-1)."""
    w = pooled_constraint(args, args.strata, set(univ_ogs))
    vals = np.array([w[o] for o in univ_ogs if o in w])
    edges = np.quantile(vals, np.linspace(0, 1, args.strata_bins + 1))[1:-1]
    s = np.array([int(np.searchsorted(edges, w[o], side="right")) if o in w else -1 for o in univ_ogs])
    print(f"  permutations stratified by constraint: {args.strata_bins} quantile strata of divergence dN/dS"
          f"{'' if (s >= 0).all() else f' + {int((s < 0).sum())} orthogroups without divergence (own stratum)'}")
    return s


def stratified_perm(rng, strata):
    idx = np.arange(len(strata))
    out = idx.copy()
    for g in np.unique(strata):
        m = idx[strata == g]
        out[m] = rng.permutation(m)
    return out


def pooled_constraint(args, files, keep):
    """One divergence file, or several pooled per gene (sum of S, N, Sd, Nd over the files, then
    Jukes-Cantor dN/dS). Pooling a core-lineage and an outside-lineage reference (e.g. domestica-Pyrus
    + ioensis-Pyrus) balances the lineage-specific part of the divergence path between the groups."""
    keepset = set(keep)
    tabs = [read_divergence(p) for p in files]
    common = set.intersection(*(set(t) for t in tabs)) & keepset
    if len(tabs) > 1:
        print(f"  pooling {len(tabs)} divergence tables; {len(common)} tested orthogroups in all of them")
    w = {}
    per_file = [dict() for _ in tabs]
    for og in common:
        rows = [t[og] for t in tabs]
        if min(r[0] for r in rows) < args.min_codons:
            continue
        S, N, Sd, Nd = (sum(r[i] for r in rows) for i in (1, 2, 3, 4))
        if S == 0 or N == 0:
            continue
        dN, dS = _jc(Nd / N), _jc(Sd / S)
        if not dS > 0 or math.isnan(dN) or (args.max_ds and dS > args.max_ds):
            continue
        w[og] = dN / dS
        for k, r in enumerate(rows):
            dn, ds = (_jc(r[4] / r[2]) if r[2] else float("nan")), (_jc(r[3] / r[1]) if r[1] else float("nan"))
            if ds > 0:
                per_file[k][og] = dn / ds
    if len(tabs) > 1:
        from scipy.stats import spearmanr
        for a, b in itertools.combinations(range(len(tabs)), 2):
            ogs = [o for o in w if o in per_file[a] and o in per_file[b]]
            rho = spearmanr([per_file[a][o] for o in ogs], [per_file[b][o] for o in ogs])[0]
            print(f"  gene dN/dS, {os.path.basename(files[a])} vs "
                  f"{os.path.basename(files[b])}: Spearman {rho:.3f} (n {len(ogs)})")
    if args.max_ds:
        print(f"  --max-ds {args.max_ds}: orthogroups with ref-outgroup dS above it dropped "
              f"(likely hidden paralogs from the Maleae WGD)")
    return w


def lineage_shift(sums, out_idx, core_idx):
    """sums [..., S, 4] -> L [...]."""
    a, b, c, d = sums[..., 0], sums[..., 1], sums[..., 2], sums[..., 3]
    with np.errstate(divide="ignore", invalid="ignore"):
        lw = np.log((a + 0.5) / b) - np.log((c + 0.5) / d)
    return np.nanmean(lw[..., out_idx], axis=-1) - np.nanmean(lw[..., core_idx], axis=-1)


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)


def cmd_test(args):
    srcs = [x for x in (args.go, args.catfile, args.constraint) if x]
    if len(srcs) != 1:
        sys.exit("give exactly one of --go, --catfile, --constraint")
    sps = species_list(args)
    groups = read_groups(args, sps)
    print("  lineage groups (check!):")
    for g in ("core", "outside"):
        print(f"    {g:8s}: " + ", ".join(s.replace("Malus_", "") for s in sps if groups.get(s) == g))
    nogroup = [s for s in sps if s not in groups]
    if nogroup:
        print(f"    not used: {', '.join(nogroup)}")

    keep, use, X, ogs = build_matrix(args, sps, groups)
    G, S = X.shape[0], X.shape[1]
    out_idx = np.array([i for i, s in enumerate(use) if groups[s] == "outside"])
    core_idx = np.array([i for i, s in enumerate(use) if groups[s] == "core"])
    if len(out_idx) < 2 or len(core_idx) < 2:
        sys.exit("need >= 2 species in each group")

    if args.go:
        cats, names = go_categories(args, ogs, keep)
        disjoint = False
    elif args.catfile:
        cats, names = file_categories(args, ogs, keep)
        allm = [o for v in cats.values() for o in v]
        disjoint = len(allm) == len(set(allm))
    else:
        cats, names = constraint_categories(args, keep)
        disjoint = True

    lo_size = args.min_size
    hi_size = args.max_size if args.max_size else G
    cats = {k: v for k, v in cats.items() if lo_size <= len(v) <= hi_size}
    if not disjoint:  # a term covering (almost) everything has no "rest" to compare with
        cats = {k: v for k, v in cats.items() if G - len(v) >= lo_size}
    if not cats:
        sys.exit("no category within --min-size/--max-size")
    labels = sorted(cats) if disjoint else sorted(cats, key=lambda k: -len(cats[k]))
    og_index = {og: i for i, og in enumerate(keep)}

    # restrict the universe to orthogroups in at least one tested category for disjoint
    # partitions (so "rest" = the other categories); for overlapping sets, the universe is all kept
    if disjoint:
        univ = sorted({og_index[o] for k in labels for o in cats[k]})
    else:
        univ = list(range(G))
    Xu = X[univ]
    pos = {g: i for i, g in enumerate(univ)}
    rr, cc = [], []
    for k, lab in enumerate(labels):
        for o in cats[lab]:
            rr.append(k)
            cc.append(pos[og_index[o]])
    M = sparse.csr_matrix((np.ones(len(rr)), (rr, cc)), shape=(len(labels), len(univ)))
    n_c = np.asarray(M.sum(axis=1)).ravel()
    print(f"  {len(labels)} categories tested ({lo_size}-{hi_size} orthogroups each), "
          f"universe {len(univ)} orthogroups, {'disjoint' if disjoint else 'overlapping'} sets")

    if args.perm < 20 * len(labels):
        print(f"  NOTE: smallest possible p is 1/{args.perm + 1}; with {len(labels)} categories BH q can't "
              f"drop below ~{len(labels) / (args.perm + 1):.2g}. Use --perm >= {20 * len(labels)} for the final run.")
    flat = Xu.reshape(len(univ), S * 4)
    total = flat.sum(axis=0)

    def stats(F):
        cs = (M @ F).reshape(len(labels), S, 4)
        rest = total.reshape(S, 4)[None] - cs
        Lc = lineage_shift(cs, out_idx, core_idx)
        Lr = lineage_shift(rest, out_idx, core_idx)
        return Lc, Lc - Lr

    L_all = lineage_shift(total.reshape(S, 4), out_idx, core_idx)
    Lc, D = stats(flat)
    Q_obs = float(np.sum(n_c * (Lc - L_all) ** 2)) if disjoint else None

    rng = np.random.default_rng(args.seed)
    strata = strata_for(args, [keep[g] for g in univ]) if args.strata else None
    exceed = np.zeros(len(labels))
    q_exceed = 0
    for it in range(args.perm):
        Fp = flat[stratified_perm(rng, strata) if strata is not None else rng.permutation(len(univ))]
        Lp, Dp = stats(Fp)
        exceed += np.abs(Dp) >= np.abs(D) - 1e-12
        if disjoint:
            q_exceed += np.sum(n_c * (Lp - L_all) ** 2) >= Q_obs - 1e-12
        if (it + 1) % 200 == 0:
            print(f"    {it + 1}/{args.perm} permutations")
    p = (exceed + 1) / (args.perm + 1)
    q = bh(p)

    # per-species omega for the whole universe (sanity check against 02_run_pinpis_all.py/gene_sets.py)
    omega_sp = ((total.reshape(S, 4)[:, 0] / total.reshape(S, 4)[:, 1]) /
                (total.reshape(S, 4)[:, 2] / total.reshape(S, 4)[:, 3]))
    print("  per-species piN/piS on the tested orthogroups:")
    for s, w in sorted(zip(use, omega_sp), key=lambda x: x[1]):
        print(f"    {s:28s} {groups[s]:8s} {w:.4f}")
    print(f"  genome-wide outside/core ratio on these orthogroups: {math.exp(L_all):.4f}")

    # bootstrap CIs for plotted categories
    order = np.argsort(p)
    plot_k = list(range(len(labels))) if (disjoint or len(labels) <= args.plot_n) else \
        sorted(set(order[:args.plot_n].tolist()) | set(np.where(q < 0.1)[0].tolist()))
    ci = np.full((len(labels), 2), np.nan)
    members = [M.getrow(k).indices for k in range(len(labels))]
    for k in plot_k:
        idx = members[k]
        bs = np.empty(args.boot)
        for b in range(args.boot):
            sel = idx[rng.integers(0, len(idx), len(idx))]
            bs[b] = lineage_shift(Xu[sel].sum(axis=0), out_idx, core_idx)
        ci[k] = np.exp(np.nanpercentile(bs, [2.5, 97.5]))

    cs_all = (M @ flat).reshape(len(labels), S, 4)
    with np.errstate(divide="ignore", invalid="ignore"):
        lw = np.log((cs_all[..., 0] + 0.5) / cs_all[..., 1]) - np.log((cs_all[..., 2] + 0.5) / cs_all[..., 3])
    gm_core = np.exp(np.nanmean(lw[:, core_idx], axis=1))
    gm_out = np.exp(np.nanmean(lw[:, out_idx], axis=1))

    os.makedirs(args.out, exist_ok=True)
    tsv = os.path.join(args.out, f"category_lineage_{args.tag}.tsv")
    with open(tsv, "w") as fh:
        fh.write("category\tname\tn_og\tomega_core\tomega_outside\tratio\tci_low\tci_high\t"
                 "ratio_rest\tD\tp_perm\tq_bh\n")
        rows = range(len(labels)) if disjoint else order
        for k in rows:
            fh.write(f"{labels[k]}\t{names.get(labels[k], '')}\t{int(n_c[k])}\t{gm_core[k]:.5f}\t"
                     f"{gm_out[k]:.5f}\t{math.exp(Lc[k]):.5f}\t{ci[k, 0]:.5f}\t{ci[k, 1]:.5f}\t"
                     f"{math.exp(Lc[k] - D[k]):.5f}\t{D[k]:+.5f}\t{p[k]:.5g}\t{q[k]:.5g}\n")
    summ = os.path.join(args.out, f"category_lineage_{args.tag}.summary.txt")
    with open(summ, "w") as fh:
        fh.write(f"species core: {', '.join(use[i] for i in core_idx)}\n")
        fh.write(f"species outside: {', '.join(use[i] for i in out_idx)}\n")
        fh.write(f"orthogroups in universe: {len(univ)}; categories: {len(labels)}; permutations: {args.perm}\n")
        fh.write("permutation null: " + (f"stratified by constraint ({args.strata_bins} strata of divergence "
                                         f"dN/dS from {', '.join(os.path.basename(s) for s in args.strata)})"
                                         if args.strata else "unstratified") + "\n")
        fh.write(f"genome-wide outside/core ratio: {math.exp(L_all):.5f}\n")
        fh.write(f"categories with q < 0.05: {int(np.sum(q < 0.05))}; q < 0.1: {int(np.sum(q < 0.1))}\n")
        if disjoint:
            pq = (q_exceed + 1) / (args.perm + 1)
            fh.write(f"heterogeneity across categories: Q = {Q_obs:.4g}, permutation p = {pq:.4g}\n")
    print(open(summ).read().rstrip())
    print(f"  -> {tsv}")

    plot_forest(args, labels, names, plot_k if not disjoint else list(range(len(labels))),
                Lc, ci, n_c, q, L_all, disjoint)


def plot_forest(args, labels, names, ks, Lc, ci, n_c, q, L_all, disjoint):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    if not disjoint:
        ks = sorted(ks, key=lambda k: Lc[k])
    n = len(ks)
    fig, ax = plt.subplots(figsize=(7.5, max(2.5, 0.32 * n + 1.3)))
    ink, muted, accent = "#1f2328", "#8b949e", "#2563c9"
    for y, k in enumerate(ks):
        col = accent if q[k] < 0.1 else muted
        ax.plot(ci[k], [y, y], color=col, lw=2, solid_capstyle="round")
        ax.plot(math.exp(Lc[k]), y, "o", ms=8, color=col, mec="white", mew=1.5, zorder=3)
    ax.axvline(math.exp(L_all), color=ink, lw=1, ls="-", zorder=0)
    ax.axvline(1.0, color=muted, lw=1, ls=":", zorder=0)
    ylab = []
    for k in ks:
        nm = names.get(labels[k], "")
        nm = (nm[:42] + "…") if len(nm) > 43 else nm
        lab = f"{labels[k]}  {nm}" if nm else labels[k]
        ylab.append(f"{lab}  (n={int(n_c[k])}{', q=%.2g' % q[k] if q[k] < 0.1 else ''})")
    ax.set_yticks(range(n))
    ax.set_yticklabels(ylab, fontsize=8, color=ink)
    ax.set_ylim(-0.7, n - 0.3)
    ax.set_xlabel("πN/πS ratio, outside-core / core species (95% gene-bootstrap CI)", fontsize=9, color=ink)
    ax.set_title(f"Lineage shift by category ({args.tag}); solid line = all tested genes "
                 f"({math.exp(L_all):.3f})", fontsize=9, color=ink, loc="left")
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_color(muted)
    ax.tick_params(axis="x", colors=ink, labelsize=8)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color="#d0d7de", lw=0.5)
    ax.set_axisbelow(True)
    fig.tight_layout()
    pdf = os.path.join(args.out, f"category_lineage_{args.tag}.pdf")
    fig.savefig(pdf)
    fig.savefig(pdf[:-4] + ".png", dpi=150)
    plt.close(fig)
    print(f"  -> {pdf} (+ .png)")


# ================================================================== background running
LONG_STEPS = {"orthofinder", "repair", "divergence", "emapper"}


def quick_checks(args):
    """Fast checks in the foreground before detaching, so broken installs show up in the terminal."""
    if args.step == "emapper":
        em, _ = emapper_paths(args)
        r = subprocess.run([em, "--version", "--data_dir", os.path.abspath(args.emapper_data)],
                           capture_output=True, text=True)
        txt = (r.stdout + r.stderr).strip()
        if r.returncode != 0 or "emapper" not in txt.lower():
            sys.exit(f"`{em} --version` fails:\n" + "\n".join(txt.splitlines()[-6:]))
        ver = [l for l in txt.splitlines() if l.lower().startswith("emapper")]
        print(f"  {ver[0] if ver else em}")
        if not os.path.exists(os.path.join(args.emapper_data, "eggnog.db")):
            print(f"  eggNOG database not yet in {args.emapper_data}: the background job downloads it first (~50 GB)")
        return
    if args.step not in ("orthofinder", "repair"):
        return
    of = find_orthofinder()
    r = subprocess.run([of, "-h"], capture_output=True, text=True)
    txt = (r.stdout + r.stderr).strip()
    ver = re.search(r"OrthoFinder version (\S+)", txt)
    if r.returncode != 0 or not ver:
        sys.exit(f"`{of} -h` fails, so OrthoFinder itself is broken (not this script):\n"
                 + "\n".join(txt.splitlines()[-6:]) +
                 "\n  Fix: conda install -c bioconda -c conda-forge \"orthofinder=2.5.5\" \"diamond>=2.0\"")
    print(f"  OrthoFinder {ver.group(1)} ({of})")
    if not ver.group(1).startswith("2.5"):
        print(f"  WARNING: tested with OrthoFinder 2.5.x; {ver.group(1)} may lay out results differently")
    if not shutil.which("diamond"):
        sys.exit("diamond not on PATH")


def go_background(args):
    """Re-launch this command detached (survives logout), log to category/logs/, exit."""
    quick_checks(args)
    logdir = os.path.join(args.out, "logs")
    os.makedirs(logdir, exist_ok=True)
    stamp = time.strftime("%Y%m%d_%H%M%S")
    log = os.path.join(logdir, f"{args.step}_{stamp}.log")
    for old in glob.glob(os.path.join(logdir, f"{args.step}.*")):
        if old.endswith((".running", ".done", ".failed")):
            os.remove(old)
    cmd = [sys.executable, "-u", os.path.abspath(__file__)] + sys.argv[1:] + ["--fg", "--log", log]
    with open(log, "w") as fh:
        p = subprocess.Popen(cmd, stdout=fh, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                             start_new_session=True, cwd=os.getcwd())
    print(f"'{args.step}' running in the background (PID {p.pid}); safe to log out.\n"
          f"  follow:  tail -f {log}\n"
          f"  status:  ls {logdir}/{args.step}.*   (.running -> .done or .failed)\n"
          f"  stop:    kill -- -{p.pid}")


def run_step(args, fn):
    if not args.log:
        return fn(args)
    stem = os.path.join(os.path.dirname(args.log), args.step)
    with open(stem + ".running", "w") as fh:
        fh.write(f"{os.getpid()}\t{args.log}\n")
    print(f"[{time.strftime('%F %T')}] start {args.step}: {' '.join(sys.argv)}", flush=True)
    ok = False
    try:
        fn(args)
        ok = True
    finally:
        os.remove(stem + ".running")
        with open(stem + (".done" if ok else ".failed"), "w") as fh:
            fh.write(f"{time.strftime('%F %T')}\t{args.log}\n")
        print(f"[{time.strftime('%F %T')}] {'DONE' if ok else 'FAILED'} {args.step}", flush=True)


# ================================================================== main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["orthofinder", "check-blast", "repair", "divergence", "emapper", "test"])
    ap.add_argument("--base", default=".")
    ap.add_argument("--table", default="species_table.tsv")
    ap.add_argument("--treedir", default="tree")
    ap.add_argument("--seldir", default="selection/v2")
    ap.add_argument("--out", default="category")
    ap.add_argument("--threads", type=int, default=max(1, min(24, (os.cpu_count() or 4) - 3)),
                    help="default: cores - 3, at most 24")
    ap.add_argument("--fg", action="store_true", help="run long steps in the foreground (default: background)")
    ap.add_argument("--log", help=argparse.SUPPRESS)
    # orthofinder / repair
    ap.add_argument("--wd", help="OrthoFinder WorkingDirectory for check-blast/repair (default: newest)")
    ap.add_argument("--min-free-gb", type=float, default=100, help="refuse to start with less free disk")
    # divergence
    ap.add_argument("--ref", default="Malus_domestica")
    ap.add_argument("--outgroup", default="Pyrus_betulifolia")
    # emapper
    ap.add_argument("--emapper", help="path to emapper.py (e.g. in a separate conda env)")
    ap.add_argument("--emapper-data", default="eggnog_data", help="eggNOG database dir")
    ap.add_argument("--eggnog-url", default="http://eggnog5.embl.de/download/emapperdb-5.0.2",
                    help="base URL of the eggNOG-mapper databases (old eggnogdb.embl.de is gone)")
    ap.add_argument("--emapper-all", action="store_true", help="annotate all --go-ref proteins, not only tested")
    # test
    ap.add_argument("--groups", help="species <tab> core|outside (default: Li et al. clades I+II vs V-VII)")
    ap.add_argument("--go", help="eggNOG-mapper .emapper.annotations for --go-ref proteins")
    ap.add_argument("--go-ref", default="Malus_domestica", help="species whose gene IDs --go/--catfile use")
    ap.add_argument("--obo", help="go-basic.obo for GO term names")
    ap.add_argument("--catfile", help="id <tab> category (id = orthogroup or --go-ref gene)")
    ap.add_argument("--constraint", nargs="+",
                    help="divergence table(s) from the divergence step; several = pooled per gene "
                         "(e.g. domestica + ioensis vs Pyrus, balanced between lineages)")
    ap.add_argument("--bins", type=int, default=5)
    ap.add_argument("--strata", nargs="+",
                    help="divergence table(s): permute orthogroup labels only within constraint strata "
                         "(quantiles of pooled divergence dN/dS) -> a category must beat genes of the same "
                         "constraint, not just the genome average. Recommended for --go / --catfile.")
    ap.add_argument("--strata-bins", type=int, default=10)
    ap.add_argument("--min-codons", type=int, default=100)
    ap.add_argument("--max-ds", type=float, default=0,
                    help="--constraint: drop orthogroups with divergence dS above this (0 = keep all); "
                         "sensitivity check against hidden WGD paralogs")
    ap.add_argument("--min-frac", type=float, default=1.0,
                    help="orthogroup needs counts in this fraction of analysed species (default all)")
    ap.add_argument("--min-size", type=int, default=30)
    ap.add_argument("--max-size", type=int, default=2000, help="0 = no limit")
    ap.add_argument("--perm", type=int, default=1000)
    ap.add_argument("--boot", type=int, default=500)
    ap.add_argument("--plot-n", type=int, default=30, help="overlapping sets: plot this many lowest-p")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--tag", default="run")
    args = ap.parse_args()
    args.base = os.path.abspath(args.base)
    args.out = os.path.join(args.base, args.out)
    os.makedirs(args.out, exist_ok=True)
    fn = {"orthofinder": cmd_orthofinder, "check-blast": cmd_check_blast, "repair": cmd_repair,
          "divergence": cmd_divergence, "emapper": cmd_emapper, "test": cmd_test}[args.step]
    if args.step in LONG_STEPS and not args.fg:
        go_background(args)
    else:
        run_step(args, fn)


if __name__ == "__main__":
    main()
