#!/usr/bin/env python3
"""
03_population_pinpis.py - population-level piN/piS for one species, to validate the
single-genome estimates (population samples, step 2).

Used for: Population piN/piS, individual heterozygosity, KING kinship (Fig. 2, Supplementary Fig. populations).

Question: is the piN/piS (and piS) of one individual representative of its species?

Input: conspecific individuals processed exactly like the paper's samples (SwarmGenomics
all-sites VCF from 01_second_individuals.py, see README) plus the
paper's original individual. On ONE common set of 0-fold / 4-fold sites (same
representative transcripts, degeneracy table and overlap rule as pin_pis.py) it computes
  - population pairwise piN, piS, piN/piS per group: per site 2k(2n-k) / (2n(2n-1)) over the
    n callable diploids (k = ALT allele count), summed and divided by the number of sites
  - each individual's heterozygosity piN, piS, piN/piS on the same sites (where callable)
  - 'indmean:<group>' = pooled heterozygosity of the group's individuals (sum hets / sum sites)
  - gene-bootstrap 95% CIs, and paired CIs for population vs original and population vs
    indmean, plus F = 1 - H_individuals / pi_population (structure / inbreeding) for 4-fold
    and 0-fold sites
  - KING-robust kinship for all pairs (within-family estimator, as plink2 --make-king)
    -> flags clones / first-degree relatives that should not both be in the pool
Genotype filter = 07: INFO/DP between 5 and the sample's max_dp (2x mean depth on the longest
chromosome; taken from 01_second_individuals.py's call.done / het_only_summary.tsv) and a non-missing GT.
Indels are ignored; a site is dropped for everyone if any sample has a multi-allelic call
there, or if samples carry different ALT bases. A site is in the common set if at least
--min-called pool individuals are callable there (default: 80% of the pool, rounded up).

Note: the values are on callable sites (denominator = callable 0/4-fold sites), whereas pin_pis.py
divides by all 0/4-fold sites of the gene. The ratio piN/piS is nearly the same either way,
but compare population vs individual within THIS script's output (same sites); the paper's
08 value of the original is printed for reference only.

Steps
  sheet   write <workdir>/samples.tsv from 01_second_individuals.py outputs + the original sample.
          EDIT it: role = pool (in the population estimate) | extra (individual estimate only)
          | original (the paper's sample) | exclude; group = population label.
  run     sites -> extract (bcftools, parallel) -> compute -> plot. Background by default
          (survives logout; log in <workdir>/logs/). Resumable: finished parts are kept.

Run from the working directory (or --base). Needs pin_pis.py next to this script.
Tools: bcftools, tabix. Python: pysam, biopython, numpy, matplotlib.

Examples
  python3 scripts/03_samples/03_population_pinpis.py sheet --species Malus_sylvestris
  #   ... check popval_sylvestris/population/samples.tsv ...
  python3 scripts/03_samples/03_population_pinpis.py run --species Malus_sylvestris --threads 24
  tail -f popval_sylvestris/population/logs/run_*.log

Outputs (in --workdir, default popval_<epithet>/population)
  summary.tsv     one row per estimate (individuals, pop:<group>, indmean:<group>;
                  for indmean the site columns are summed over the individuals)
  contrasts.tsv   population vs original / vs indmean, per group (paired gene bootstrap)
  kinship.tsv     all pairs, KING-robust phi and class
  population_pinpis.png/.pdf
  E.npz           per-gene counts of every estimate (for later re-analysis)
"""
import argparse
import csv
import datetime as dt
import glob
import gzip
import importlib.util
import math
import os
import shutil
import subprocess
import sys
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
MIN_DP = 5
BASECODE = {"A": 1, "C": 2, "G": 3, "T": 4}
SHEET_COLS = ["id", "label", "group", "role", "mean_dp", "max_dp", "vcf"]
ROLES = ("pool", "extra", "original", "exclude")

# Sun et al. 2020 (PRJNA591623) M. sylvestris shotgun samples: BioSample -> (label, country)
SUN_SYLVESTRIS = {
    "SAMN13391986": ("A51", "Germany"), "SAMN13391987": ("A52", "Germany"),
    "SAMN13391988": ("A53", "Germany"), "SAMN13391989": ("A54", "Germany"),
    "SAMN13391992": ("X10", "Germany"), "SAMN13391994": ("X12", "Germany"),
    "SAMN13391990": ("A55", "Macedonia"), "SAMN13391993": ("X11", "Macedonia"),
    "SAMN13391995": ("X13", "Macedonia"), "SAMN13391991": ("A56", "United Kingdom"),
    "SAMN13391985": ("A50", "USA (germplasm)"),
}
POOL_GROUPS = {"Germany", "Macedonia", "United Kingdom"}   # sheet default: these are 'pool'
CORE_RANGE = (0.334, 0.345)       # main data, for the plot
OUTSIDE_RANGE = (0.378, 0.434)


# ====================================================================== helpers
def say(msg):
    print(f"[{dt.datetime.now().strftime('%H:%M:%S')}] {msg}", flush=True)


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


def load_08():
    p = os.path.join(HERE, "../01_pinpis/pin_pis.py")
    if not os.path.exists(p):
        raise SystemExit(f"{p} not found (03_population_pinpis.py uses its site rules)")
    spec = importlib.util.spec_from_file_location("pin08", p)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def epithet(sp):
    return sp.replace("Malus_", "")


class Base:
    """The parts of the the working directory layout this script needs (as in 01_second_individuals.py)."""

    def __init__(self, base, table, orig_outdir):
        self.base = os.path.abspath(base)
        tp = os.path.join(self.base, table)
        if not os.path.exists(tp):
            raise SystemExit(f"no {tp}")
        self.table = {r["species"]: r for r in read_tsv(tp)}
        hs = os.path.join(self.base, "het_only_summary.tsv")
        self.het = {r["species"]: r for r in read_tsv(hs)} if os.path.exists(hs) else {}
        self.orig_outdir = os.path.join(self.base, orig_outdir)

    def species(self, name):
        for sp in self.table:
            if name in (sp, epithet(sp)):
                return sp
        raise SystemExit(f"species {name} not in species table")

    def sp_dir(self, sp):
        return os.path.join(self.base, sp)

    def targets(self, sp):
        f = os.path.join(self.sp_dir(sp), "target_len.lst")
        with open(f) as fh:
            return [l.split()[0] for l in fh if l.strip()]

    def original_allsites(self, sp):
        hits = sorted(glob.glob(os.path.join(self.sp_dir(sp), f"{sp}_*.vcf.gz")))
        return hits[0] if len(hits) == 1 else ""


def read_stage(rdir, st):
    f = os.path.join(rdir, f"{st}.done")
    if not os.path.exists(f):
        return None
    d = {}
    for l in open(f):
        if "\t" in l:
            k, v = l.rstrip("\n").split("\t", 1)
            d[k] = v
    return d


def workdir(args, sp):
    wd = args.workdir or os.path.join(f"popval_{epithet(sp)}", "population")
    wd = wd if os.path.isabs(wd) else os.path.join(os.path.abspath(args.base), wd)
    os.makedirs(wd, exist_ok=True)
    return wd


# ====================================================================== sheet
def cmd_sheet(args):
    B = Base(args.base, args.table, args.orig_outdir)
    sp = B.species(args.species)
    wd = workdir(args, sp)
    out = os.path.join(wd, "samples.tsv")
    if os.path.exists(out) and not args.force:
        raise SystemExit(f"{out} exists (your edits!); --force to rebuild")
    rows, seen = [], set()
    for rd in args.repdirs:
        for d in sorted(glob.glob(os.path.join(B.base, rd, f"{sp}__*"))):
            rid = os.path.basename(d)
            if rid.endswith("__dedup") or rid in seen or not os.path.isdir(d):
                continue
            call = read_stage(d, "call")
            vcf = os.path.join(d, f"{rid}.allsites.vcf.gz")
            if call is None or not os.path.exists(vcf):
                print(f"  {rid} ({rd}): not finished, skipped")
                continue
            seen.add(rid)
            acc = rid.split("__", 1)[1]
            label, group = SUN_SYLVESTRIS.get(acc, (acc, "other")) if sp == "Malus_sylvestris" else (acc, "other")
            role = "pool" if group in POOL_GROUPS else "extra"
            rows.append(dict(id=rid, label=label, group=group, role=role, mean_dp=call.get("mean_dp", ""),
                             max_dp=call["max_dp"], vcf=os.path.realpath(vcf)))
    a, h = B.original_allsites(sp), B.het.get(sp, {})
    if a and h.get("max_dp"):
        rows.append(dict(id=f"{sp}__original", label="original", group="original", role="original",
                         mean_dp=h.get("mean_dp", ""), max_dp=h["max_dp"], vcf=a))
    else:
        print(f"WARNING: original sample of {sp} not added (all-sites VCF or max_dp in het_only_summary.tsv missing)")
    write_tsv(out, rows, SHEET_COLS)
    print(f"\n{'id':40s} {'label':9s} {'group':16s} {'role':9s} {'meanDP':>6s} {'maxDP':>6s}")
    for r in rows:
        print(f"{r['id']:40s} {r['label']:9s} {r['group']:16s} {r['role']:9s} {r['mean_dp']:>6s} {r['max_dp']:>6s}")
    print(f"\n-> {out}\n   check role/group (pool | extra | original | exclude), then: run")


# ====================================================================== background
def launch_background(args, wd):
    logs = os.path.join(wd, "logs")
    os.makedirs(logs, exist_ok=True)
    log = os.path.join(logs, f"run_{dt.datetime.now().strftime('%Y%m%d_%H%M%S')}.log")
    marker = os.path.join(wd, "run")
    if os.path.exists(marker + ".running"):
        pid = open(marker + ".running").read().split()[0]
        try:
            os.kill(int(pid), 0)
            raise SystemExit(f"already running (PID {pid}); see {logs}")
        except (ProcessLookupError, ValueError):
            os.remove(marker + ".running")
    for ext in (".done", ".failed"):
        if os.path.exists(marker + ext):
            os.remove(marker + ext)
    argv = [sys.executable, os.path.abspath(__file__)] + sys.argv[1:] + ["--fg", "--marker", marker]
    with open(log, "w") as fh:
        p = subprocess.Popen(argv, stdout=fh, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                             start_new_session=True, cwd=os.getcwd())
    print(f"run started in the background (PID {p.pid}); it keeps running after logout.")
    print(f"  log:  tail -f {log}")
    print(f"  done when {marker}.done exists ({marker}.failed on error)")
    print(f"  stop: kill -- -{p.pid}")


# ====================================================================== sites
def build_sites(P, fasta, gff, targets, sdir):
    """0/4-fold sites per chromosome, exactly as in pin_pis.py run_analysis (one site per position;
    positions in more than one representative CDS dropped)."""
    import pysam
    done = os.path.join(sdir, "sites.done")
    gfile = os.path.join(sdir, "genes.tsv")
    if os.path.exists(done):
        return [r["gene"] for r in read_tsv(gfile)]
    os.makedirs(sdir, exist_ok=True)
    say("sites: reading GFF and stitching CDS (pin_pis.py rules)")
    cds, gene_of = P.read_gff(gff)
    genome = pysam.FastaFile(fasta)
    missing = {segs[0][0] for segs in cds.values()} - set(genome.references)
    if missing:
        cds = {t: s for t, s in cds.items() if s[0][0] not in missing}
    reps, stats = P.representative_transcripts(genome, cds, gene_of, set(targets))
    say(f"  transcripts: {dict(stats)}; genes with a valid CDS on target chromosomes: {len(reps)}")
    genes = sorted(reps)
    gidx = {g: i for i, g in enumerate(genes)}
    by_chrom = defaultdict(list)
    for g, (tid, chrom, seq, pos) in reps.items():
        by_chrom[chrom].append((g, seq, pos))
    tot = dropped = 0
    for chrom in targets:
        site, mult = {}, defaultdict(int)
        for g, seq, pos in by_chrom.get(chrom, []):
            for i in range(0, len(seq) - 3, 3):  # skip terminal stop
                codon = seq[i:i + 3]
                if codon not in P.DEG:
                    continue
                for j, d in enumerate(P.DEG[codon]):
                    if d in (0, 4):
                        p = pos[i + j]
                        mult[p] += 1
                        site[p] = (gidx[g], 0 if d == 0 else 1)
        for p, m in mult.items():
            if m > 1:
                del site[p]
                dropped += 1
        ps = sorted(site)
        pos1 = np.array(ps, dtype=np.int64) + 1
        np.savez(os.path.join(sdir, f"{chrom}.npz"), pos=pos1,
                 gene=np.array([site[p][0] for p in ps], dtype=np.int32),
                 cls=np.array([site[p][1] for p in ps], dtype=np.int8))
        with open(os.path.join(sdir, f"{chrom}.tsv"), "w") as fh:
            for p in pos1:
                fh.write(f"{chrom}\t{p}\n")
        tot += len(ps)
    with open(gfile, "w") as fh:
        fh.write("gene\ttranscript\tchrom\n")
        for g in genes:
            fh.write(f"{g}\t{reps[g][0]}\t{reps[g][1]}\n")
    open(done, "w").write(f"{tot}\t{dropped}\n")
    say(f"  {tot:,} 0/4-fold sites on {len(targets)} chromosomes ({dropped:,} overlap sites dropped)")
    return genes


# ====================================================================== extract
def vcf_selector(vcf, chrom):
    """-r chrom if the VCF is indexed (index it if possible), else stream with only -T."""
    if not (os.path.exists(vcf + ".tbi") or os.path.exists(vcf + ".csi")):
        subprocess.run(["tabix", "-p", "vcf", vcf], capture_output=True)
    if os.path.exists(vcf + ".tbi") or os.path.exists(vcf + ".csi"):
        return f"-r {chrom}"
    return ""


def extract(samples, targets, sdir, xdir, threads):
    jobs = []
    for s in samples:
        d = os.path.join(xdir, s["id"])
        os.makedirs(d, exist_ok=True)
        for c in targets:
            out = os.path.join(d, f"{c}.tsv.gz")
            if not os.path.exists(out + ".ok"):
                jobs.append((s, c, out))
    if not jobs:
        say("extract: all done before")
        return
    say(f"extract: {len(jobs)} sample x chromosome jobs, {threads} at a time")

    def one(job):
        s, c, out = job
        sel = vcf_selector(s["vcf"], c)
        cmd = (f"bcftools query {sel} -T {os.path.join(sdir, c + '.tsv')} "
               f"-f '%POS\\t%REF\\t%ALT\\t%INFO/DP\\t[%GT]\\n' {s['vcf']} | gzip -1 > {out}.tmp")
        r = subprocess.run(["bash", "-o", "pipefail", "-c", cmd], capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError(f"{s['id']} {c}: {r.stderr.strip()[:300]}")
        os.replace(out + ".tmp", out)
        open(out + ".ok", "w").close()

    n = 0
    with ThreadPoolExecutor(max_workers=threads) as ex:
        for f in as_completed([ex.submit(one, j) for j in jobs]):
            f.result()
            n += 1
            if n % 20 == 0 or n == len(jobs):
                say(f"  extract {n}/{len(jobs)}")


# ====================================================================== compute
def chrom_worker(task):
    chrom, npz, paths, maxdps, pool, groups, min_called, G = task
    d = np.load(npz)
    pos, gene, cls = d["pos"], d["gene"].astype(np.int64), d["cls"].astype(np.int64)
    n, S = len(pos), len(paths)
    nb = 2 * G
    key = gene * 2 + cls
    Eind = np.zeros((S, G, 4))
    Epop = np.zeros((len(groups), G, 4))
    kin = np.zeros((3, S, S))
    if n == 0:
        return chrom, Eind, Epop, kin, dict(sites=0, bad=0, in_set=0)
    index = dict(zip(pos.tolist(), range(n)))
    ac = np.full((S, n), -1, np.int8)
    code = np.zeros((S, n), np.int8)
    bad = np.zeros(n, bool)
    for s, (path, maxdp) in enumerate(zip(paths, maxdps)):
        seen = np.zeros(n, bool)
        with gzip.open(path, "rt") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 5:
                    continue
                i = index.get(int(f[0]))
                if i is None:
                    continue
                ref, alt = f[1], f[2]
                if len(ref) != 1:
                    continue                      # deletion record
                if "," in alt:
                    if all(len(a) == 1 for a in alt.split(",")):
                        bad[i] = True             # multi-allelic SNP
                    continue
                if alt != "." and len(alt) != 1:
                    continue                      # insertion record
                if seen[i]:
                    bad[i] = True                 # two SNP/invariant records at one position
                    continue
                seen[i] = True
                if f[3] == ".":
                    continue
                dp = int(float(f[3]))
                if dp < MIN_DP or dp > maxdp:
                    continue
                g = f[4].replace("|", "/").split("/")
                if len(g) != 2 or "." in g:
                    continue
                a, b = int(g[0]), int(g[1])
                if a > 1 or b > 1:
                    bad[i] = True
                    continue
                k = a + b
                if k > 0:
                    c = BASECODE.get(alt.upper())
                    if c is None:
                        continue
                    code[s, i] = c
                ac[s, i] = k
    lo = np.where(code > 0, code, 99).min(0)
    hi = code.max(0)
    bad |= (lo != 99) & (lo != hi)               # different ALT bases between samples
    called = (ac >= 0) & ~bad[None, :]
    inS = called[np.array(pool)].sum(0) >= min_called

    def binned(mask, w=None):
        return np.bincount(key[mask], weights=None if w is None else w[mask], minlength=nb).reshape(G, 2)

    for s in range(S):
        m = inS & called[s]
        ns, nh = binned(m), binned(m & (ac[s] == 1))
        Eind[s, :, 0], Eind[s, :, 1], Eind[s, :, 2], Eind[s, :, 3] = nh[:, 0], ns[:, 0], nh[:, 1], ns[:, 1]
    acc = np.where(called, ac, 0).astype(np.int64)
    for gi, (_, members) in enumerate(groups):
        mem = np.array(members)
        nn = called[mem].sum(0)
        kk = acc[mem].sum(0)
        m2 = 2 * nn
        v = inS & (nn >= 2)
        pi = np.zeros(n)
        pi[v] = 2.0 * kk[v] * (m2[v] - kk[v]) / (m2[v] * (m2[v] - 1.0))
        ns, ps = binned(v), binned(v, pi)
        Epop[gi, :, 0], Epop[gi, :, 1], Epop[gi, :, 2], Epop[gi, :, 3] = ps[:, 0], ns[:, 0], ps[:, 1], ns[:, 1]
    cS = called & inS[None, :]
    H = ((ac == 1) & cS).astype(np.float64)
    A0 = ((ac == 0) & cS).astype(np.float64)
    A2 = ((ac == 2) & cS).astype(np.float64)
    C = cS.astype(np.float64)
    kin[0] = H @ H.T                 # both het
    kin[1] = A0 @ A2.T + A2 @ A0.T   # opposite homozygotes
    kin[2] = H @ C.T                 # [i, j]: i het where j callable
    return chrom, Eind, Epop, kin, dict(sites=n, bad=int(bad.sum()), in_set=int(inS.sum()))


def ratios(T):
    """T (..., 4) sums -> piN, piS, piN/piS."""
    with np.errstate(divide="ignore", invalid="ignore"):
        piN = T[..., 0] / T[..., 1]
        piS = T[..., 2] / T[..., 3]
        return piN, piS, piN / piS


def bootstrap(E, nboot, seed):
    """Gene bootstrap of all estimates together (paired). Returns (nboot, K, 3)."""
    rng = np.random.default_rng(seed)
    K, G, _ = E.shape
    out = np.empty((nboot, K, 3))
    for b in range(nboot):
        w = np.bincount(rng.integers(0, G, G), minlength=G).astype(float)
        T = np.einsum("kgc,g->kc", E, w)
        out[b] = np.stack(ratios(T), axis=-1)
    return out


def ci(x):
    return np.nanpercentile(x, [2.5, 97.5])


def kin_class(phi):
    if phi != phi:
        return ""
    if phi > 0.354:
        return "duplicate/clone"
    if phi > 0.177:
        return "1st degree"
    if phi > 0.0884:
        return "2nd degree"
    return "unrelated"


def _run(args):
    B = Base(args.base, args.table, args.orig_outdir)
    sp = B.species(args.species)
    wd = workdir(args, sp)
    sheet = os.path.join(wd, "samples.tsv")
    if not os.path.exists(sheet):
        raise SystemExit(f"no {sheet}; run: sheet")
    samples = [r for r in read_tsv(sheet) if r["role"].strip() in ROLES and r["role"].strip() != "exclude"]
    for r in samples:
        if not os.path.exists(r["vcf"]):
            raise SystemExit(f"{r['id']}: VCF {r['vcf']} not found")
        r["max_dp"] = int(float(r["max_dp"]))
    pool = [i for i, r in enumerate(samples) if r["role"] == "pool"]
    if len(pool) < 2:
        raise SystemExit("need at least 2 samples with role = pool")
    min_called = args.min_called or math.ceil(0.8 * len(pool))
    groups = [("all_pool", pool)]
    for g in sorted({samples[i]["group"] for i in pool}):
        mem = [i for i in pool if samples[i]["group"] == g]
        if len(mem) >= args.min_group and len(mem) < len(pool):
            groups.append((g, mem))
    for tool in ("bcftools", "tabix"):
        if not shutil.which(tool):
            raise SystemExit(f"'{tool}' not on PATH")
    say(f"{sp}: {len(samples)} samples ({len(pool)} pool); site in common set if >= {min_called} pool samples "
        f"callable; groups: {', '.join(f'{g} ({len(m)})' for g, m in groups)}")

    P = load_08()
    targets = B.targets(sp)
    sdir, xdir = os.path.join(wd, "sites"), os.path.join(wd, "extract")
    genes = build_sites(P, B.table[sp]["fasta"], B.table[sp]["gff"], targets, sdir)
    G = len(genes)
    extract(samples, targets, sdir, xdir, args.threads)

    say(f"compute: {len(targets)} chromosomes, {min(args.cpu_jobs, len(targets))} processes")
    tasks = [(c, os.path.join(sdir, f"{c}.npz"), [os.path.join(xdir, s["id"], f"{c}.tsv.gz") for s in samples],
              [s["max_dp"] for s in samples], pool, groups, min_called, G) for c in targets]
    S = len(samples)
    Eind = np.zeros((S, G, 4))
    Epop = np.zeros((len(groups), G, 4))
    kin = np.zeros((3, S, S))
    cnt = defaultdict(int)
    with ProcessPoolExecutor(max_workers=min(args.cpu_jobs, len(targets))) as ex:
        for f in as_completed([ex.submit(chrom_worker, t) for t in tasks]):
            chrom, ei, ep, kn, c = f.result()
            Eind += ei
            Epop += ep
            kin += kn
            for k, v in c.items():
                cnt[k] += v
            say(f"  {chrom}: {c['sites']:,} sites, {c['in_set']:,} in common set, {c['bad']:,} multi-allelic dropped")
    say(f"common set: {cnt['in_set']:,} of {cnt['sites']:,} 0/4-fold sites ({cnt['bad']:,} multi-allelic)")

    # estimates: individuals, pop:<group>, indmean:<group>
    names, meta = [], []
    for s in samples:
        names.append(s["id"])
        meta.append(dict(kind="individual", label=s["label"], group=s["group"], role=s["role"], n_ind=1,
                         mean_dp=s["mean_dp"]))
    Eim = np.zeros((len(groups), G, 4))
    for gi, (g, mem) in enumerate(groups):
        Eim[gi] = Eind[mem].sum(0)
    for g, mem in groups:
        names.append(f"pop:{g}")
        meta.append(dict(kind="population", label=f"pop:{g}", group=g, role="pool", n_ind=len(mem), mean_dp=""))
    for g, mem in groups:
        names.append(f"indmean:{g}")
        meta.append(dict(kind="individual_mean", label=f"indmean:{g}", group=g, role="pool", n_ind=len(mem),
                         mean_dp=""))
    E = np.concatenate([Eind, Epop, Eim])
    np.savez_compressed(os.path.join(wd, "E.npz"), E=E, names=np.array(names), genes=np.array(genes))
    say(f"bootstrap: {args.boot} gene resamples of {G} genes")
    bs = bootstrap(E, args.boot, args.seed)
    piN, piS, w = ratios(E.sum(1))

    rows = []
    for k, (nm, m) in enumerate(zip(names, meta)):
        lo, hi = ci(bs[:, k, 2])
        slo, shi = ci(bs[:, k, 1])
        T = E[k].sum(0)
        rows.append(dict(estimate=nm, **m, n_genes=int((E[k][:, 1] + E[k][:, 3] > 0).sum()),
                         fold0_sites=int(T[1]), fold4_sites=int(T[3]), piN=f"{piN[k]:.7f}", piS=f"{piS[k]:.7f}",
                         piN_piS=f"{w[k]:.5f}", ci_low=f"{lo:.5f}", ci_high=f"{hi:.5f}",
                         piS_ci_low=f"{slo:.7f}", piS_ci_high=f"{shi:.7f}"))
    cols = ["estimate", "kind", "label", "group", "role", "n_ind", "mean_dp", "n_genes", "fold0_sites",
            "fold4_sites", "piN", "piS", "piN_piS", "ci_low", "ci_high", "piS_ci_low", "piS_ci_high"]
    write_tsv(os.path.join(wd, "summary.tsv"), rows, cols)

    # contrasts (paired bootstrap)
    idx = {nm: k for k, nm in enumerate(names)}
    orig = [i for i, s in enumerate(samples) if s["role"] == "original"]
    con = []

    def add(a, b, what):
        d = w[a] - w[b]
        dlo, dhi = ci(bs[:, a, 2] - bs[:, b, 2])
        r = piS[a] / piS[b]
        rlo, rhi = ci(bs[:, a, 1] / bs[:, b, 1])
        con.append(dict(contrast=what, a=names[a], b=names[b], piN_piS_a=f"{w[a]:.5f}", piN_piS_b=f"{w[b]:.5f}",
                        diff=f"{d:+.5f}", diff_ci=f"{dlo:+.5f} to {dhi:+.5f}",
                        diff_excludes_0="yes" if dlo > 0 or dhi < 0 else "no",
                        piS_ratio=f"{r:.4f}", piS_ratio_ci=f"{rlo:.4f}-{rhi:.4f}", F_4fold="", F_0fold=""))
        return con[-1]

    for g, mem in groups:
        p, im = idx[f"pop:{g}"], idx[f"indmean:{g}"]
        c = add(p, im, f"population vs mean individual ({g})")
        f4 = 1 - bs[:, im, 1] / bs[:, p, 1]
        f0 = 1 - bs[:, im, 0] / bs[:, p, 0]
        lo4, hi4 = ci(f4)
        lo0, hi0 = ci(f0)
        c["F_4fold"] = f"{1 - piS[im] / piS[p]:.4f} ({lo4:.4f} to {hi4:.4f})"
        c["F_0fold"] = f"{1 - piN[im] / piN[p]:.4f} ({lo0:.4f} to {hi0:.4f})"
        for o in orig:
            add(p, o, f"population ({g}) vs original")
    for o in orig:
        add(idx["indmean:all_pool"], o, "mean pool individual vs original")
    ccols = ["contrast", "a", "b", "piN_piS_a", "piN_piS_b", "diff", "diff_ci", "diff_excludes_0", "piS_ratio",
             "piS_ratio_ci", "F_4fold", "F_0fold"]
    write_tsv(os.path.join(wd, "contrasts.tsv"), con, ccols)

    # kinship
    hh, opp, hc = kin
    krows = []
    for i in range(S):
        for j in range(i + 1, S):
            den = hc[i, j] + hc[j, i]
            phi = (hh[i, j] - 2 * opp[i, j]) / den if den else float("nan")
            krows.append(dict(a=samples[i]["label"], b=samples[j]["label"], role_a=samples[i]["role"],
                              role_b=samples[j]["role"], n_het_het=int(hh[i, j]), n_opp_hom=int(opp[i, j]),
                              phi=f"{phi:.4f}", relation=kin_class(phi)))
    write_tsv(os.path.join(wd, "kinship.tsv"), krows,
              ["a", "b", "role_a", "role_b", "n_het_het", "n_opp_hom", "phi", "relation"])

    # screen summary
    print(f"\n{'estimate':44s} {'n':>3s} {'4fold sites':>12s} {'piS':>10s} {'piN/piS [95% CI]':>26s}")
    for r in rows:
        print(f"{r['label']:44s} {r['n_ind']:>3d} {r['fold4_sites']:>12,d} {float(r['piS']):>10.6f} "
              f"{float(r['piN_piS']):>8.4f} [{r['ci_low']}-{r['ci_high']}]")
    ind_pool = [w[i] for i in pool]
    print(f"\npool individuals piN/piS: {min(ind_pool):.4f}-{max(ind_pool):.4f} (SD {np.std(ind_pool, ddof=1):.4f}); "
          f"core-outside gap in the main data ~0.057")
    print("\ncontrasts (a - b, paired gene bootstrap):")
    for c in con:
        extra = f"; F 4-fold {c['F_4fold']}, 0-fold {c['F_0fold']}" if c["F_4fold"] else ""
        print(f"  {c['contrast']:42s} piN/piS {c['piN_piS_a']} - {c['piN_piS_b']} = {c['diff']} [{c['diff_ci']}]; "
              f"piS ratio {c['piS_ratio']} [{c['piS_ratio_ci']}]{extra}")
    rel = [k for k in krows if k["relation"] in ("duplicate/clone", "1st degree")]
    if rel:
        print("\nWARNING close relatives / clones (set one of each pair to 'exclude' in samples.tsv if both are "
              "'pool', then rerun; the extraction is reused):")
        for k in rel:
            print(f"  {k['a']} - {k['b']}: phi {k['phi']} ({k['relation']}; roles {k['role_a']}/{k['role_b']})")
    else:
        print("\nkinship: no clones or first-degree relatives among the samples")
    s08 = os.path.join(B.orig_outdir, f"{sp}.pinpis_summary.tsv")
    if os.path.exists(s08):
        r0 = read_tsv(s08)[0]
        print(f"(for reference: paper value of the original from pin_pis.py, all-site denominator: piN/piS "
              f"{float(r0['piN_piS']):.4f} [{r0['ci_low']}-{r0['ci_high']}], piS {float(r0['piS']):.6f})")
    plot(rows, groups, os.path.join(wd, "population_pinpis"), sp)
    say(f"done -> {wd}/summary.tsv, contrasts.tsv, kinship.tsv, population_pinpis.png/.pdf")


def plot(rows, groups, prefix, sp):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ind = [r for r in rows if r["kind"] == "individual"]
    order = {"pool": 0, "extra": 1, "original": 2}
    ind.sort(key=lambda r: (order.get(r["role"], 3), r["group"], r["label"]))
    pops = [r for r in rows if r["kind"] == "population"]
    col = {"pool": "#2b6cb0", "extra": "#888888", "original": "#c05621"}
    pop_col = ["#1a202c", "#2f855a", "#805ad5", "#b7791f"]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.3))
    for a, (key, lo_k, hi_k, ylab) in zip(ax, (("piS", "piS_ci_low", "piS_ci_high", "π$_S$ (4-fold)"),
                                              ("piN_piS", "ci_low", "ci_high", "π$_N$/π$_S$"))):
        for x, r in enumerate(ind):
            y, lo, hi = float(r[key]), float(r[lo_k]), float(r[hi_k])
            a.errorbar(x, y, yerr=[[y - lo], [hi - y]], marker="D" if r["role"] == "original" else "o",
                       color=col.get(r["role"], "#888"), ms=6, capsize=0, elinewidth=0.9, ls="none")
        for k, r in enumerate(pops):
            y, lo, hi = float(r[key]), float(r[lo_k]), float(r[hi_k])
            c = pop_col[k % len(pop_col)]
            a.axhline(y, color=c, lw=1.2, ls="-" if k == 0 else "--", label=f"population {r['group']} (n {r['n_ind']})")
            if k == 0:
                a.axhspan(lo, hi, color=c, alpha=0.10, lw=0)
        a.set_xticks(range(len(ind)))
        a.set_xticklabels([r["label"] for r in ind], rotation=45, ha="right", fontsize=8)
        a.set_ylabel(ylab)
        a.spines[["top", "right"]].set_visible(False)
    ax[1].axhspan(*CORE_RANGE, color="#2b6cb0", alpha=0.06, lw=0)
    ax[1].text(0.99, sum(CORE_RANGE) / 2, "core range (main data)", transform=ax[1].get_yaxis_transform(),
               ha="right", va="center", fontsize=6.5, color="#2b6cb0")
    from matplotlib.lines import Line2D
    h = [Line2D([], [], marker="o", ls="none", color=col["pool"], label="pool individual"),
         Line2D([], [], marker="o", ls="none", color=col["extra"], label="extra individual"),
         Line2D([], [], marker="D", ls="none", color=col["original"], label="original (paper)")]
    h += ax[0].get_legend_handles_labels()[0]
    ax[0].legend(handles=h, frameon=False, fontsize=7, loc="best")
    ax[0].set_title("A", loc="left", fontweight="bold")
    ax[1].set_title("B", loc="left", fontweight="bold")
    fig.suptitle(sp.replace("_", " "), fontstyle="italic", fontsize=10)
    fig.tight_layout()
    fig.savefig(prefix + ".png", dpi=200)
    fig.savefig(prefix + ".pdf")
    plt.close(fig)


def cmd_run(args):
    if not args.fg:
        B = Base(args.base, args.table, args.orig_outdir)
        return launch_background(args, workdir(args, B.species(args.species)))
    m = args.marker
    if m:
        open(m + ".running", "w").write(f"{os.getpid()} {dt.datetime.now().isoformat()}\n")
    try:
        _run(args)
    except BaseException:
        if m:
            os.replace(m + ".running", m + ".failed")
        raise
    if m:
        os.replace(m + ".running", m + ".done")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["sheet", "run"])
    ap.add_argument("--species", default="Malus_sylvestris")
    ap.add_argument("--base", default=".", help="malus working dir (default: current dir)")
    ap.add_argument("--table", default="species_table.tsv")
    ap.add_argument("--orig-outdir", default="selection/v2", help="original pin_pis.py outputs (relative to --base)")
    ap.add_argument("--workdir", help="default popval_<epithet>/population (relative to --base)")
    ap.add_argument("--repdirs", nargs="+", default=["popval_sylvestris", "replicates"],
                    help="sheet: 01_second_individuals.py output folders searched for <species>__* samples")
    ap.add_argument("--force", action="store_true", help="sheet: overwrite samples.tsv")
    ap.add_argument("--threads", type=int, default=max(1, min(24, (os.cpu_count() or 4) - 3)),
                    help="parallel bcftools extraction jobs")
    ap.add_argument("--cpu-jobs", type=int, default=8,
                    help="parallel chromosomes in compute (~0.5-1 GB RAM each)")
    ap.add_argument("--min-called", type=int, help="pool samples callable for a site to be used (default 80%%)")
    ap.add_argument("--min-group", type=int, default=3, help="pool members needed for a per-group estimate")
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--fg", action="store_true", help="run in the foreground")
    ap.add_argument("--marker", help=argparse.SUPPRESS)
    args = ap.parse_args()
    {"sheet": cmd_sheet, "run": cmd_run}[args.step](args)


if __name__ == "__main__":
    main()
