#!/usr/bin/env python3
"""02_allele_balance.py - allele-balance QC of every sample.

Used for: Methods: allele-balance screen; Supplementary Table (sample checks); Supplementary Data S3.

Why: the original M. ioensis library (PI590008) carried excess heterozygous calls with skewed allele fractions
(16% outside 25-75% vs 9% for the same genotype from another library, despite twice the depth), and its piN/piS was
~0.03 too high. That was found only because the same tree had been sequenced twice. This screen applies the same
test to every sample on its own.

Metric (depth-corrected): for each heterozygous call with read depth t (sum of INFO/DP4) between --min-dp and the
sample's max DP, a true heterozygote has alt fraction ~ Binomial(t, 0.5)/t. The expected number of calls with alt
fraction < 0.25 or > 0.75 is the sum over calls of P(Binom(t, 0.5) outside [0.25t, 0.75t]); the observed count over
the expected is O/E. Clean samples sit at a similar O/E (mapping bias and paralogues push all of them a bit above 1);
error- or contamination-rich libraries sit clearly higher. Also reported: the raw skewed fraction, the mean alt
fraction (reference bias), and the share of hets with alt fraction < 0.2 (contamination signature: a minor second
genotype shows up as low-fraction 'hets').

Samples: main samples  <sp>/<sp>_<run>.vcf.gz (species include = yes in species_table.tsv)
         second individuals replicates/<sp>__<id>/<sp>__<id>.allsites.vcf.gz  (and --extra GLOBs, e.g. population
         trees: "popval_*/swarm/*/*.vcf.gz"); max DP from het_only_summary.tsv / call.done (else 3x median depth).
Only the first --n-chrom chromosomes of each species' target_len.lst are read (default 3; plenty of hets).

Run from the working directory (bcftools on PATH; runs in parallel; ~1-3 min per sample):
  python3 scripts/03_samples/02_allele_balance.py
  python3 scripts/03_samples/02_allele_balance.py --extra "popval_ioensis/swarm/*/*.vcf.gz"
-> qc/allele_balance.tsv (sorted by O/E) and a summary on screen. Known reference points: ioensis original
   PI590008 (bad library) vs PI590007 (same genotype, clean).
"""
import argparse
import csv
import glob
import math
import os
import re
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor

RUN_RE = re.compile(r"_([SED]RR\d+)\.vcf\.gz$")
_TAIL = {}


def tail_prob(t):
    """P(Binom(t, 0.5) / t < 0.25 or > 0.75), exact."""
    if t in _TAIL:
        return _TAIL[t]
    lo, hi = 0.25 * t, 0.75 * t
    p = sum(math.comb(t, k) for k in range(t + 1) if k < lo or k > hi) / 2 ** t
    _TAIL[t] = p
    return p


def read_tsv(p):
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_done(p):
    d = {}
    if os.path.exists(p):
        for line in open(p):
            if "\t" in line:
                k, v = line.rstrip("\n").split("\t", 1)
                d[k] = v
    return d


def chroms(sp, n):
    f = os.path.join(sp, "target_len.lst")
    if not os.path.exists(f):
        return []
    return [l.split()[0] for l in open(f) if l.strip()][:n]


def species_of(name):
    m = re.match(r"(Malus_[A-Za-z_]+?)(?:__|_[SED]RR|\.)", os.path.basename(name))
    return m.group(1) if m else None


def run_one(task):
    label, kind, sp, vcf, maxdp, chs, min_dp = task
    n = obs = low = 0
    exp = 0.0
    fsum = 0.0
    for c in chs:
        cmd = ["bcftools", "query", "-r", c, "-i", 'GT="het"', "-f", "%INFO/DP4\n", vcf]
        try:
            p = subprocess.run(cmd, capture_output=True, text=True, check=True)
        except (subprocess.CalledProcessError, FileNotFoundError) as e:
            return dict(label=label, kind=kind, species=sp, vcf=vcf, error=str(e)[:120])
        for line in p.stdout.splitlines():
            x = line.split(",")
            if len(x) != 4:
                continue
            try:
                r1, r2, a1, a2 = (int(v) for v in x)
            except ValueError:
                continue
            t = r1 + r2 + a1 + a2
            if t < min_dp or (maxdp and t > maxdp):
                continue
            f = (a1 + a2) / t
            n += 1
            fsum += f
            if f < 0.25 or f > 0.75:
                obs += 1
            if f < 0.2:
                low += 1
            exp += tail_prob(t)
    if not n:
        return dict(label=label, kind=kind, species=sp, vcf=vcf, error="no hets")
    return dict(label=label, kind=kind, species=sp, vcf=vcf, hets=n, max_dp=maxdp or "",
                skewed_frac=obs / n, expected_frac=exp / n, O_E=obs / exp if exp else float("nan"),
                mean_alt_frac=fsum / n, low_alt_frac=low / n, error="")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", default="species_table.tsv")
    ap.add_argument("--repdir", default="replicates")
    ap.add_argument("--extra", nargs="*", default=[], help="more VCF globs (e.g. population trees)")
    ap.add_argument("--n-chrom", type=int, default=3)
    ap.add_argument("--min-dp", type=int, default=10)
    ap.add_argument("--jobs", type=int, default=12)
    ap.add_argument("--out", default="qc/allele_balance.tsv")
    ap.add_argument("--flag", type=float, default=1.5, help="flag samples with O/E above this x the median")
    a = ap.parse_args()

    incl = [r["species"] for r in read_tsv(a.table) if r["include"].strip().lower() == "yes"
            and r["species"].startswith("Malus_")]
    hos = {r["species"]: r for r in read_tsv("het_only_summary.tsv")} if os.path.exists("het_only_summary.tsv") else {}
    tasks, seen = [], set()
    for sp in incl:
        for v in sorted(glob.glob(os.path.join(sp, f"{sp}_*.vcf.gz"))):
            if RUN_RE.search(v) and v not in seen:
                seen.add(v)
                mx = int(float(hos.get(sp, {}).get("max_dp") or 0))
                tasks.append((f"{sp} (main, {RUN_RE.search(v).group(1)})", "main", sp, v, mx, chroms(sp, a.n_chrom), a.min_dp))
    for d in sorted(glob.glob(os.path.join(a.repdir, "Malus_*__*"))):
        rid = os.path.basename(d)
        v = os.path.join(d, f"{rid}.allsites.vcf.gz")
        sp = rid.split("__")[0]
        if os.path.exists(v) and sp in incl and v not in seen:
            seen.add(v)
            mx = int(float(read_done(os.path.join(d, "call.done")).get("max_dp") or 0))
            tasks.append((rid, "second", sp, v, mx, chroms(sp, a.n_chrom), a.min_dp))
    for g in a.extra:
        for v in sorted(glob.glob(g)):
            sp = species_of(v)
            if v in seen or not sp:
                continue
            seen.add(v)
            d = os.path.dirname(v)
            mx = int(float(read_done(os.path.join(d, "call.done")).get("max_dp") or 0))
            tasks.append((os.path.basename(d) or os.path.basename(v), "extra", sp, v, mx, chroms(sp, a.n_chrom), a.min_dp))
    tasks = [t for t in tasks if t[5]]
    if not tasks:
        sys.exit("no samples found")
    print(f"{len(tasks)} samples, {a.n_chrom} chromosomes each, hets with DP >= {a.min_dp} (and <= max DP)")
    with ProcessPoolExecutor(max_workers=a.jobs) as ex:
        res = list(ex.map(run_one, tasks))
    ok = sorted([r for r in res if not r["error"]], key=lambda r: -r["O_E"])
    bad = [r for r in res if r["error"]]
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    cols = ["label", "kind", "species", "hets", "max_dp", "skewed_frac", "expected_frac", "O_E", "mean_alt_frac",
            "low_alt_frac", "vcf", "error"]
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in ok + bad:
            w.writerow({k: (f"{v:.4f}" if isinstance(v, float) else v) for k, v in r.items()})
    oe = sorted(r["O_E"] for r in ok)
    med = oe[len(oe) // 2]
    cut = a.flag * med
    print(f"\nO/E of skewed hets: median {med:.2f}, range {oe[0]:.2f}-{oe[-1]:.2f}; flagged = O/E > {a.flag:g} x median "
          f"({cut:.2f})\n")
    print(f"{'sample':48s} {'kind':6s} {'hets':>8s} {'skewed':>7s} {'expect':>7s} {'O/E':>6s} {'alt':>6s} {'<0.2':>6s}")
    for r in ok:
        flag = "  <- FLAG" if r["O_E"] > cut else ""
        print(f"{r['label'][:48]:48s} {r['kind']:6s} {r['hets']:8d} {r['skewed_frac']:7.3f} {r['expected_frac']:7.3f} "
              f"{r['O_E']:6.2f} {r['mean_alt_frac']:6.3f} {r['low_alt_frac']:6.3f}{flag}")
    for r in bad:
        print(f"{r['label'][:48]:48s} ERROR {r['error']}")
    print(f"\n-> {a.out}\n   reference: ioensis original PI590008 = bad library; PI590007 (popval_ioensis) = same genotype, clean")


if __name__ == "__main__":
    main()
