#!/usr/bin/env python3
"""04_ld_decay.py - decay of linkage disequilibrium in the population samples, to compare the population-scaled
recombination rate (rho = 4 Ne r) with the population-scaled mutation rate (theta ~ pi4) between lineages.

Used for: Linkage disequilibrium decay, rho/theta (Supplementary Table: population genetics).

Why: the outside-core excess of piN/piS is not demography, inbreeding or DFE shape. One remaining explanation is
weaker effective recombination outside the core (selfing, apomixis, clonal spread, recombination landscape):
more linked selection -> less efficient purifying selection -> higher piN/piS at the same piS. That predicts a
LOWER rho/theta (recombination per mutation, independent of Ne) in the outside-core population. Equal rho/theta
argues against it.

Method
  Per population: the all-sites VCFs of --trees trees (swarmgenomics_sample.bash: <tree folder>/<id>_<run>.vcf.gz), restricted to
  --chroms chromosomes; per tree INFO/DP in [max(5, mean/3), 2*mean] (as roh.sh), no indels; merged with bcftools;
  biallelic SNPs called in every tree, minor-allele count >= --mac (default 2 of 2n alleles).
  r^2 = squared correlation of genotype dosages (0/1/2) between SNP pairs (unphased; Rogers & Huff 2009).
  --pairs random pairs per population: random SNP + log-uniform distance up to --max-dist; pairs binned by
  distance. Hill & Weir (1988) expectation fitted to the binned means (n = number of trees) gives
  C = rho * d, i.e. rho per bp. rho/theta with theta = pi of the same callable sites (default; all site
  classes, same filters) or --theta LABEL=value.
  Uncertainty: block bootstrap over --block-bp blocks (default 1 Mb) of the first SNP, --boot refits.
  All populations use the same number of trees, so the curves compare directly even though genotype r^2 is
  not haplotype r^2 (absolute rho is approximate; the ratio between populations is the result).
Outputs <out>.tsv (per population: SNPs, pairs, rho/bp with CI, half-decay distance, rho/theta with CI),
<out>_bins.tsv (binned r^2), <out>.pdf/.png (decay curves + fits).

Usage (from the working directory; long -> background)
  nohup python3 scripts/08_dfe_popgen/04_ld_decay.py \\
     --pop "sylvestris DK=popval_sylvestris_dk/swarm/Malus_sylvestris__SAMN495574*" \\
           "baccata=popval_baccata/swarm/Malus_baccata__SAMN4955749[9]" ... \\
     --trees 6 --chroms 3 \\
     --out popgen/ld_decay > popgen/ld_decay.log 2>&1 &
  Give each population's POOL trees only (non-diploid, relatives and the second baccata population excluded),
  as explicit folders or globs; the first --trees of each list are used.
"""
import argparse
import glob
import os
import subprocess
import sys
import tempfile

import numpy as np


def sh(cmd, **kw):
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True, **kw)
    if r.returncode != 0:
        sys.exit(f"command failed: {cmd}\n{r.stderr[-2000:]}")
    return r.stdout


def tree_vcf(folder):
    folder = folder.rstrip("/")
    rid = os.path.basename(folder)
    c = [f for f in glob.glob(os.path.join(folder, f"{rid}_*.vcf.gz"))
         if not any(x in f for x in ("het_only", "concat", "filtered"))]
    if not c:
        sys.exit(f"no all-sites VCF in {folder}")
    return c[0]


def chrom_list(vcf, folder, n_or_names, bcftools):
    if not n_or_names.isdigit():
        return n_or_names.split(",")
    tl = os.path.join(folder, "target_len.lst")
    idx = sh(f"{bcftools} index -s {vcf}").split("\n")
    lens = {}
    for line in idx:
        f = line.split("\t")
        if len(f) >= 2:
            lens[f[0]] = int(f[1]) if f[1].isdigit() else 0
    if os.path.exists(tl):
        keep = {l.split()[0] for l in open(tl) if l.strip()}
        lens = {k: v for k, v in lens.items() if k in keep}
    # index -s gives record counts, a proxy for length; take the largest
    return [k for k, _ in sorted(lens.items(), key=lambda t: -t[1])[:int(n_or_names)]]


def filtered_bcf(vcf, chroms, tmp, bcftools, label):
    longest = chroms[0]
    mean = float(sh(f"{bcftools} query -r {longest} -f '%INFO/DP\\n' {vcf} | "
                    "awk '$1 != \".\" {s += $1; n++} END {if (n) printf \"%.1f\", s / n; else print 0}'") or 0)
    lo, hi = max(5, int(mean / 3)), int(2 * mean)
    out = os.path.join(tmp, f"{label}.bcf")
    sh(f"{bcftools} view -r {','.join(chroms)} -V indels -i 'INFO/DP>={lo} && INFO/DP<={hi}' -Ob -o {out} {vcf} "
       f"&& {bcftools} index -f {out}")
    return out, mean


def load_population(label, folders, n, chroms_arg, mac, bcftools, tmp):
    folders = folders[:n]
    if len(folders) < n:
        sys.exit(f"{label}: only {len(folders)} tree folders (need --trees {n})")
    vcfs = [tree_vcf(f) for f in folders]
    chroms = chrom_list(vcfs[0], folders[0], chroms_arg, bcftools)
    bcfs = []
    for k, v in enumerate(vcfs):
        b, m = filtered_bcf(v, chroms, tmp, bcftools, f"{label.replace(' ', '_')}_{k}")
        bcfs.append(b)
        print(f"  {label}: {os.path.basename(v)} mean DP {m:.0f}", flush=True)
    merged = os.path.join(tmp, f"{label.replace(' ', '_')}_merged.bcf")
    sh(f"{bcftools} merge --force-samples -m none -Ob -o {merged} {' '.join(bcfs)} && {bcftools} index -f {merged}")
    n_sites = int(sh(f"{bcftools} view -H -i 'F_MISSING=0' {merged} | wc -l").strip() or 0)
    q = sh(f"{bcftools} view -m2 -M2 -v snps -i 'F_MISSING=0' {merged} | "
           f"{bcftools} query -f '%CHROM\\t%POS[\\t%GT]\\n'")
    chrom, pos, G = [], [], []
    pi_sum = 0.0
    for line in q.splitlines():
        f = line.split("\t")
        g = []
        for x in f[2:]:
            a = x.replace("|", "/").split("/")
            if len(a) != 2 or "." in a:
                break
            g.append(int(a[0] != "0") + int(a[1] != "0"))
        else:
            s = sum(g)
            pi_sum += 2 * s * (2 * n - s) / (2 * n * (2 * n - 1))
            if mac <= s <= 2 * n - mac and len(set(g)) > 1:
                chrom.append(f[0])
                pos.append(int(f[1]))
                G.append(g)
    pi = pi_sum / n_sites if n_sites else float("nan")
    return np.array(chrom), np.array(pos), np.array(G, float), chroms, pi, n_sites


def sample_pairs(chrom, pos, G, n_pairs, max_dist, min_dist, rng):
    """Random pairs: SNP i, then the SNP nearest to pos_i + d (d log-uniform), same chromosome."""
    out_d, out_r2, out_blk = [], [], []
    Z = (G - G.mean(1, keepdims=True)) / G.std(1, keepdims=True)
    nT = G.shape[1]
    for c in np.unique(chrom):
        idx = np.nonzero(chrom == c)[0]
        if len(idx) < 100:
            continue
        p = pos[idx]
        k = int(n_pairs * len(idx) / len(pos))
        i = rng.integers(0, len(idx), k)
        d = np.exp(rng.uniform(np.log(min_dist), np.log(max_dist), k))
        j = np.searchsorted(p, p[i] + d)
        ok = j < len(idx)
        i, j = i[ok], j[ok]
        dd = p[j] - p[i]
        ok = (dd > 0) & (dd <= max_dist)
        i, j, dd = i[ok], j[ok], dd[ok]
        r = (Z[idx[i]] * Z[idx[j]]).sum(1) / nT
        out_d.append(dd)
        out_r2.append(r ** 2)
        out_blk.append(np.array([f"{c}:{x}" for x in (p[i] // 1)], dtype=object))
    return np.concatenate(out_d), np.concatenate(out_r2), np.concatenate(out_blk)


def hill_weir(C, n):
    return ((10 + C) / ((2 + C) * (11 + C))) * (1 + ((3 + C) * (12 + 12 * C + C ** 2)) / (n * (2 + C) * (11 + C)))


def fit_rho(d, r2, n, edges):
    from scipy.optimize import minimize_scalar
    b = np.digitize(d, edges) - 1
    mids, means, cnt = [], [], []
    for k in range(len(edges) - 1):
        m = b == k
        if m.sum() >= 20:
            mids.append(np.sqrt(edges[k] * edges[k + 1]))
            means.append(r2[m].mean())
            cnt.append(m.sum())
    mids, means, cnt = map(np.array, (mids, means, cnt))
    f = lambda lr: float((cnt * (means - hill_weir(10 ** lr * mids, n)) ** 2).sum())  # noqa: E731
    res = minimize_scalar(f, bounds=(-8, 0), method="bounded")
    return 10 ** res.x, mids, means, cnt


def half_decay(rho, n, rmax=1e6):
    base = hill_weir(1e9, n)
    top = hill_weir(0, n)
    target = base + (top - base) / 2
    lo, hi = 1.0, rmax
    for _ in range(80):
        mid = np.sqrt(lo * hi)
        if hill_weir(rho * mid, n) > target:
            lo = mid
        else:
            hi = mid
    return mid


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pop", nargs="+", required=True, help="LABEL=folder[,folder...] or LABEL=glob")
    ap.add_argument("--trees", type=int, default=6)
    ap.add_argument("--chroms", default="3", help="number of largest chromosomes, or comma-separated names")
    ap.add_argument("--mac", type=int, default=2)
    ap.add_argument("--pairs", type=int, default=400000)
    ap.add_argument("--max-dist", type=float, default=50000)
    ap.add_argument("--min-dist", type=float, default=50)
    ap.add_argument("--block-bp", type=int, default=1000000)
    ap.add_argument("--boot", type=int, default=200)
    ap.add_argument("--theta", nargs="*", default=[], help="LABEL=pi4")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", default="popgen/ld_decay")
    ap.add_argument("--bcftools", default="bcftools")
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    theta = {t.split("=")[0]: float(t.split("=")[1]) for t in a.theta}
    edges = np.geomspace(a.min_dist, a.max_dist, 25)
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    res, bins = [], []
    with tempfile.TemporaryDirectory(dir=os.path.dirname(a.out) or ".") as tmp:
        for p in a.pop:
            label, spec = p.split("=", 1)
            folders = []
            for s in spec.split(","):
                folders += sorted(g for g in glob.glob(s) if os.path.isdir(g)) or [s]
            print(f"{label}: {len(folders)} tree folders, using {a.trees}", flush=True)
            chrom, pos, G, chroms, pi_own, n_sites = load_population(label, folders, a.trees, a.chroms, a.mac,
                                                                     a.bcftools, tmp)
            print(f"  {label}: {len(pos):,} SNPs (mac >= {a.mac}) of {n_sites:,} sites callable in all trees on "
                  f"{', '.join(chroms)}; pi {pi_own:.5f}", flush=True)
            d, r2, blk_raw = sample_pairs(chrom, pos, G, a.pairs, a.max_dist, a.min_dist, rng)
            blk = np.array([f"{x.split(':')[0]}:{int(x.split(':')[1]) // a.block_bp}" for x in blk_raw])
            rho, mids, means, cnt = fit_rho(d, r2, a.trees, edges)
            ub, inv = np.unique(blk, return_inverse=True)
            groups = [np.nonzero(inv == k)[0] for k in range(len(ub))]
            boots = []
            for _ in range(a.boot):
                take = np.concatenate([groups[k] for k in rng.integers(0, len(groups), len(groups))])
                boots.append(fit_rho(d[take], r2[take], a.trees, edges)[0])
            lo, hi = np.percentile(boots, [2.5, 97.5])
            th = theta.get(label, pi_own)   # default: pi of the same callable sites (all site classes)
            row = dict(population=label, trees=a.trees, snps=len(pos), pairs=len(d), rho_per_bp=rho, rho_lo=lo,
                       rho_hi=hi, pi_sites=pi_own, half_decay_bp=half_decay(rho, a.trees),
                       theta=th if th else float("nan"),
                       rho_over_theta=rho / th if th else float("nan"),
                       rot_lo=lo / th if th else float("nan"), rot_hi=hi / th if th else float("nan"))
            res.append(row)
            for m, v, c in zip(mids, means, cnt):
                bins.append(dict(population=label, dist_bp=m, mean_r2=v, pairs=c))
            print(f"  {label}: rho {rho:.3g}/bp ({lo:.3g}-{hi:.3g}); half decay {row['half_decay_bp']:,.0f} bp"
                  + (f"; rho/theta {row['rho_over_theta']:.3g} ({row['rot_lo']:.3g}-{row['rot_hi']:.3g})" if th else ""),
                  flush=True)
    keys = list(res[0])
    with open(a.out + ".tsv", "w") as fh:
        fh.write("\t".join(keys) + "\n")
        for r in res:
            fh.write("\t".join(str(r[k]) if isinstance(r[k], str) else f"{r[k]:.5g}" for k in keys) + "\n")
    with open(a.out + "_bins.tsv", "w") as fh:
        fh.write("population\tdist_bp\tmean_r2\tpairs\n")
        for b in bins:
            fh.write(f"{b['population']}\t{b['dist_bp']:.1f}\t{b['mean_r2']:.5f}\t{b['pairs']}\n")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(4.5, 3.2))
    cols = ["#335d3b", "#7fa37c", "#c2585a", "#8c857b", "#2b2b29"]
    g = np.geomspace(a.min_dist, a.max_dist, 200)
    for k, r in enumerate(res):
        bb = [b for b in bins if b["population"] == r["population"]]
        c = cols[k % len(cols)]
        ax.scatter([b["dist_bp"] for b in bb], [b["mean_r2"] for b in bb], s=10, color=c)
        ax.plot(g, hill_weir(r["rho_per_bp"] * g, a.trees), color=c, lw=1, label=r["population"])
    ax.set_xscale("log")
    ax.set_xlabel("distance (bp)")
    ax.set_ylabel(r"mean $r^2$ (genotypes)")
    ax.legend(frameon=False, fontsize=7)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(a.out + ".pdf")
    fig.savefig(a.out + ".png", dpi=300)
    print(f"\n{'population':16s} {'SNPs':>9s} {'rho/bp':>10s} {'95% CI':>21s} {'half decay':>11s} {'rho/theta':>10s}")
    for r in res:
        print(f"{r['population']:16s} {r['snps']:9,d} {r['rho_per_bp']:10.3g} {r['rho_lo']:10.3g}-{r['rho_hi']:<10.3g} "
              f"{r['half_decay_bp']:11,.0f} {r['rho_over_theta']:10.3g}")
    print(f"-> {a.out}.tsv, {a.out}_bins.tsv, {a.out}.pdf/.png")


if __name__ == "__main__":
    main()
