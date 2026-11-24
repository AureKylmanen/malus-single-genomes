#!/usr/bin/env python3
"""f1_test.py - F1-hybrid test from single genomes after Weyna, Bourouina, Galtier & Romiguier (2022, MBE 39:
msac071), applied to the per-gene heterozygosity of the pin_pis.py tables.

Used for: Single-genome F1 test of Weyna et al. 2022 (Supplementary Table: hybrid ancestry).

Model (their eq. 1-2): at locus i of length l_i, the two alleles of a diploid differ at n_i sites,
  n_i ~ Poisson(l_i (u X_i + g)),  X_i ~ Exp(1),
u = 4 Ne mu (ancestral population mutation rate), g = 2 t_s mu (divergence between the parental lineages; 0 in a
non-hybrid). A non-hybrid has the large variance of coalescence times of one population (g = 0); in an F1 every
locus carries the same extra divergence, so differences are MORE SIMILAR across loci than the standard coalescent
allows -> g > 0. Diagnostic: g/u (not tied to overall heterozygosity). Weyna et al.: g/u near 0 in non-hybrids
(0.012 in ant males/queens), >= 1 in ant hybrid workers (1.07), 0.42 in mules/hinnies -> g/u >= 1 is conservative;
below 1 a true F1 is still possible when the parental lineages are not fully sorted (t_s < 2 Ne).
Expectation for Malus: the two core clades are barely sorted (core gCF 3-7%), so even a true F1 between them should
give g/u < 1. The useful contrast is therefore the uniformly heterozygous genomes against controls processed the
same way (sylvestris DK and baccata PS trees, low-heterozygosity core genomes, mosaic second trees, outside-core
genomes), not the absolute threshold.

Loci = genes (pin_pis.py per-gene table: 4fold_het / 4fold_sites by default; --sites 04 adds 0-fold sites, more data but
under selection). Loci with < --min-sites sites are dropped. Assumes no recombination within a locus and
independent loci (approximate for genes). Maximum likelihood (Gauss-Laguerre integration over X), 95% CI from
--boot locus bootstraps.

Input: LABEL=PATH to an pin_pis.py per-gene table (<sp>.pinpis_genes.tsv), several allowed; globs in PATH allowed (label =
LABEL_<file stem>). Outputs <out>.tsv and <out>.pdf/.png (g/u per genome with CI).
Usage (from the working directory)
  python3 scripts/04_hybrids/f1_test.py --genome \\
     floribunda=selection/v2/Malus_floribunda.pinpis_genes.tsv ... \\
     "sylDK=popval_sylvestris_dk/Malus_sylvestris__SAMN*/*pinpis_genes.tsv" --out popgen/f1_test
  python3 scripts/04_hybrids/f1_test.py --test      # simulation self-test
"""
import argparse
import csv
import glob
import os
import sys

import numpy as np
from scipy.optimize import minimize
from scipy.special import gammaln

XL, WL = np.polynomial.laguerre.laggauss(40)   # int_0^inf f(x) e^-x dx ~ sum w f(x)


def loglik(params, k, l):
    lu, lg = params
    u, g = np.exp(lu), np.exp(lg)
    lam = l[:, None] * (u * XL[None, :] + g)               # loci x nodes
    lp = k[:, None] * np.log(lam) - lam - gammaln(k + 1)[:, None]
    m = lp.max(1, keepdims=True)
    return float((m[:, 0] + np.log((np.exp(lp - m) * WL[None, :]).sum(1))).sum())


def fit(k, l, start=None):
    h = k.sum() / l.sum()
    best = None
    starts = [start] if start is not None else [[np.log(h * (1 - fg)), np.log(max(h * fg, 1e-9))]
                                                for fg in (1e-3, 0.1, 0.5, 0.9)]   # share of het put in g
    for x0 in starts:
        r = minimize(lambda p: -loglik(p, k, l), x0, method="Nelder-Mead",
                     options=dict(xatol=1e-6, fatol=1e-6, maxiter=4000))
        if best is None or r.fun < best.fun:
            best = r
    u, g = np.exp(best.x)
    return u, g, -best.fun, best.x


def read_table(path, sites, min_sites):
    k, l = [], []
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            try:
                h, s = float(r["4fold_het"]), float(r["4fold_sites"])
                if sites == "04":
                    h += float(r["0fold_het"])
                    s += float(r["0fold_sites"])
            except (KeyError, ValueError):
                continue
            if s >= min_sites:
                k.append(h)
                l.append(s)
    return np.array(k), np.array(l)


def analyse(label, k, l, boot, rng):
    u, g, ll, xbest = fit(k, l)
    # likelihood-ratio test against g = 0 (one-sided boundary: chi2 mixture 0.5 chi2_0 + 0.5 chi2_1)
    from scipy.optimize import minimize_scalar
    r0 = minimize_scalar(lambda lu: -loglik([lu, np.log(1e-12)], k, l), bounds=(np.log(1e-6), np.log(1)),
                         method="bounded")
    lr = max(0.0, 2 * (ll + r0.fun))
    from scipy.stats import chi2
    p = 0.5 * chi2.sf(lr, 1) if lr > 0 else 1.0
    bs = []
    for _ in range(boot):
        i = rng.integers(0, len(k), len(k))
        bu, bg, _, _ = fit(k[i], l[i], start=list(xbest))
        bs.append((bu, bg, bg / bu))
    bs = np.array(bs) if bs else np.full((1, 3), np.nan)
    lo, hi = np.nanpercentile(bs, [2.5, 97.5], axis=0)
    return dict(genome=label, loci=len(k), het=k.sum() / l.sum(), u=u, g=g, g_over_u=g / u, gu_lo=lo[2],
                gu_hi=hi[2], u_lo=lo[0], u_hi=hi[0], g_lo=lo[1], g_hi=hi[1], LR_g0=lr, p_g0=p)


def simulate(n_loci, u, g, rng, lmin=150, lmax=600):
    l = rng.integers(lmin, lmax, n_loci).astype(float)
    x = rng.exponential(1.0, n_loci)
    return rng.poisson(l * (u * x + g)).astype(float), l


def self_test(boot):
    rng = np.random.default_rng(3)
    rows = []
    for lab, u, g in (("non-hybrid u .005", 0.005, 0.0), ("non-hybrid u .015", 0.015, 0.0),
                      ("F1 g/u 0.5", 0.005, 0.0025), ("F1 g/u 1", 0.005, 0.005), ("F1 g/u 2", 0.005, 0.01)):
        k, l = simulate(4000, u, g, rng)
        rows.append(analyse(lab, k, l, boot, rng))
    for r in rows:
        print(f"{r['genome']:20s} u {r['u']:.4f} g {r['g']:.4f} g/u {r['g_over_u']:.3f} "
              f"({r['gu_lo']:.3f}-{r['gu_hi']:.3f})  p(g=0) {r['p_g0']:.2g}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genome", nargs="*", default=[], help="LABEL=PATH (pin_pis.py per-gene table; glob allowed)")
    ap.add_argument("--sites", choices=["4", "04"], default="4")
    ap.add_argument("--min-sites", type=int, default=100)
    ap.add_argument("--boot", type=int, default=100)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", default="popgen/f1_test")
    ap.add_argument("--test", action="store_true")
    a = ap.parse_args()
    if a.test:
        return self_test(min(a.boot, 30))
    rng = np.random.default_rng(a.seed)
    rows = []
    for gspec in a.genome:
        label, pat = gspec.split("=", 1)
        files = sorted(glob.glob(pat)) or [pat]
        for f in files:
            if not os.path.exists(f):
                sys.exit(f"missing {f}")
            lab = label if len(files) == 1 else f"{label}_{os.path.basename(f).split('.')[0].split('__')[-1]}"
            k, l = read_table(f, a.sites, a.min_sites)
            r = analyse(lab, k, l, a.boot, rng)
            rows.append(r)
            print(f"{lab:28s} loci {r['loci']:6d} het {r['het']:.5f}  u {r['u']:.5f}  g {r['g']:.5f}  "
                  f"g/u {r['g_over_u']:.3f} ({r['gu_lo']:.3f}-{r['gu_hi']:.3f})  p(g=0) {r['p_g0']:.2g}", flush=True)
    if not rows:
        sys.exit("no genomes (--genome) given")
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    keys = list(rows[0])
    with open(a.out + ".tsv", "w") as fh:
        fh.write("\t".join(keys) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[k]) if isinstance(r[k], (str, int)) else f"{r[k]:.6g}" for k in keys) + "\n")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(1.5 + 0.4 * len(rows), 3.2))
    x = np.arange(len(rows))
    y = np.array([r["g_over_u"] for r in rows])
    lo = np.array([r["gu_lo"] for r in rows])
    hi = np.array([r["gu_hi"] for r in rows])
    # the bootstrap interval need not contain the ML estimate (boundary at g = 0): clip for drawing
    ax.errorbar(x, y, yerr=[np.clip(y - lo, 0, None), np.clip(hi - y, 0, None)], fmt="o", color="#2b2b29",
                ms=4, capsize=2, lw=0.8)
    ax.axhline(1, color="#c2585a", lw=0.7, ls="--")
    ax.set_xticks(x)
    ax.set_xticklabels([r["genome"] for r in rows], rotation=60, ha="right", fontsize=7)
    ax.set_ylabel("g / u")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(a.out + ".pdf")
    fig.savefig(a.out + ".png", dpi=300)
    print(f"-> {a.out}.tsv, {a.out}.pdf/.png")


if __name__ == "__main__":
    main()
