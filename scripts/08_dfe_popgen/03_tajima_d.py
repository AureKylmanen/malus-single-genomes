#!/usr/bin/env python3
"""03_tajima_d.py - Tajima's D of the population samples at 4-fold (synonymous) and 0-fold sites,
as a check of whether recent demography lies behind the population piN/piS differences.

Used for: Tajima's D (Supplementary Table: population genetics).

Why: the population comparisons (equal piS but x1.06 higher piN/piS in ioensis than in sylvestris) assume
equilibrium. After a recent change in population size, piN/piS lags behind piS, and the population with the more
recent decline or expansion can carry 'too much' or 'too little' nonsynonymous diversity for its piS. fastDFE
already absorbs demographic distortion of the SFS when it fits the DFE (nuisance factor per frequency class,
taken from the 4-fold SFS), but the piN/piS ratios and the (piS1/piS2)^-beta prediction are raw. Tajima's D at
4-fold sites is the simplest summary of that distortion: ~0 at equilibrium, < 0 after expansion (or with
purifying selection on linked sites), > 0 after a decline or with population structure/admixture in the sample.
D at 0-fold sites is expected to be lower than at 4-fold sites (purifying selection keeps deleterious variants
rare); the gap D4 - D0 is reported too.

Input: the 01_dfe_sfs.py 'sfs' outputs (<dir>/sfs_genes.npz: per-gene unfolded spectra projected to N
chromosomes, class 0 = 0-fold, 1 = 4-fold). Each population: LABEL=DIR[=SPECIES]; SPECIES (Orthogroups.tsv column)
is only needed with --orthogroups, to restrict all populations to orthogroups single-copy in every include = yes
species (og16, as the DFE comparison).
Statistics per population and site class (sums over genes): S (segregating sites, expected under projection),
theta_W = S / a_N, pi (pairwise), both per site, Tajima's D (Tajima 1989). 95% CIs from --boot gene bootstraps
(the analytical variance of D assumes no recombination and is meaningless genome-wide - do not use it for a test).
Outputs <out>.tsv, <out>.pdf/.png (D per population, 4-fold and 0-fold, with CIs). Writes files only.

Run (from the working directory), e.g.
  python3 scripts/08_dfe_popgen/03_tajima_d.py \\
     --pop "sylvestris DK=popval_sylvestris_dk/population/dfe=Malus_sylvestris" \\
           "baccata=popval_baccata/population/dfe=Malus_baccata" \\
           "ioensis=popval_ioensis/population/dfe=Malus_ioensis" \\
     --orthogroups category/Orthogroups.tsv --out popgen/tajima_d_og16
  (without --orthogroups: all genes of each population)
Projection: populations with different N are compared at their own N; D depends little on n, but for a strict
comparison project all to the smallest N with --n.
"""
import argparse
import csv
import os
import re
import sys

import numpy as np


def sanitize(x):
    return re.sub(r"[^A-Za-z0-9_.-]", "_", x.replace("gene-", ""))


def project(A, N, M):
    if M == N:
        return A
    from scipy.stats import hypergeom
    T = np.array([hypergeom.pmf(np.arange(M + 1), N, k, M) for k in range(N + 1)])
    return A @ T


def tajima(v, N):
    """v: unfolded spectrum (N+1) summed over genes (index = derived/ALT count). Returns per-site stats and D."""
    L = v.sum()
    i = np.arange(N + 1)
    S = v[1:N].sum()
    pi = float((i * (N - i) * v).sum() / (N * (N - 1) / 2))
    a1 = (1 / np.arange(1, N)).sum()
    a2 = (1 / np.arange(1, N) ** 2).sum()
    b1 = (N + 1) / (3 * (N - 1))
    b2 = 2 * (N * N + N + 3) / (9 * N * (N - 1))
    c1 = b1 - 1 / a1
    c2 = b2 - (N + 2) / (a1 * N) + a2 / a1 ** 2
    e1, e2 = c1 / a1, c2 / (a1 ** 2 + a2)
    thw = S / a1
    D = (pi - thw) / np.sqrt(e1 * S + e2 * S * (S - 1)) if S > 1 else float("nan")
    return dict(sites=L, S=S, pi=pi / L, thetaW=thw / L, D=D)


def og16_index(path, table, species, genes):
    with open(table) as fh:
        req = [r["species"] for r in csv.DictReader(fh, delimiter="\t")
               if r["include"].strip().lower() == "yes" and r["species"].startswith("Malus_")]
    gi = {sanitize(g): k for k, g in enumerate(genes)}
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        col = lambda sp: [i for i, h in enumerate(hdr) if h == sp or h.split(".")[0] == sp]  # noqa: E731
        if len(col(species)) != 1:
            sys.exit(f"no unique column for {species} in {path}")
        cs, cr = col(species)[0], [col(s)[0] for s in req if col(s)]
        idx = []
        for line in fh:
            c = line.rstrip("\n").split("\t")
            cells = [[x.strip() for x in (c[i] if i < len(c) else "").split(",") if x.strip()] for i in cr + [cs]]
            if any(len(x) != 1 for x in cells):
                continue
            g = sanitize(cells[-1][0])
            if g in gi:
                idx.append(gi[g])
    return np.array(sorted(set(idx)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pop", nargs="+", required=True, help="LABEL=DIR[=SPECIES]")
    ap.add_argument("--orthogroups", help="restrict to og16 (needs SPECIES in --pop)")
    ap.add_argument("--table", default="species_table.tsv")
    ap.add_argument("--n", type=int, help="project every population to this many chromosomes")
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", default="popgen/tajima_d")
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    res = []
    for p in a.pop:
        parts = p.split("=")
        lab, d = parts[0], parts[1]
        sp = parts[2] if len(parts) > 2 else None
        f = os.path.join(d, "sfs_genes.npz")
        if not os.path.exists(f):
            sys.exit(f"missing {f} (run 01_dfe_sfs.py sfs)")
        z = np.load(f)
        A, N = z["A"], int(z["N"])
        genes = [str(g) for g in z["genes"]] if "genes" in z else []
        if a.orthogroups:
            if not sp:
                sys.exit(f"--orthogroups needs SPECIES in --pop {p}")
            ix = og16_index(a.orthogroups, a.table, sp, genes)
            print(f"{lab}: {len(ix):,} og16 genes of {len(genes):,}")
            A = A[ix]
        if a.n:
            if a.n > N:
                sys.exit(f"{lab}: --n {a.n} > N {N}")
            A, N = project(A, N, a.n), a.n
        keep = A.sum((1, 2)) > 0
        A = A[keep]
        G = A.shape[0]
        for c, cname in ((1, "4-fold"), (0, "0-fold")):
            est = tajima(A[:, c].sum(0), N)
            bs = []
            for _ in range(a.boot):
                w = np.bincount(rng.integers(0, G, G), minlength=G).astype(float)
                bs.append(tajima((A[:, c] * w[:, None]).sum(0), N))
            row = dict(population=lab, site_class=cname, n_chrom=N, genes=G, **est)
            for k in ("D", "pi", "thetaW"):
                v = np.array([b[k] for b in bs])
                row[f"{k}_lo"], row[f"{k}_hi"] = np.nanpercentile(v, [2.5, 97.5])
            res.append(row)
        # paired bootstrap for D4 - D0
        gaps = []
        for _ in range(a.boot):
            w = np.bincount(rng.integers(0, G, G), minlength=G).astype(float)
            gaps.append(tajima((A[:, 1] * w[:, None]).sum(0), N)["D"] - tajima((A[:, 0] * w[:, None]).sum(0), N)["D"])
        g0 = res[-2]["D"] - res[-1]["D"]
        lo, hi = np.nanpercentile(gaps, [2.5, 97.5])
        res.append(dict(population=lab, site_class="D4-D0", n_chrom=N, genes=G, sites=np.nan, S=np.nan, pi=np.nan,
                        thetaW=np.nan, D=g0, D_lo=lo, D_hi=hi, pi_lo=np.nan, pi_hi=np.nan, thetaW_lo=np.nan,
                        thetaW_hi=np.nan))
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    keys = ["population", "site_class", "n_chrom", "genes", "sites", "S", "pi", "pi_lo", "pi_hi", "thetaW",
            "thetaW_lo", "thetaW_hi", "D", "D_lo", "D_hi"]
    with open(a.out + ".tsv", "w") as fh:
        fh.write("\t".join(keys) + "\n")
        for r in res:
            fh.write("\t".join(str(r[k]) if isinstance(r[k], str) else f"{r[k]:.6g}" for k in keys) + "\n")
    print(f"\n{'population':16s} {'class':7s} {'N':>3s} {'genes':>7s} {'pi':>9s} {'thetaW':>9s} {'D':>7s}  95% CI (genes)")
    for r in res:
        if r["site_class"] == "D4-D0":
            print(f"{r['population']:16s} {'D4-D0':7s} {'':>3s} {'':>7s} {'':>9s} {'':>9s} {r['D']:7.3f}  "
                  f"{r['D_lo']:.3f} - {r['D_hi']:.3f}")
        else:
            print(f"{r['population']:16s} {r['site_class']:7s} {r['n_chrom']:3d} {r['genes']:7,d} {r['pi']:9.5f} "
                  f"{r['thetaW']:9.5f} {r['D']:7.3f}  {r['D_lo']:.3f} - {r['D_hi']:.3f}")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    pops = list(dict.fromkeys(r["population"] for r in res))
    fig, ax = plt.subplots(figsize=(1.0 + 0.9 * len(pops), 3.0))
    for k, (cls, col, dx) in enumerate((("4-fold", "#2b2b29", -0.12), ("0-fold", "#c2585a", 0.12))):
        rr = [next(r for r in res if r["population"] == p and r["site_class"] == cls) for p in pops]
        xs = np.arange(len(pops)) + dx
        ax.errorbar(xs, [r["D"] for r in rr], yerr=[[r["D"] - r["D_lo"] for r in rr], [r["D_hi"] - r["D"] for r in rr]],
                    fmt="o", color=col, ms=4, capsize=2, lw=0.8, label=cls)
    ax.axhline(0, color="#8c857b", lw=0.6, ls="--")
    ax.set_xticks(range(len(pops)))
    ax.set_xticklabels(pops, fontsize=7)
    ax.set_ylabel("Tajima's D")
    ax.legend(frameon=False, fontsize=7)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(a.out + ".pdf")
    fig.savefig(a.out + ".png", dpi=300)
    print(f"-> {a.out}.tsv, {a.out}.pdf/.png")


if __name__ == "__main__":
    main()
