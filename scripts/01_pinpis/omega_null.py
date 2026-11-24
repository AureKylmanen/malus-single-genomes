#!/usr/bin/env python3
"""
omega_null.py - how many genes with per-gene piN/piS > 1 are expected by chance?

Used for: Supplementary Note S3 / Supplementary methods: per-gene estimates.

Null model: every gene has the same piN/piS (the genome-wide value), but genes can
differ in diversity. Conditional on a gene's total number of hets (0-fold + 4-fold),
the split between 0-fold and 4-fold is then binomial:
    p_gene = w * N0 / (w * N0 + N4)      (N0, N4 = 0-fold / 4-fold sites, w = genome-wide piN/piS)
Conditioning on the total makes the test robust to diversity varying along the genome.

Outputs
  - observed vs expected number of genes with omega > 1 (simulated, same genes, same totals)
  - per-gene one-sided binomial p-value  P(0-fold hets >= observed | total)  and BH q-value
Input: <species>.pinpis_genes.tsv from pin_pis.py

Usage
  python3 omega_null.py selection/v2/Malus_domestica.pinpis_genes.tsv --sims 1000
"""
import argparse
import os

import numpy as np
from scipy.stats import binom


def bh(p):
    p = np.asarray(p)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n)
    ranked = p[order] * n / np.arange(1, n + 1)
    q[order] = np.minimum.accumulate(ranked[::-1])[::-1].clip(max=1)
    return q


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("genes_tsv")
    ap.add_argument("--sims", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", help="per-gene output (default: <input>.null.tsv)")
    ap.add_argument("--summary", help="one-row summary TSV (default: <input>.null_summary.tsv)")
    args = ap.parse_args()

    rows = []
    with open(args.genes_tsv) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(header)}
        for line in fh:
            c = line.rstrip("\n").split("\t")
            rows.append((c[ix["gene"]], int(c[ix["0fold_het"]]), int(c[ix["0fold_sites"]]),
                         int(c[ix["4fold_het"]]), int(c[ix["4fold_sites"]])))

    gene = np.array([r[0] for r in rows])
    n0v, n0s, n4v, n4s = (np.array([r[i] for r in rows], dtype=float) for i in range(1, 5))

    w = (n0v.sum() / n0s.sum()) / (n4v.sum() / n4s.sum())
    tot = (n0v + n4v).astype(int)
    use = (n0s > 0) & (n4s > 0) & (tot > 0)
    p = w * n0s / (w * n0s + n4s)

    def omega_gt1(k0, k4):
        # omega > 1  <=>  k0/N0 > k4/N4 with k4 > 0 (k4 == 0 -> omega NA, as in pin_pis.py)
        return (k4 > 0) & (k0 * n4s[use] > k4 * n0s[use])

    obs_k0, obs_k4 = n0v[use], n4v[use]
    obs_defined = int((obs_k4 > 0).sum())
    obs_gt1 = int(omega_gt1(obs_k0, obs_k4).sum())

    rng = np.random.default_rng(args.seed)
    sim_gt1 = np.empty(args.sims)
    sim_defined = np.empty(args.sims)
    for s in range(args.sims):
        k0 = rng.binomial(tot[use], p[use])
        k4 = tot[use] - k0
        sim_gt1[s] = omega_gt1(k0, k4).sum()
        sim_defined[s] = (k4 > 0).sum()

    # per-gene one-sided test: excess of 0-fold hets given the gene's total
    pval = np.full(len(rows), np.nan)
    pval[use] = binom.sf(n0v[use] - 1, tot[use], p[use])
    qval = np.full(len(rows), np.nan)
    qval[use] = bh(pval[use])

    lo, hi = np.percentile(sim_gt1, [2.5, 97.5])
    print(f"genome-wide piN/piS (null omega): {w:.4f}")
    print(f"genes tested (>=1 het, both site classes): {int(use.sum())}")
    print(f"observed: {obs_gt1} of {obs_defined} genes with omega > 1 ({100*obs_gt1/obs_defined:.1f}%)")
    print(f"expected under constant omega: {sim_gt1.mean():.0f} (95% {lo:.0f}-{hi:.0f}) "
          f"of {sim_defined.mean():.0f} ({100*sim_gt1.mean()/sim_defined.mean():.1f}%)")
    print(f"observed / expected: {obs_gt1/sim_gt1.mean():.2f}")
    for t in (0.05, 0.1):
        print(f"genes with excess 0-fold hets at BH q < {t}: {int(np.nansum(qval < t))}")

    out = args.out or os.path.splitext(args.genes_tsv)[0] + ".null.tsv"
    with open(out, "w") as fh:
        fh.write("gene\t0fold_het\t4fold_het\ttotal_het\tp_0fold_null\tp_excess_0fold\tq_bh\n")
        for i in np.argsort(np.nan_to_num(pval, nan=2)):
            if not use[i]:
                continue
            fh.write(f"{gene[i]}\t{int(n0v[i])}\t{int(n4v[i])}\t{tot[i]}\t{p[i]:.4f}\t{pval[i]:.3e}\t{qval[i]:.3e}\n")
    print(f"per-gene results: {out}")

    species = os.path.basename(args.genes_tsv).split(".pinpis_genes")[0]
    summ = args.summary or os.path.splitext(args.genes_tsv)[0] + ".null_summary.tsv"
    with open(summ, "w") as fh:
        fh.write("species\tomega_null\tgenes_tested\tobs_gt1\tobs_defined\texp_gt1\texp_gt1_lo\t"
                 "exp_gt1_hi\texp_defined\tobs_over_exp\tn_q05\tn_q10\tn_sims\n")
        fh.write(f"{species}\t{w:.5f}\t{int(use.sum())}\t{obs_gt1}\t{obs_defined}\t{sim_gt1.mean():.1f}\t"
                 f"{lo:.0f}\t{hi:.0f}\t{sim_defined.mean():.1f}\t{obs_gt1/sim_gt1.mean():.3f}\t"
                 f"{int(np.nansum(qval < 0.05))}\t{int(np.nansum(qval < 0.1))}\t{args.sims}\n")
    print(f"summary: {summ}")


if __name__ == "__main__":
    main()
