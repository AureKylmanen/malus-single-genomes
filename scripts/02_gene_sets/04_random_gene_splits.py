#!/usr/bin/env python3
"""04_random_gene_splits.py - piN/piS against piS with the two axes measured on DIFFERENT genes,
and same-gene tables that include Pyrus for Fig. 4.

Used for: Fig. 4 tables (og16, og17 with Pyrus); random gene splits (Supplementary Table: slopes).

Why the split: piS is in the denominator of piN/piS and on the x axis. Sampling error in piS therefore pushes the
two in opposite directions and adds a negative component to the slope of log(piN/piS) on log(piS) (the classic
ratio/shared-denominator problem). If the genes are split at random into halves A and B, and piS is taken from A
while piN/piS is taken from B (and the other way round), the errors are independent and the slope is free of this
artefact. Repeating over many random splits shows how much the result depends on the particular split.

Steps (Run from the working directory)
  table   same-gene 09-format tables (species, piS, piN_piS, ci_low, ci_high; 1,000 orthogroup bootstraps):
            <out>/pinpis_og16.tsv  orthogroups single-copy in all include = yes Malus species (= the 4,130 if the
                                    per-gene tables and Orthogroups.tsv match; the count is printed - check it)
            <out>/pinpis_og17.tsv  og16 orthogroups that are also single-copy in Pyrus, all 16 + Pyrus on the
                                    SAME genes -> 59 --traits <out>/pinpis_og17.tsv draws Pyrus comparably
  split   --reps random splits of --set (og16: orthogroups split, same halves in every species; all: each species'
          own genes split). Per split and pairing (x from A / y from B, and x from B / y from A): OLS slopes across
          all species, within core, within outside, and with a lineage term; slope tests against -beta; lineage
          effect at equal piS (joint model). Optional PGLS (--tree) for all-species and joint models.
          -> <out>/split_<set>_reps.tsv (one row per split x pairing), split_<set>_summary.tsv,
             split_<set>_example.pdf/.png (one split, both pairings), split_<set>_slopes.pdf/.png (slope histogram)
Usage
  python3 scripts/02_gene_sets/04_random_gene_splits.py table --orthogroups category/Orthogroups.tsv --out selection/v2/split
  python3 scripts/02_gene_sets/04_random_gene_splits.py split --set og16 --reps 500 --tree tree/concat.treefile \\
          --orthogroups category/Orthogroups.tsv --out selection/v2/split
  python3 scripts/02_gene_sets/04_random_gene_splits.py split --set all --reps 500 --out selection/v2/split
Per-gene input: <seldir>/<species>.pinpis_genes.tsv (pin_pis.py: gene, 0fold_het, 0fold_sites, 4fold_het, 4fold_sites).
Gene IDs are matched to Orthogroups.tsv after the same sanitising as 03_gene_sets.py and 02_dfe_compare.py.
"""
import argparse
import csv
import os
import re
import sys

import numpy as np
from scipy import stats

CORE = {"baccata", "domestica", "floribunda", "melliana", "micromalus", "prunifolia", "spectabilis", "sylvestris",
        "halliana", "sargentii"}


def sanitize(x):
    return re.sub(r"[^A-Za-z0-9_.-]", "_", x.replace("gene-", ""))


def species_list(table):
    with open(table) as fh:
        return [r["species"] for r in csv.DictReader(fh, delimiter="\t")
                if r["include"].strip().lower() == "yes" and r["species"].startswith("Malus_")]


def read_genes(seldir, sp):
    f = os.path.join(seldir, f"{sp}.pinpis_genes.tsv")
    if not os.path.exists(f):
        sys.exit(f"missing {f}")
    d = {}
    with open(f) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            try:
                v = (float(r["0fold_het"]), float(r["0fold_sites"]), float(r["4fold_het"]), float(r["4fold_sites"]))
            except (ValueError, KeyError):
                continue
            if v[1] > 0 and v[3] > 0:
                d[sanitize(r["gene"])] = v
    return d


def og_matrix(path, sps, genes):
    """(G, S, 4) counts for orthogroups single-copy in every species of sps with all genes present."""
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")

        def col(sp):
            h = [i for i, x in enumerate(hdr) if x == sp or x.split(".")[0] == sp]
            if len(h) != 1:
                sys.exit(f"no unique column for {sp} in {path}")
            return h[0]
        cols = [col(sp) for sp in sps]
        ogs, M, n_sc = [], [], 0
        for line in fh:
            c = line.rstrip("\n").split("\t")
            cells = []
            for i in cols:
                v = c[i].strip() if i < len(c) else ""
                cells.append([sanitize(x.strip()) for x in v.split(",") if x.strip()])
            if any(len(x) != 1 for x in cells):
                continue
            n_sc += 1
            if all(x[0] in genes[sp] for x, sp in zip(cells, sps)):
                ogs.append(c[0])
                M.append([genes[sp][x[0]] for x, sp in zip(cells, sps)])
    print(f"  orthogroups single-copy in all {len(sps)}: {n_sc:,}; with every gene in the per-gene tables: {len(ogs):,}")
    return ogs, np.array(M, float)


def ratio(M):
    """M (..., 4) summed over genes -> piS, piN/piS. M shape (G, S, 4) -> arrays over S."""
    s = M.sum(0)
    piN, piS = s[..., 0] / s[..., 1], s[..., 2] / s[..., 3]
    return piS, piN / piS


def write_table(path, sps, M, boot, seed):
    rng = np.random.default_rng(seed)
    piS, w = ratio(M)
    G = M.shape[0]
    bw = np.array([ratio(M[rng.integers(0, G, G)])[1] for _ in range(boot)])
    lo, hi = np.percentile(bw, [2.5, 97.5], axis=0)
    with open(path, "w") as fh:
        fh.write("species\tpiS\tpiN_piS\tci_low\tci_high\tn_genes\n")
        for i, sp in enumerate(sps):
            fh.write(f"{sp}\t{piS[i]:.6g}\t{w[i]:.6g}\t{lo[i]:.6g}\t{hi[i]:.6g}\t{G}\n")
    print(f"  -> {path} ({G:,} orthogroups)")
    for i, sp in enumerate(sps):
        print(f"     {sp:26s} piS {piS[i]:.5f}  piN/piS {w[i]:.4f} ({lo[i]:.4f}-{hi[i]:.4f})")


def cmd_table(a):
    sps = species_list(a.table)
    genes = {sp: read_genes(a.seldir, sp) for sp in sps + [a.outgroup]}
    os.makedirs(a.out, exist_ok=True)
    print("og16:")
    _, M16 = og_matrix(a.orthogroups, sps, genes)
    write_table(os.path.join(a.out, "pinpis_og16.tsv"), sps, M16, a.boot, a.seed)
    print("og17 (og16 + single-copy in the outgroup):")
    _, M17 = og_matrix(a.orthogroups, sps + [a.outgroup], genes)
    write_table(os.path.join(a.out, "pinpis_og17.tsv"), sps + [a.outgroup], M17, a.boot, a.seed)


# ---------------------------------------------------------------- regression helpers
def ols(y, X):
    n, p = X.shape
    C = np.linalg.inv(X.T @ X)
    b = C @ X.T @ y
    r = y - X @ b
    s2 = float(r @ r) / (n - p)
    return b, np.sqrt(np.diag(C) * s2), n - p


def gls_bm(y, X, V):
    n, p = X.shape
    Vi = np.linalg.inv(V)
    C = np.linalg.inv(X.T @ Vi @ X)
    b = C @ X.T @ Vi @ y
    r = y - X @ b
    return b, np.sqrt(np.diag(C) * float(r @ Vi @ r) / (n - p)), n - p


def tree_vcv(path, names):
    from Bio import Phylo
    tree = Phylo.read(path, "newick")
    og = [t.name for t in tree.get_terminals() if t.name.startswith("Pyrus")]
    if og:
        tree.root_with_outgroup(og[0])
    for t in list(tree.get_terminals()):
        if t.name not in names:
            tree.prune(t)
    for c in tree.find_clades():
        if c.branch_length is None:
            c.branch_length = 0.0 if c == tree.root else 1e-6
    d = tree.depths()
    cl = {t.name: t for t in tree.get_terminals()}
    V = np.zeros((len(names), len(names)))
    for i in range(len(names)):
        for j in range(i, len(names)):
            m = cl[names[i]] if i == j else tree.common_ancestor(cl[names[i]], cl[names[j]])
            V[i, j] = V[j, i] = d[m]
    return V / V.max()


def p_vs(b, se, df, target):
    return 2 * stats.t.sf(abs((b - target) / se), df)


def analyse(x, y, core, V, betas):
    """x = log10 piS (half A), y = log10 piN/piS (half B). Returns dict of statistics."""
    n = len(x)
    out = {}
    X1 = np.column_stack([np.ones(n), x])
    Xl = np.column_stack([np.ones(n), x, (~core).astype(float)])
    fits = {"all": ols(y, X1), "joint": ols(y, Xl), "core": ols(y[core], X1[core]),
            "outside": ols(y[~core], X1[~core])}
    if V is not None:
        fits["all_bm"] = gls_bm(y, X1, V)
        fits["joint_bm"] = gls_bm(y, Xl, V)
    for k, (b, se, df) in fits.items():
        out[f"slope_{k}"] = b[1]
        out[f"se_{k}"] = se[1]
        for bb in betas:
            out[f"p_{k}_vs_-{bb:g}"] = p_vs(b[1], se[1], df, -bb)
        if k.startswith("joint"):
            out[f"lineage_{k}"] = 10 ** b[2]
            out[f"p_lineage_{k}"] = 2 * stats.t.sf(abs(b[2] / se[2]), df)
    out["pearson_r"] = stats.pearsonr(x, y)[0]
    return out


def cmd_split(a):
    sps = species_list(a.table)
    eps = [s.replace("Malus_", "") for s in sps]
    core = np.array([e in CORE for e in eps])
    genes = {sp: read_genes(a.seldir, sp) for sp in sps}
    if a.set == "og16":
        if not a.orthogroups:
            sys.exit("--set og16 needs --orthogroups")
        _, M = og_matrix(a.orthogroups, sps, genes)
    V = tree_vcv(a.tree, sps) if a.tree else None
    betas = a.beta
    rng = np.random.default_rng(a.seed)
    rows = []
    example = None
    # full-data reference (same genes on both axes)
    if a.set == "og16":
        piS0, w0 = ratio(M)
    else:
        piS0 = np.array([sum(v[2] for v in genes[sp].values()) / sum(v[3] for v in genes[sp].values()) for sp in sps])
        w0 = np.array([(sum(v[0] for v in genes[sp].values()) / sum(v[1] for v in genes[sp].values())) / piS0[i]
                       for i, sp in enumerate(sps)])
    ref = analyse(np.log10(piS0), np.log10(w0), core, V, betas)
    for r in range(a.reps):
        if a.set == "og16":
            h = rng.permutation(M.shape[0]) < M.shape[0] // 2
            sA, wA = ratio(M[h])
            sB, wB = ratio(M[~h])
        else:
            sA, wA, sB, wB = (np.zeros(len(sps)) for _ in range(4))
            for i, sp in enumerate(sps):
                A = np.array(list(genes[sp].values()))
                h = rng.permutation(len(A)) < len(A) // 2
                (sA[i], wA[i]), (sB[i], wB[i]) = (float(v[0]) for v in ratio(A[h][:, None, :])), \
                    (float(v[0]) for v in ratio(A[~h][:, None, :]))
        for pair, xs, ys in (("piS_A~w_B", sA, wB), ("piS_B~w_A", sB, wA)):
            st = analyse(np.log10(xs), np.log10(ys), core, V, betas)
            st.update(rep=r, pairing=pair)
            rows.append(st)
            if example is None:
                example = (xs.copy(), ys.copy(), sB.copy(), wA.copy())
        if (r + 1) % 100 == 0:
            print(f"  {r + 1}/{a.reps} splits", flush=True)
    os.makedirs(a.out, exist_ok=True)
    keys = ["rep", "pairing"] + [k for k in rows[0] if k not in ("rep", "pairing")]
    with open(os.path.join(a.out, f"split_{a.set}_reps.tsv"), "w") as fh:
        fh.write("\t".join(keys) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[k]) if isinstance(r[k], str) else f"{r[k]:.6g}" for k in keys) + "\n")
    # summary: median and 2.5-97.5% over splits x pairings; share of splits with p < 0.05
    summ = []
    print(f"\n{len(sps)} species, set {a.set}, {a.reps} splits x 2 pairings; same-gene value in []")
    print(f"{'quantity':34s} {'median':>8s} {'2.5%':>8s} {'97.5%':>8s}  same genes   share p<0.05")
    for k in keys[2:]:
        v = np.array([r[k] for r in rows], float)
        med, lo, hi = np.median(v), *np.percentile(v, [2.5, 97.5])
        share = (v < 0.05).mean() if k.startswith("p_") else float("nan")
        summ.append((k, med, lo, hi, ref.get(k, float("nan")), share))
        if k.startswith(("slope_", "lineage_", "p_all", "p_core", "p_joint", "p_lineage", "pearson")):
            print(f"{k:34s} {med:8.4g} {lo:8.4g} {hi:8.4g}  [{ref.get(k, float('nan')):8.4g}]"
                  + (f"   {share:.2f}" if share == share else ""))
    with open(os.path.join(a.out, f"split_{a.set}_summary.tsv"), "w") as fh:
        fh.write("quantity\tmedian\tq2.5\tq97.5\tsame_genes\tshare_p_lt_0.05\n")
        for k, med, lo, hi, rv, sh in summ:
            fh.write(f"{k}\t{med:.6g}\t{lo:.6g}\t{hi:.6g}\t{rv:.6g}\t{sh:.3g}\n")
    plots(a, sps, core, example, rows, ref, betas)
    print(f"-> {a.out}/split_{a.set}_reps.tsv, split_{a.set}_summary.tsv, split_{a.set}_example.pdf/.png, "
          f"split_{a.set}_slopes.pdf/.png")
    print("Reading: if the split slopes match the same-gene slope, the shared-piS artefact is negligible and the "
          "same-gene figure stands; a split slope closer to 0 than the same-gene slope means part of the negative "
          "slope came from shared error in piS.")


def plots(a, sps, core, ex, rows, ref, betas):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    col = np.where(core, "#335d3b", "#c2585a")
    fig, ax = plt.subplots(figsize=(4.2, 3.4))
    for xs, ys, mk, lab in ((ex[0], ex[1], "o", r"$\pi_S$ half A, $\pi_N/\pi_S$ half B"),
                            (ex[2], ex[3], "^", r"$\pi_S$ half B, $\pi_N/\pi_S$ half A")):
        ax.scatter(xs, ys, c=col, marker=mk, s=22, edgecolor="white", linewidth=0.4, label=lab)
    ax.set_xscale("log")
    ax.set_xlabel(r"$\pi_S$ (one half of the genes)")
    ax.set_ylabel(r"$\pi_N/\pi_S$ (other half)")
    ax.legend(frameon=False, fontsize=6)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(a.out, f"split_{a.set}_example.{ext}"), dpi=300)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(4.2, 3.0))
    for k, c, lab in (("slope_all", "#2b2b29", "all species"), ("slope_core", "#335d3b", "core"),
                      ("slope_joint", "#7a6fb0", "with lineage term")):
        v = [r[k] for r in rows]
        ax.hist(v, bins=40, color=c, alpha=0.55, label=lab)
        ax.axvline(ref[k], color=c, lw=1.0, ls=":")
    for bb in betas:
        ax.axvline(-bb, color="#8c857b", lw=0.8, ls="--")
    ax.set_xlabel(r"slope, log $\pi_N/\pi_S$ on log $\pi_S$ (split genes)")
    ax.set_title(r"dotted: same genes; dashed: $-\beta$", fontsize=6)
    ax.set_ylabel("splits")
    ax.legend(frameon=False, fontsize=6)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(a.out, f"split_{a.set}_slopes.{ext}"), dpi=300)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["table", "split"])
    ap.add_argument("--table", default="species_table.tsv")
    ap.add_argument("--seldir", default="selection/v2")
    ap.add_argument("--orthogroups", default="category/Orthogroups.tsv")
    ap.add_argument("--outgroup", default="Pyrus_betulifolia")
    ap.add_argument("--set", choices=["og16", "all"], default="og16")
    ap.add_argument("--reps", type=int, default=500)
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--tree", default=None, help="newick for BM-GLS versions (optional)")
    ap.add_argument("--beta", type=float, nargs="+", default=[0.10, 0.12])
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", default="selection/v2/split")
    a = ap.parse_args()
    {"table": cmd_table, "split": cmd_split}[a.step](a)


if __name__ == "__main__":
    main()
