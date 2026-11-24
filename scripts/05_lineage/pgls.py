#!/usr/bin/env python3
"""
pgls.py - phylogenetic regression of piN/piS on piS across species, plus the clade contrast.

Used for: Methods: phylogenetic GLS (Supplementary Table: lineage).

Inputs (defaults relative to --base, i.e. the working directory):
  tree/concat.treefile                 ML tree from 01_species_tree.py (or --tree tree/astral.tre; ASTRAL branch
                                       lengths are coalescent units and missing on tips -> ML tree preferred)
  selection/v2/pinpis_all_species.tsv  from 02_run_pinpis_all.py combine
  species_table.tsv                    only include = yes species are used (set ioensis to no)
  --subset busco_shared                instead: per-species values on a gene set from 03_gene_sets.py
                                       (selection/v2/pinpis_busco_subsets.tsv) -> outdir/<subset>/
Tree is rooted on --outgroup (those present), pruned to the analysed species; BM covariance =
shared root-to-MRCA branch length.

Models (y = log10 piN/piS, x = log10 piS), each fitted by GLS:
  OLS (no phylogeny) | BM (Brownian motion) | lambda (Pagel's lambda, ML over 0..1)
  + y ~ deep clade (V-VII vs I+II) under lambda
  + phylogenetic signal (Pagel's lambda) of y and of x alone
Outputs in --outdir (default selection/v2/pgls/): pgls_results.tsv, pgls_scatter.pdf/.png,
tree_traits.pdf/.png (tree with piS and piN/piS per tip).
"""
import argparse
import csv
import os
import sys

import numpy as np
from Bio import Phylo
from scipy import stats
from scipy.optimize import minimize_scalar

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DEEP = {"komarovii", "yunnanensis", "honanensis", "ombrophila", "ioensis", "doumeri", "coronaria", "florentina",
        "angustifolia", "sikkimensis", "transitoria", "toringoides", "xiaojinensis"}


# ------------------------------------------------------------------ tree
def load_tree(path, keep, outgroup):
    tree = Phylo.read(path, "newick")
    tips = {t.name for t in tree.get_terminals()}
    missing = [k for k in keep if k not in tips]
    if missing:
        sys.exit(f"species not in tree: {missing}")
    og = [o for o in outgroup if o in tips]
    if og:
        tree.root_with_outgroup(*og) if len(og) > 1 else tree.root_with_outgroup(og[0])
    for t in list(tree.get_terminals()):
        if t.name not in keep:
            tree.prune(t)
    for c in tree.find_clades():
        if c.branch_length is None:
            c.branch_length = 0.0 if c == tree.root else 1e-6
    return tree, og


def bm_vcv(tree, names):
    depth = tree.depths()
    clade = {t.name: t for t in tree.get_terminals()}
    n = len(names)
    V = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            m = tree.common_ancestor(clade[names[i]], clade[names[j]]) if i != j else clade[names[i]]
            V[i, j] = V[j, i] = depth[m]
    return V


# ------------------------------------------------------------------ GLS
def gls(y, X, V):
    n, p = X.shape
    Vi = np.linalg.inv(V)
    XtVi = X.T @ Vi
    cov_unscaled = np.linalg.inv(XtVi @ X)
    beta = cov_unscaled @ XtVi @ y
    r = y - X @ beta
    rss = float(r @ Vi @ r)
    s2_reml = rss / (n - p)
    se = np.sqrt(np.diag(cov_unscaled) * s2_reml)
    t = beta / se
    pval = 2 * stats.t.sf(np.abs(t), n - p)
    s2_ml = rss / n
    _, logdet = np.linalg.slogdet(V)
    ll = -0.5 * (n * np.log(2 * np.pi * s2_ml) + logdet + n)
    return dict(beta=beta, se=se, t=t, p=pval, ll=ll, k=p + 1)


def lam_V(V, lam):
    D = np.diag(np.diag(V))
    return lam * V + (1 - lam) * D


def fit_lambda(y, X, V):
    f = lambda lam: -gls(y, X, lam_V(V, lam))["ll"]
    res = minimize_scalar(f, bounds=(0.0, 1.0), method="bounded")
    lam = float(res.x)
    out = gls(y, X, lam_V(V, lam))
    out["lambda"] = lam
    out["k"] += 1
    # LRT vs lambda = 0 and lambda = 1
    out["p_lam0"] = stats.chi2.sf(2 * (out["ll"] - gls(y, X, lam_V(V, 0.0))["ll"]), 1)
    out["p_lam1"] = stats.chi2.sf(2 * (out["ll"] - gls(y, X, V)["ll"]), 1)
    return out


def aic(m):
    return 2 * m["k"] - 2 * m["ll"]


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--base", default=".")
    ap.add_argument("--tree", default="tree/concat.treefile")
    ap.add_argument("--data", default="selection/v2/pinpis_all_species.tsv")
    ap.add_argument("--subset", default=None, choices=("all", "busco_sc", "busco_shared", "nonbusco", "og_shared", "og_shared_len"),
                    help="use this gene set from 03_gene_sets.py (selection/v2/pinpis_busco_subsets.tsv) instead of --data; "
                         "outputs go to <outdir>/<subset>/")
    ap.add_argument("--table", default="species_table.tsv")
    ap.add_argument("--outgroup", default="Pyrus_betulifolia")
    ap.add_argument("--outdir", default="selection/v2/pgls")
    ap.add_argument("--groups", choices=("tree", "li"), default="tree",
                    help="deep vs core from our tree (default) or from Li et al. 2025 clade labels")
    ap.add_argument("--core", default="Malus_domestica,Malus_baccata",
                    help="species whose MRCA defines the core (I+II) clade for --groups tree")
    args = ap.parse_args()
    b = os.path.abspath(args.base)
    od = os.path.join(b, args.outdir, args.subset) if args.subset else os.path.join(b, args.outdir)
    if args.subset:
        args.data = "selection/v2/pinpis_busco_subsets.tsv"
    os.makedirs(od, exist_ok=True)

    with open(os.path.join(b, args.table)) as fh:
        incl = {r["species"] for r in csv.DictReader(fh, delimiter="\t") if r["include"].strip().lower() == "yes"}
    with open(os.path.join(b, args.data)) as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["species"] in incl
                and (not args.subset or r["gene_set"] == args.subset)]
    if args.subset:
        print(f"gene set: {args.subset} (from {args.data})")
    names = [r["species"] for r in rows]
    if len(names) < 5:
        sys.exit(f"only {len(names)} species with data and include = yes")
    ps = np.array([float(r["piS"]) for r in rows])
    w = np.array([float(r["piN_piS"]) for r in rows])
    lo = np.array([float(r["ci_low"]) for r in rows])
    hi = np.array([float(r["ci_high"]) for r in rows])
    deep_li = np.array([r["species"].replace("Malus_", "") in DEEP for r in rows])

    tree, og = load_tree(os.path.join(b, args.tree), set(names), args.outgroup.split(","))
    # core group from our tree: all tips under MRCA of the --core species (I+II, gCF 42.7 in 01_species_tree.py)
    core_sp = [c for c in args.core.split(",") if c in names]
    core_tips = {t.name for t in tree.common_ancestor(*core_sp).get_terminals()}
    deep_tree = np.array([n not in core_tips for n in names])
    deep = deep_tree if args.groups == "tree" else deep_li
    moved = [n.replace("Malus_", "") for n, a, c in zip(names, deep_li, deep_tree) if a != c]
    print(f"grouping: {args.groups}" + (f"; tree vs Li et al. differ for {', '.join(moved)}" if moved else ""))
    V = bm_vcv(tree, names)
    V = V / V.max()  # scale; does not change estimates or tests

    y, x = np.log10(w), np.log10(ps)
    X = np.column_stack([np.ones_like(x), x])
    I = np.eye(len(y))
    models = {"OLS": gls(y, X, I), "BM": gls(y, X, V), "lambda": fit_lambda(y, X, V)}
    Xc = np.column_stack([np.ones_like(x), deep.astype(float)])
    clade_lam = fit_lambda(y, Xc, V)
    clade_ols = gls(y, Xc, I)
    other = deep_li if args.groups == "tree" else deep_tree
    clade_other = fit_lambda(y, np.column_stack([np.ones_like(x), other.astype(float)]), V)
    sig_y = fit_lambda(y, np.ones((len(y), 1)), V)
    sig_x = fit_lambda(x, np.ones((len(x), 1)), V)
    # slope and group are confounded (outside-core species all have low piS):
    # joint model, and slope within the core only
    Xj = np.column_stack([np.ones_like(x), x, deep.astype(float)])
    joint = fit_lambda(y, Xj, V)
    joint_ols = gls(y, Xj, I)
    c = ~deep
    Xcore = np.column_stack([np.ones(c.sum()), x[c]])
    core_ols = gls(y[c], Xcore, np.eye(c.sum()))
    core_lam = fit_lambda(y[c], Xcore, V[np.ix_(c, c)])

    out = os.path.join(od, "pgls_results.tsv")
    with open(out, "w") as fh:
        fh.write("model\tterm\testimate\tse\tp\tlambda\tlogLik\tAIC\tn\n")
        for k, m in models.items():
            fh.write(f"log10_w~log10_piS\t{k}:slope\t{m['beta'][1]:.4f}\t{m['se'][1]:.4f}\t{m['p'][1]:.4g}\t"
                     f"{m.get('lambda', 1.0 if k == 'BM' else 0.0):.3f}\t{m['ll']:.3f}\t{aic(m):.3f}\t{len(y)}\n")
        for k, m in (("OLS", clade_ols), ("lambda", clade_lam)):
            fh.write(f"log10_w~deep_clade\t{k}:deep\t{m['beta'][1]:.4f}\t{m['se'][1]:.4f}\t{m['p'][1]:.4g}\t"
                     f"{m.get('lambda', 0.0):.3f}\t{m['ll']:.3f}\t{aic(m):.3f}\t{len(y)}\n")
        alt = "li" if args.groups == "tree" else "tree"
        m = clade_other
        fh.write(f"log10_w~deep_clade_{alt}\tlambda:deep\t{m['beta'][1]:.4f}\t{m['se'][1]:.4f}\t{m['p'][1]:.4g}\t"
                 f"{m['lambda']:.3f}\t{m['ll']:.3f}\t{aic(m):.3f}\t{len(y)}\n")
        fh.write(f"signal\tlog10_w\t\t\t{sig_y['p_lam0']:.4g}\t{sig_y['lambda']:.3f}\t{sig_y['ll']:.3f}\t\t{len(y)}\n")
        for k, m in (("OLS", joint_ols), ("lambda", joint)):
            for j, term in ((1, "log10_piS"), (2, "deep")):
                fh.write(f"log10_w~log10_piS+deep\t{k}:{term}\t{m['beta'][j]:.4f}\t{m['se'][j]:.4f}\t{m['p'][j]:.4g}\t"
                         f"{m.get('lambda', 0.0):.3f}\t{m['ll']:.3f}\t{aic(m):.3f}\t{len(y)}\n")
        for k, m in (("OLS", core_ols), ("lambda", core_lam)):
            fh.write(f"log10_w~log10_piS_core_only\t{k}:slope\t{m['beta'][1]:.4f}\t{m['se'][1]:.4f}\t{m['p'][1]:.4g}\t"
                     f"{m.get('lambda', 0.0):.3f}\t{m['ll']:.3f}\t{aic(m):.3f}\t{c.sum()}\n")
        fh.write(f"signal\tlog10_piS\t\t\t{sig_x['p_lam0']:.4g}\t{sig_x['lambda']:.3f}\t{sig_x['ll']:.3f}\t\t{len(y)}\n")

    print(f"{len(y)} species; tree rooted on {', '.join(og) if og else 'given root'}")
    print(f"\nlog10(piN/piS) ~ log10(piS)")
    for k, m in models.items():
        lam = m.get("lambda", 1.0 if k == "BM" else 0.0)
        print(f"  {k:7s} slope {m['beta'][1]:+.3f} ± {m['se'][1]:.3f}  p = {m['p'][1]:.3g}  lambda {lam:.2f}  AIC {aic(m):.1f}")
    lm = models["lambda"]
    print(f"  lambda: LRT vs 0 p = {lm['p_lam0']:.3g}, vs 1 p = {lm['p_lam1']:.3g}")
    print(f"\nlog10(piN/piS) ~ outside core (n = {deep.sum()}) vs core I+II (n = {(~deep).sum()})")
    print(f"  OLS     effect {clade_ols['beta'][1]:+.3f} ± {clade_ols['se'][1]:.3f}  p = {clade_ols['p'][1]:.3g}"
          f"  (x{10 ** clade_ols['beta'][1]:.2f} on piN/piS)")
    print(f"  lambda  effect {clade_lam['beta'][1]:+.3f} ± {clade_lam['se'][1]:.3f}  p = {clade_lam['p'][1]:.3g}"
          f"  lambda {clade_lam['lambda']:.2f}")
    alt = "Li et al. labels" if args.groups == "tree" else "tree groups"
    print(f"  ({alt}: lambda effect {clade_other['beta'][1]:+.3f}, p = {clade_other['p'][1]:.3g}, "
          f"n deep = {other.sum()})")
    print(f"\nlog10(piN/piS) ~ log10(piS) + outside core (joint)")
    for k, m in (("OLS", joint_ols), ("lambda", joint)):
        print(f"  {k:7s} slope {m['beta'][1]:+.3f} p = {m['p'][1]:.3g} | outside core {m['beta'][2]:+.3f} p = {m['p'][2]:.3g}"
              f"  lambda {m.get('lambda', 0.0):.2f}  AIC {aic(m):.1f}")
    print(f"log10(piN/piS) ~ log10(piS), core only (n = {c.sum()})")
    for k, m in (("OLS", core_ols), ("lambda", core_lam)):
        print(f"  {k:7s} slope {m['beta'][1]:+.3f} ± {m['se'][1]:.3f}  p = {m['p'][1]:.3g}  lambda {m.get('lambda', 0.0):.2f}")
    print(f"\nphylogenetic signal (Pagel's lambda): piN/piS {sig_y['lambda']:.2f} (vs 0 p = {sig_y['p_lam0']:.3g}); "
          f"piS {sig_x['lambda']:.2f} (vs 0 p = {sig_x['p_lam0']:.3g})")

    # ---------------- plots
    col = np.where(deep, "#D9822B", "#2E6FB0")
    fig, ax = plt.subplots(figsize=(6.5, 5))
    ax.vlines(ps, lo, hi, color=col, lw=1.5)
    for d, mk, lab in ((False, "o", "core (I+II)"), (True, "D", "outside core")):
        s = deep == d
        ax.scatter(ps[s], w[s], c=col[s], marker=mk, s=55, edgecolor="white", zorder=3, label=lab)
    xs = np.linspace(x.min(), x.max(), 50)
    for k, ls in (("OLS", ":"), ("lambda", "-")):
        m = models[k]
        ax.plot(10 ** xs, 10 ** (m["beta"][0] + m["beta"][1] * xs), ls, color="#3A3F47",
                label=f"{'OLS' if k == 'OLS' else 'PGLS (λ=%.2f)' % m['lambda']}: slope {m['beta'][1]:+.2f}, p={m['p'][1]:.2g}")
    for i, n in enumerate(names):
        ax.annotate(n.replace("Malus_", ""), (ps[i], w[i]), fontsize=7, xytext=(4, 3), textcoords="offset points")
    ax.set_xscale("log")
    ax.set_xlabel("πS (4-fold heterozygosity, log scale)")
    ax.set_ylabel("πN/πS")
    ax.legend(fontsize=7, frameon=False)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(od, f"pgls_scatter.{ext}"), dpi=300)
    plt.close(fig)

    tree.ladderize()
    order = [t.name for t in tree.get_terminals()]
    idx = {n: i for i, n in enumerate(names)}
    fig, axes = plt.subplots(1, 3, figsize=(10, 0.35 * len(order) + 1.5), gridspec_kw={"width_ratios": [3, 1.2, 1.2]})
    Phylo.draw(tree, axes=axes[0], do_show=False, label_func=lambda c: c.name.replace("Malus_", "") if c.is_terminal() else None,
               branch_labels=None)
    axes[0].set_xlabel("substitutions/site")
    axes[0].set_ylabel("")
    axes[0].set_yticks([])
    ypos = np.arange(1, len(order) + 1)
    for a, vals, lab in ((axes[1], ps, "πS"), (axes[2], w, "πN/πS")):
        v = np.array([vals[idx[n]] for n in order])
        c = [col[idx[n]] for n in order]
        a.barh(ypos, v, color=c, height=0.6)
        a.set_ylim(axes[0].get_ylim())
        a.set_yticks([])
        a.set_xlabel(lab)
        for s in ("top", "right", "left"):
            a.spines[s].set_visible(False)
    axes[2].set_xlim(0.3, max(w) * 1.05)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(od, f"tree_traits.{ext}"), dpi=300)
    plt.close(fig)
    print(f"\n-> {out}\n-> {od}/pgls_scatter.pdf/.png, tree_traits.pdf/.png")


if __name__ == "__main__":
    main()
