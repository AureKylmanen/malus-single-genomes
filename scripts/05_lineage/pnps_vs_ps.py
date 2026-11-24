#!/usr/bin/env python3
"""pnps_vs_ps.py - Fig. 4 (piN/piS against piS) and the slope tests of Supplementary Table (slopes).

Used for: Fig. 4; Supplementary Table (slopes).

What it does
  1. Pyrus betulifolia is drawn as a separate grey point and never used in a fit. For the paper it is drawn on the
     orthogroups that are single-copy in all 16 Malus and in Pyrus (--traits <dir>/pinpis_og17.tsv from
     04_random_gene_splits.py table), so that all points come from the same genes.
  2. The observed relationship is fitted and drawn: OLS of log10(piN/piS) on log10(piS) across the 16 species
     (line + 95% band), with Pearson r and Spearman rho. PGLS (Pagel's lambda, tree/concat.treefile) is printed.
  3. The observed slope is tested against the slope expected if piS differences were Ne differences under a
     shared gamma DFE, i.e. -beta (log piN/piS = const - beta log piS). t = (b_obs + beta) / se(b_obs), for each
     end of the beta range, for OLS and PGLS, across all 16, within the core and within the outside group.
     Also with a lineage term (slope among species of the same lineage).
  4. Where the expectation line is anchored. The model only predicts a SLOPE; the intercept is free. The paper
     draws it through the geometric mean of sylvestris, domestica and baccata (the three low-heterozygosity core genomes),
     which decides by construction who lies 'above' it. Options (--anchor):
        low3     geometric mean of --low3 (the paper)
        all      geometric mean of all 16 species = least-squares intercept with the slope fixed at -beta
                 (with a fixed slope, the LS line passes through the centroid in log-log space)
        lineage  one line per lineage, each through its own centroid; the vertical gap between the two lines is
                 the lineage difference at equal piS under the Ne model (= OLS of log w ~ lineage + offset
                 -beta*log piS)
     The script prints observed/expected for the groups under ALL three anchors, so the choice can be justified.

Input
  --traits   09-format table (species, piS, piN_piS, ci_low, ci_high), default selection/v2/sets/pinpis_og_shared.tsv
  --pyrus    09-format table with a Pyrus_betulifolia row (default selection/v2/pinpis_all_species.tsv)
  --tree     newick (default tree/concat.treefile) for PGLS; skipped with a warning if missing
Outputs <out>.pdf/.png (300 dpi, 85 mm wide), <out>_stats.tsv; numbers for the text on screen.
Run (from the working directory):
  python3 scripts/05_lineage/pnps_vs_ps.py --anchor all --out figs/ms/pnps_vs_ps_v2
  python3 scripts/05_lineage/pnps_vs_ps.py --anchor lineage --out figs/ms/pnps_vs_ps_v2_lineage
"""
import argparse
import csv
import math
import os
import sys

import numpy as np
from scipy import stats

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter  # noqa: E402

CORE = {"baccata", "domestica", "floribunda", "melliana", "micromalus", "prunifolia", "spectabilis", "sylvestris",
        "halliana", "sargentii"}
COL = {"core": "#335d3b", "outside": "#c2585a", "exp": "#8c857b", "ink": "#2b2b29", "fit": "#2b2b29",
       "pyrus": "#9a9a9a"}
MM = 1 / 25.4


# ---------------------------------------------------------------- data
def read_rows(path, exclude):
    rows = []
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            sp = r["species"]
            if not sp.startswith("Malus_"):
                continue
            ep = sp.replace("Malus_", "")
            if ep in exclude:
                continue
            rows.append(dict(sp=sp, ep=ep, piS=float(r["piS"]), w=float(r["piN_piS"]), lo=float(r["ci_low"]),
                             hi=float(r["ci_high"]), core=ep in CORE))
    return rows


def read_pyrus(path, traits, pyrus_same=False):
    """Pyrus row from --traits if there (same genes, e.g. 04_random_gene_splits.py table og17), else from --pyrus (all genes)."""
    for src, same in ((traits, True), (path, False)):
        if not src or not os.path.exists(src):
            continue
        with open(src, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["species"].startswith("Pyrus"):
                    return dict(piS=float(r["piS"]), w=float(r["piN_piS"]), lo=float(r["ci_low"]),
                                hi=float(r["ci_high"]), same=same or pyrus_same)
    print(f"WARNING: no Pyrus row in {traits} or {path}; Pyrus not drawn")
    return None


# ---------------------------------------------------------------- regression
def gls(y, X, V):
    n, p = X.shape
    Vi = np.linalg.inv(V)
    C = np.linalg.inv(X.T @ Vi @ X)
    b = C @ X.T @ Vi @ y
    r = y - X @ b
    rss = float(r @ Vi @ r)
    se = np.sqrt(np.diag(C) * rss / (n - p))
    _, logdet = np.linalg.slogdet(V)
    ll = -0.5 * (n * np.log(2 * np.pi * rss / n) + logdet + n)
    return dict(b=b, se=se, df=n - p, ll=ll, C=C, s2=rss / (n - p))


def fit_lambda(y, X, V):
    from scipy.optimize import minimize_scalar
    lv = lambda lam: lam * V + (1 - lam) * np.diag(np.diag(V))  # noqa: E731
    res = minimize_scalar(lambda lam: -gls(y, X, lv(lam))["ll"], bounds=(0, 1), method="bounded")
    m = gls(y, X, lv(res.x))
    m["lambda"] = float(res.x)
    return m


def tree_vcv(path, names):
    try:
        from Bio import Phylo
    except ImportError:
        print("WARNING: Biopython missing -> no PGLS")
        return None
    if not path or not os.path.exists(path):
        print(f"WARNING: no tree {path} -> no PGLS")
        return None
    tree = Phylo.read(path, "newick")
    tips = {t.name for t in tree.get_terminals()}
    miss = [n for n in names if n not in tips]
    if miss:
        print(f"WARNING: not in tree: {miss} -> no PGLS")
        return None
    og = [t for t in tips if t.startswith("Pyrus")]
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
    n = len(names)
    V = np.zeros((n, n))
    for i in range(n):
        for j in range(i, n):
            m = cl[names[i]] if i == j else tree.common_ancestor(cl[names[i]], cl[names[j]])
            V[i, j] = V[j, i] = d[m]
    return V / V.max()


def slope_tests(label, m, j, betas):
    """t-test of slope coefficient j against -beta for each beta."""
    b, se, df = m["b"][j], m["se"][j], m["df"]
    out = dict(model=label, slope=b, se=se, df=df, p_vs_0=2 * stats.t.sf(abs(b / se), df))
    for bb in betas:
        t = (b + bb) / se
        out[f"p_vs_-{bb:g}"] = 2 * stats.t.sf(abs(t), df)
    out["ci_low"], out["ci_high"] = b - stats.t.ppf(0.975, df) * se, b + stats.t.ppf(0.975, df) * se
    if "lambda" in m:
        out["lambda"] = m["lambda"]
    return out


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--traits", default="selection/v2/sets/pinpis_og_shared.tsv")
    ap.add_argument("--pyrus", default="selection/v2/pinpis_all_species.tsv")
    ap.add_argument("--pyrus-same", action="store_true",
                    help="--pyrus is on (nearly) the same genes, e.g. 04_random_gene_splits.py's pinpis_og17.tsv with --traits pinpis_og16.tsv")
    ap.add_argument("--tree", default="tree/concat.treefile")
    ap.add_argument("--out", default="figs/ms/pnps_vs_ps_v2")
    ap.add_argument("--beta", type=float, nargs=3, default=[0.12, 0.10, 0.12], metavar=("EST", "LO", "HI"),
                    help="beta for the line and the band (default 0.12, band 0.10-0.12, the range of the population DFEs)")
    ap.add_argument("--anchor", choices=["low3", "all", "lineage"], default="all")
    ap.add_argument("--low3", nargs="+", default=["sylvestris", "domestica", "baccata"])
    ap.add_argument("--uniform", nargs="+", default=["floribunda", "melliana", "prunifolia", "spectabilis"])
    ap.add_argument("--exclude", nargs="*", default=["halliana", "sargentii"])
    ap.add_argument("--label", nargs="*", default=["sylvestris", "baccata", "ioensis"],
                    help="species ringed (population samples)")
    ap.add_argument("--no-fit-line", action="store_true", help="do not draw the observed OLS fit")
    ap.add_argument("--fit", choices=["all", "lineage", "separate"], default="all",
                    help="observed fit: one OLS line across all species, or the joint model (common slope within "
                         "lineages, lineage offset) drawn as one line per lineage, or 'separate': an own OLS line "
                         "(free slope) for each lineage")
    ap.add_argument("--fit-exclude", nargs="*", default=[],
                    help="species not used for the drawn observed fit (e.g. the uniform genomes + micromalus); "
                         "still plotted. The printed test table always uses all species")
    ap.add_argument("--width-mm", type=float, default=85)
    ap.add_argument("--legend-loc", default="below", help="'below' (outside the axes) or a matplotlib location")
    a = ap.parse_args()

    rows = read_rows(a.traits, a.exclude)
    if len(rows) < 5:
        sys.exit(f"only {len(rows)} species in {a.traits}")
    pyr = read_pyrus(a.pyrus, a.traits, a.pyrus_same)
    b, blo, bhi = a.beta
    betas = sorted({blo, b, bhi})
    x = np.log10([r["piS"] for r in rows])
    y = np.log10([r["w"] for r in rows])
    core = np.array([r["core"] for r in rows])
    names = [r["sp"] for r in rows]
    n = len(rows)

    # ---- observed fits
    res = []
    I = np.eye(n)
    X1 = np.column_stack([np.ones(n), x])
    ols = gls(y, X1, I)
    res.append(slope_tests("OLS, all 16", ols, 1, betas))
    Xl = np.column_stack([np.ones(n), x, (~core).astype(float)])
    res.append(slope_tests("OLS, all 16 + lineage term", gls(y, Xl, I), 1, betas))
    for grp, msk in (("core", core), ("outside", ~core)):
        if msk.sum() >= 3:
            res.append(slope_tests(f"OLS, {grp} only", gls(y[msk], X1[msk], np.eye(msk.sum())), 1, betas))
    V = tree_vcv(a.tree, names)
    if V is not None:
        res.append(slope_tests("PGLS lambda, all 16", fit_lambda(y, X1, V), 1, betas))
        res.append(slope_tests("PGLS lambda, all 16 + lineage term", fit_lambda(y, Xl, V), 1, betas))
        for grp, msk in (("core", core), ("outside", ~core)):
            res.append(slope_tests(f"PGLS lambda, {grp} only",
                                   fit_lambda(y[msk], X1[msk], V[np.ix_(msk, msk)]), 1, betas))
    r_p, p_p = stats.pearsonr(x, y)
    r_s, p_s = stats.spearmanr(x, y)

    # ---- anchors: observed / expected under each
    def centroid(mask):
        return x[mask].mean(), y[mask].mean()
    low3 = np.array([r["ep"] in a.low3 for r in rows])
    unif = np.array([r["ep"] in a.uniform for r in rows])
    anchors = {"low3": {True: centroid(low3), False: centroid(low3)},
               "all": {True: centroid(np.ones(n, bool)), False: centroid(np.ones(n, bool))},
               "lineage": {True: centroid(core), False: centroid(~core)}}
    groups = {"core low-heterozygosity (low3)": low3, "core uniform": unif, "core all": core,
              "outside": ~core}
    anchor_tab = []
    for an, cc in anchors.items():
        for gname, msk in groups.items():
            # for 'lineage', each species is compared with its own lineage's line
            exp = np.array([cc[bool(core[i])][1] - b * (x[i] - cc[bool(core[i])][0]) for i in range(n)])
            d = (y - exp)[msk]
            anchor_tab.append(dict(anchor=an, group=gname, obs_over_exp=10 ** d.mean(),
                                   n_above=int((d > 0).sum()), n=int(msk.sum())))
    # lineage gap at equal piS under slope -beta (lines through each lineage centroid)
    gaps = {bb: 10 ** ((centroid(~core)[1] + bb * centroid(~core)[0]) - (centroid(core)[1] + bb * centroid(core)[0]))
            for bb in betas}

    # ---- print
    print(f"{n} Malus species from {a.traits}; beta {b} (band {blo}-{bhi}); expected slope -beta")
    print(f"Pearson r {r_p:+.2f} (p {p_p:.3g}); Spearman rho {r_s:+.2f} (p {p_s:.3g})  [log10 piN/piS vs log10 piS]")
    print(f"\n{'model':38s} {'slope':>7s} {'95% CI':>17s} " + " ".join(f"{'p vs -' + format(bb, 'g'):>10s}" for bb in betas)
          + f" {'p vs 0':>8s}")
    for r in res:
        print(f"{r['model']:38s} {r['slope']:+7.3f} {r['ci_low']:+7.3f} - {r['ci_high']:+7.3f} "
              + " ".join(f"{r[f'p_vs_-{bb:g}']:10.3g}" for bb in betas) + f" {r['p_vs_0']:8.3g}"
              + (f"  lambda {r['lambda']:.2f}" if "lambda" in r else ""))
    print("\nobserved / expected (geometric mean) and n above the line, under each anchor:")
    for r in anchor_tab:
        print(f"  {r['anchor']:8s} {r['group']:32s} x{r['obs_over_exp']:.3f}  {r['n_above']}/{r['n']} above")
    print("lineage gap at equal piS (outside / core, lines through each lineage centroid with slope -beta): "
          + ", ".join(f"beta {bb:g}: x{g:.3f}" for bb, g in gaps.items()))
    if pyr:
        cc = anchors[a.anchor][False]
        e = 10 ** (cc[1] - b * (math.log10(pyr["piS"]) - cc[0]))
        print(f"Pyrus ({'same genes' if pyr['same'] else 'ALL GENES of its own annotation - not comparable in level'}; not fitted): piS {pyr['piS']:.5f} piN/piS {pyr['w']:.3f} "
              f"(expected under the '{a.anchor}' outside line {e:.3f})")

    with open(a.out + "_stats.tsv", "w") as fh:
        keys = ["model", "slope", "se", "df", "ci_low", "ci_high", "p_vs_0"] + [f"p_vs_-{bb:g}" for bb in betas] + ["lambda"]
        fh.write("\t".join(keys) + "\n")
        for r in res:
            fh.write("\t".join(f"{r[k]:.5g}" if isinstance(r.get(k), float) else str(r.get(k, "")) for k in keys) + "\n")
        fh.write("\nanchor\tgroup\tobs_over_exp\tn_above\tn\n")
        for r in anchor_tab:
            fh.write(f"{r['anchor']}\t{r['group']}\t{r['obs_over_exp']:.4f}\t{r['n_above']}\t{r['n']}\n")
        fh.write(f"\npearson_r\t{r_p:.4f}\t{p_p:.4g}\nspearman_rho\t{r_s:.4f}\t{p_s:.4g}\n")

    # ---- plot
    plt.rcParams.update({"font.size": 7, "font.family": "sans-serif",
                         "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
                         "pdf.fonttype": 42, "axes.linewidth": 0.6, "axes.edgecolor": COL["ink"],
                         "xtick.color": COL["ink"], "ytick.color": COL["ink"], "text.color": COL["ink"]})
    fig, ax = plt.subplots(figsize=(a.width_mm * MM, a.width_mm * (1.0 if a.legend_loc == "below" else 0.8) * MM))
    xs = [r["piS"] for r in rows] + ([pyr["piS"]] if pyr else [])
    xmin, xmax = min(xs) / 1.15, max(xs) * 1.15
    grid = np.log10(np.geomspace(min(xs), max(xs), 101))

    def exp_line(cc, bb, g):
        return 10 ** (cc[1] - bb * (g - cc[0]))
    lines = [(True, COL["core"]), (False, COL["outside"])] if a.anchor == "lineage" else [(True, COL["exp"])]
    for key, c in lines:
        cc = anchors[a.anchor][key]
        g = grid
        if a.anchor == "lineage":   # draw each lineage's line over its own piS range only
            m = core if key else ~core
            g = np.linspace(x[m].min() - 0.05, x[m].max() + 0.05, 50)
        ax.fill_between(10 ** g, exp_line(cc, bhi, g), exp_line(cc, blo, g), color=c, alpha=0.12, lw=0, zorder=1)
        ax.plot(10 ** g, exp_line(cc, b, g), color=c, lw=1.0, ls=(0, (4, 2)), zorder=2)
    use = np.array([r["ep"] not in a.fit_exclude for r in rows])
    if not a.no_fit_line and a.fit == "lineage":
        jl = gls(y[use], Xl[use], np.eye(use.sum()))
        print(f"drawn joint fit on {use.sum()} species (excluded: {', '.join(a.fit_exclude) or 'none'}): "
              f"slope {jl['b'][1]:+.3f} +- {jl['se'][1]:.3f}, outside x{10 ** jl['b'][2]:.3f}")
        for msk, c in ((core & use, COL["core"]), (~core & use, COL["outside"])):
            gx = np.linspace(x[msk].min(), x[msk].max(), 30)
            off = 0.0 if c == COL["core"] else jl["b"][2]
            ax.plot(10 ** gx, 10 ** (jl["b"][0] + off + jl["b"][1] * gx), color=c, lw=0.9, alpha=0.9, zorder=2)
    elif not a.no_fit_line and a.fit == "separate":
        for msk, c in ((core & use, COL["core"]), (~core & use, COL["outside"])):
            m = gls(y[msk], X1[msk], np.eye(msk.sum()))
            gx = np.linspace(x[msk].min(), x[msk].max(), 30)
            ax.plot(10 ** gx, 10 ** (m["b"][0] + m["b"][1] * gx), color=c, lw=0.9, alpha=0.9, zorder=2)
    elif not a.no_fit_line:
        gx = np.linspace(x.min(), x.max(), 60)
        Xg = np.column_stack([np.ones_like(gx), gx])
        fit = Xg @ ols["b"]
        se = np.sqrt(np.einsum("ij,jk,ik->i", Xg, ols["C"], Xg) * ols["s2"])
        tq = stats.t.ppf(0.975, ols["df"])
        ax.fill_between(10 ** gx, 10 ** (fit - tq * se), 10 ** (fit + tq * se), color=COL["fit"], alpha=0.08, lw=0,
                        zorder=1)
        ax.plot(10 ** gx, 10 ** fit, color=COL["fit"], lw=0.9, zorder=2)
    for r in rows:
        c = COL["core"] if r["core"] else COL["outside"]
        open_ = r["ep"] in a.uniform
        ax.plot([r["piS"]] * 2, [r["lo"], r["hi"]], color=c, lw=0.8, alpha=0.5, zorder=3, solid_capstyle="butt")
        ax.scatter([r["piS"]], [r["w"]], s=26, marker="o" if r["core"] else "s", zorder=4,
                   facecolor="white" if open_ else c, edgecolor=c, linewidth=1.0 if open_ else 0.5)
        if r["ep"] in a.label:
            ax.scatter([r["piS"]], [r["w"]], s=70, marker="o", facecolor="none", edgecolor=COL["ink"], linewidth=0.8,
                       zorder=5)
    if pyr:
        ax.plot([pyr["piS"]] * 2, [pyr["lo"], pyr["hi"]], color=COL["pyrus"], lw=0.8, zorder=3)
        ax.scatter([pyr["piS"]], [pyr["w"]], s=30, marker="D", facecolor="white", edgecolor=COL["pyrus"],
                   linewidth=1.0, zorder=4)
    ax.set_xscale("log")
    ax.set_xlim(xmin, xmax)
    ax.xaxis.set_major_locator(FixedLocator([v for v in (0.002, 0.003, 0.004, 0.005, 0.007, 0.01, 0.015, 0.02)
                                             if xmin <= v <= xmax]))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v * 1000:g}"))
    ax.set_xlabel(r"$\pi_S$ ($\times10^{-3}$, log scale)")
    ax.set_ylabel(r"$\pi_N/\pi_S$")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    L = plt.Line2D
    h = [L([], [], ls="", marker="o", color=COL["core"], markersize=4.5, label="core"),
         L([], [], ls="", marker="o", markerfacecolor="white", markeredgecolor=COL["core"], markersize=4.5,
           label="core, uniformly heterozygous"),
         L([], [], ls="", marker="s", color=COL["outside"], markersize=4.5, label="outside core")]
    if pyr:
        h.append(L([], [], ls="", marker="D", markerfacecolor="white", markeredgecolor=COL["pyrus"], markersize=4.5,
                   label=r"$\it{Pyrus}$ (not fitted)" if pyr["same"] else r"$\it{Pyrus}$ (all genes; not fitted)"))
    if not a.no_fit_line and a.fit == "lineage":
        h.append(L([], [], color=COL["ink"], lw=0.9, label="observed fit, non-hybrid species" if a.fit_exclude else "observed, within lineages"))
    elif not a.no_fit_line and a.fit == "separate":
        h.append(L([], [], color=COL["ink"], lw=0.9, label="observed, fitted per lineage"))
    elif not a.no_fit_line:
        h.append(L([], [], color=COL["fit"], lw=0.9, label=f"observed fit (slope {ols['b'][1]:+.2f})"))
    if a.anchor == "lineage":
        for key, c, nm in ((True, COL["core"], "core"), (False, COL["outside"], "outside")):
            h.append(L([], [], ls=(0, (4, 2)), color=c, lw=1.0,
                       label=f"expected if $\\pi_S$ tracked $N_e$, {nm} (slope $-${b:.2f})"))
    else:
        h.append(L([], [], ls=(0, (4, 2)), color=COL["exp"], lw=1.0,
                   label=r"expected if $\pi_S$ tracked $N_e$"))
    if a.label:
        h.append(L([], [], ls="", marker="o", markerfacecolor="none", markeredgecolor=COL["ink"], markersize=7,
                   label="population sample"))
    if a.legend_loc == "below":
        ax.legend(handles=h, frameon=False, fontsize=5.5, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2,
                  handlelength=1.6, columnspacing=1.0)
    else:
        ax.legend(handles=h, frameon=False, fontsize=5.5, loc=a.legend_loc, handlelength=1.6)
    fig.tight_layout(pad=0.3)
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    fig.savefig(a.out + ".pdf", bbox_inches="tight")
    fig.savefig(a.out + ".png", dpi=300, bbox_inches="tight")
    print(f"-> {a.out}.pdf/.png, {a.out}_stats.tsv")


if __name__ == "__main__":
    main()
