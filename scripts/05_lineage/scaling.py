#!/usr/bin/env python3
"""scaling.py - does piN scale with piS in proportion (slope 1) or less than proportionally
(slope 1 - beta, as expected if piS tracked Ne under a gamma DFE)?  Writes a figure and a statistics file.

Used for: Supplementary Table (scaling of piN with piS).

Why piN against piS and not piN/piS against piS: a constant ratio means piN and piS scale together. That is
what hybridisation, inbreeding, clonal propagation or depth do to a genome (all site classes alike); a
difference in long-term Ne should instead give slope 1 - beta. Same information as the ratio
(slope on piN = 1 + slope on piN/piS), but the expectation is drawn and piS is no longer on both axes.

Figures (one file per plot, each with its own legend)
  scaling_species.pdf/.png      species: log piN vs log piS on one gene set (--set). Core and outside core in their own colours;
     genomes that are uniformly heterozygous (--uniform) drawn open. Solid line = slope 1, grey wedge =
     slope 1 - beta (--beta), both through the anchor (--anchor):
       nonuniform (default)  geometric mean of the core species WITHOUT the uniform genomes - the question
                             is where the uniform genomes would sit if their extra heterozygosity were Ne
       core                  geometric mean of all core species
     Outside-core species above the core line = the lineage difference as an offset.
  scaling_forest.pdf/.png       the slope estimates with 95% CI, among species and within species, against a
     vertical line at 1 and a band at 1 - beta. With beta ~0.15 (the M. sylvestris DFE) the two expectations
     differ by only ~15% over a three-fold range of piS, too little to see on log-log axes; the forest shows
     the actual test. --forest-skip drops rows by label.
  scaling_individuals.pdf/.png  (SI) individuals of the same species (independent replicates from 01_second_individuals.py, depth
     >= --min-rep-dp), each relative to its species' geometric mean, both lineages; thin lines join the
     individuals of one species (light green core, light red outside core). With --with-pop also the wild
     population trees of every --pop entry (e.g. M. sylvestris, M. baccata, M. ioensis); same two reference
     lines through (1, 1).
Statistics (figs/ms2/scaling_stats.txt, and scaling_slopes.tsv = one row per slope): OLS slopes of log10 piN on
  log10 piS with 95% CI and t tests against 1 and against 1 - beta, for core species, core species without the
  uniform genomes, outside-core species, all species with and without a lineage term (common slope),
  individuals within species (species-centred, CI also by bootstrapping species; also at all depths when
  --min-rep-dp > 0), individuals within core species and the trees of each population. No phylogenetic
  correction here: the PGLS slopes on piN/piS from pgls.py translate directly (slope on piN = 1 + slope on the ratio).
  The anchor changes the drawing only.
Inputs (defaults): species_table.tsv, selection/v2/pinpis_all_species.tsv (set "all"),
  selection/v2/pinpis_busco_subsets.tsv (other sets), replicates/compare/replicate_comparison.tsv,
  --pop name=summary.tsv (03_population_pinpis.py output; trees with kind = individual and role = pool), default
  sylvestris=popval_sylvestris/population/summary.tsv ioensis=popval_ioensis/population/summary.tsv.
  Replicates and populations are on all genes.
Usage (from the working directory)
  python scripts/05_lineage/scaling.py --with-pop --beta 0.14 0.16
  python scripts/05_lineage/scaling.py --with-pop --min-rep-dp 0      # all replicates, any depth
Writes files only (no display).
"""
import argparse
import csv
import math
import os
import random

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter, NullFormatter, FixedLocator  # noqa: E402

C = dict(core="#335d3b", core_light="#9db8a2", outside="#c2585a", outside_light="#e6b3b4",
         ink="#2b2b29", muted="#707070", ref="#bdbdbd", wedge="#dcdcdc", pop="#7a8f9e")
POPCOL = {"sylvestris": "#7a8f9e", "ioensis": "#b0884f"}   # other populations fall back to C["pop"]
MARK = dict(core="o", outside="s")
LAB = dict(core="core (clades I+II)", outside="outside core")
OUTSIDE = {"fusca", "komarovii", "honanensis", "ombrophila", "yunnanensis", "doumeri", "ioensis", "coronaria"}
SETNAME = {"all": "all genes", "og_shared": "shared single-copy genes",
           "og_shared_len": "shared, length-matched", "busco_shared": "conserved BUSCO genes"}
MM = 1 / 25.4

plt.rcParams.update({"font.family": "sans-serif",
                     "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
                     "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "legend.fontsize": 7, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
                     "ytick.major.width": 0.6, "xtick.major.size": 3, "ytick.major.size": 3,
                     "axes.edgecolor": C["ink"], "axes.labelcolor": C["ink"], "xtick.color": C["ink"],
                     "ytick.color": C["ink"], "text.color": C["ink"], "pdf.fonttype": 42, "ps.fonttype": 42,
                     "savefig.bbox": "tight", "savefig.pad_inches": 0.03})


# ------------------------------------------------------------------------------------------ helpers
def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def ep(sp):
    return sp.replace("Malus_", "")


def group(sp):
    return "outside" if ep(sp) in OUTSIDE else "core"


def ok(*v):
    return all(x == x and x > 0 for x in v)


def gmean(v):
    return math.exp(sum(math.log(x) for x in v) / len(v))


def popcol(name):
    return POPCOL.get(name, C["pop"])


def poplab(name, tex=True):
    return rf"Wild $\it{{M.\ {name}}}$ trees" if tex else f"wild M. {name} trees"


def tdist(df):
    try:
        from scipy import stats
        return (lambda q: float(stats.t.ppf(q, df))), (lambda t: float(2 * stats.t.sf(abs(t), df)))
    except ImportError:  # normal approximation
        nd = lambda t: 0.5 * math.erfc(abs(t) / math.sqrt(2))  # noqa: E731
        return (lambda q: 1.96 if q > 0.5 else -1.96), (lambda t: 2 * nd(t))


def clean(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def letter(ax, txt, x=-0.16, y=1.02):
    ax.text(x, y, txt, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="left")


def log_ticks(axis, lo, hi, ticks):
    axis.set_major_locator(FixedLocator([t for t in ticks if lo <= t <= hi]))
    axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    axis.set_minor_formatter(NullFormatter())


def save(fig, out, name):
    os.makedirs(out, exist_ok=True)
    p = os.path.join(out, name)
    fig.savefig(p + ".pdf")
    fig.savefig(p + ".png", dpi=300)
    plt.close(fig)
    print(f"-> {p}.pdf / .png")


# ------------------------------------------------------------------------------------------ data
def species_points(a):
    incl = {r["species"] for r in read_tsv(a.table) if r["include"].strip().lower() == "yes"}
    if a.set == "all":
        src = {r["species"]: r for r in read_tsv(a.pinpis)}
    else:
        src = {r["species"]: r for r in read_tsv(a.subsets) if r["gene_set"] == a.set}
    pts = []
    for sp, r in src.items():
        if sp in incl and sp.startswith("Malus_"):
            s, w = f(r["piS"]), f(r["piN_piS"])
            if ok(s, w):
                pts.append(dict(sp=sp, g=group(sp), piS=s, piN=w * s, uni=ep(sp) in a.uniform))
    return pts, incl


def individual_points(a, incl, min_dp):
    """{species: [(piS, piN), ...]} for species with >= 2 independent individuals (original + replicates)."""
    by = {}
    if not os.path.exists(a.replicates):
        return by
    for r in read_tsv(a.replicates):
        if r.get("dedup", "no") != "no" or r.get("relation", "") != "independent individual":
            continue
        sp = r["species"]
        if sp not in incl or (min_dp > 0 and not f(r.get("rep_mean_dp")) >= min_dp):
            continue
        o = (f(r["orig_piS"]), f(r["orig_piN_piS"]))
        p = (f(r["rep_piS"]), f(r["rep_piN_piS"]))
        lst = by.setdefault(sp, [])
        if ok(*o) and (o[0], o[0] * o[1]) not in lst:
            lst.append((o[0], o[0] * o[1]))
        if ok(*p):
            lst.append((p[0], p[0] * p[1]))
    return {sp: v for sp, v in by.items() if len(v) >= 2}


def population_points(path):
    if not os.path.exists(path):
        return []
    out = []
    for r in read_tsv(path):
        if r.get("kind") == "individual" and r.get("role") == "pool":
            s, w = f(r["piS"]), f(r["piN_piS"])
            if ok(s, w):
                out.append((s, s * w))
    return out


def centre(groups):
    """groups: list of point lists -> relative points (x / gmean_x, y / gmean_y) per group."""
    rel = []
    for pts in groups:
        mx, my = gmean([p[0] for p in pts]), gmean([p[1] for p in pts])
        rel.append([(p[0] / mx, p[1] / my) for p in pts])
    return rel


# ------------------------------------------------------------------------------------------ statistics
def ols(x, y):
    """log10-log10 OLS with intercept: slope, se, intercept, n."""
    lx, ly = np.log10(x), np.log10(y)
    n = len(lx)
    X = np.column_stack([np.ones(n), lx])
    beta, *_ = np.linalg.lstsq(X, ly, rcond=None)
    res = ly - X @ beta
    s2 = (res @ res) / (n - 2)
    cov = s2 * np.linalg.inv(X.T @ X)
    return float(beta[1]), float(math.sqrt(cov[1, 1])), float(beta[0]), n


def ancova(pts):
    """log10 piN ~ lineage + log10 piS (common slope): slope, se, lineage effect (log10), se, n."""
    lx = np.log10([p["piS"] for p in pts])
    ly = np.log10([p["piN"] for p in pts])
    d = np.array([1.0 if p["g"] == "outside" else 0.0 for p in pts])
    n = len(lx)
    X = np.column_stack([np.ones(n), d, lx])
    beta, *_ = np.linalg.lstsq(X, ly, rcond=None)
    res = ly - X @ beta
    s2 = (res @ res) / (n - 3)
    cov = s2 * np.linalg.inv(X.T @ X)
    return float(beta[2]), float(math.sqrt(cov[2, 2])), float(beta[1]), float(math.sqrt(cov[1, 1])), n


def within_slope(groups):
    """Species-centred slope through the origin (fixed species effects); df = n - k - 1."""
    rel = centre(groups)
    lx = np.log10([p[0] for g in rel for p in g])
    ly = np.log10([p[1] for g in rel for p in g])
    b = float((lx * ly).sum() / (lx * lx).sum())
    df = len(lx) - len(groups) - 1
    se = float(math.sqrt(((ly - b * lx) ** 2).sum() / df / (lx * lx).sum())) if df > 0 else float("nan")
    return b, se, len(lx), df


def boot_groups(groups, n=2000, seed=1):
    rng = random.Random(seed)
    bs = []
    for _ in range(n):
        g = [groups[rng.randrange(len(groups))] for _ in groups]
        lx = np.log10([p[0] for gg in centre(g) for p in gg])
        ly = np.log10([p[1] for gg in centre(g) for p in gg])
        if (lx * lx).sum() > 0:
            bs.append(float((lx * ly).sum() / (lx * lx).sum()))
    bs.sort()
    return bs[int(0.025 * len(bs))], bs[int(0.975 * len(bs)) - 1]


def report(lines, est, label, b, se, df, refs, section, short, n_lab, colour=None):
    q, p = tdist(df)
    t = q(0.975)
    lo, hi = b - t * se, b + t * se
    s = f"{label}: slope {b:.3f} (95% CI {lo:.3f} to {hi:.3f}; se {se:.3f}; df {df})"
    for name, ref in refs:
        s += f"; vs {name} = {ref:g}: t {(b - ref) / se:+.2f}, p {p((b - ref) / se):.2g}"
    lines.append(s)
    est.append(dict(section=section, label=short, n=n_lab, slope=b, lo=lo, hi=hi, se=se, df=df, colour=colour,
                    p_vs_1=p((b - 1) / se), p_vs_lo=p((b - refs[1][1]) / se), p_vs_hi=p((b - refs[2][1]) / se)))


# ------------------------------------------------------------------------------------------ figure
def ref_lines(ax, x0, y0, xlo, xhi, b1, b2):
    xr = np.geomspace(xlo, xhi, 80)
    ax.fill_between(xr, y0 * (xr / x0) ** (1 - b1), y0 * (xr / x0) ** (1 - b2), color=C["wedge"], lw=0, zorder=0)
    ax.plot(xr, y0 * (xr / x0), color=C["ink"], lw=0.9, zorder=1)


def draw_individuals(ax, ind, pops, b1, b2):
    rel_groups = []
    for sp, v in ind.items():
        rel_groups.append((group(sp), centre([v])[0]))
    for name, pts in pops.items():
        rel_groups.append(("pop:" + name, centre([pts])[0]))
    allp = [p for _, g in rel_groups for p in g]
    xlo, xhi = min(p[0] for p in allp) / 1.1, max(p[0] for p in allp) * 1.1
    ref_lines(ax, 1, 1, xlo, xhi, b1, b2)
    for g, rp in rel_groups:
        if g.startswith("pop:"):
            ax.scatter([p[0] for p in rp], [p[1] for p in rp], s=22, marker="D", color=popcol(g[4:]),
                       edgecolor="white", lw=0.5, zorder=3)
        else:
            ax.plot([p[0] for p in sorted(rp)], [p[1] for p in sorted(rp)], color=C[f"{g}_light"], lw=0.8, zorder=2)
            ax.scatter([p[0] for p in rp], [p[1] for p in rp], s=30, marker=MARK[g], color=C[g],
                       edgecolor="white", lw=0.5, zorder=3)
    ylo = min([p[1] for p in allp] + [xlo]) / 1.08
    yhi = max([p[1] for p in allp] + [xhi]) * 1.08
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(xlo, xhi)
    ax.set_ylim(ylo, yhi)
    tk = (0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.25, 1.5, 1.75, 2)
    log_ticks(ax.xaxis, xlo, xhi, tk)
    log_ticks(ax.yaxis, ylo, yhi, tk)
    ax.set_xlabel(r"$\pi_S$ relative to the species mean")
    ax.set_ylabel(r"$\pi_N$ relative to the species mean")
    n_ind = sum(len(v) for v in ind.values())
    lab = f"{n_ind} individuals of {len(ind)} species"
    if pops:
        lab += " + wild trees of " + " and ".join(f"{len(v)} {n}" for n, v in pops.items())
    ax.text(0.02, 0.98, lab + " (all genes)", transform=ax.transAxes, ha="left", va="top", fontsize=6.5,
            color=C["muted"])
    clean(ax)


def draw_forest(ax, est, b1, b2, skip):
    rows = [e for e in est if e["label"] not in skip]
    y, yt, yl, secs = 0.0, [], [], []
    for sec in dict.fromkeys(e["section"] for e in rows):
        secs.append((sec, y))
        y -= 0.9
        for e in [r for r in rows if r["section"] == sec]:
            col = e.get("colour") or C["ink"]
            ax.plot([e["lo"], e["hi"]], [y, y], color=col, lw=1.3, solid_capstyle="round", zorder=2)
            ax.scatter([e["slope"]], [y], s=26, color=col, edgecolor="white", lw=0.5, zorder=3)
            yt.append(y)
            yl.append(f"{e['label']} ({e['n']})")
            y -= 1
        y -= 0.4
    ax.axvspan(1 - b2, 1 - b1, color=C["wedge"], lw=0, zorder=0)
    ax.axvline(1, color=C["ink"], lw=0.9, zorder=1)
    xs = [v for e in rows for v in (e["lo"], e["hi"])] + [1 - b2, 1]
    lo, hi = min(xs) - 0.03, max(xs) + 0.03
    ax.set_xlim(max(lo, 0.4), min(hi, 1.6))
    ax.set_yticks(yt)
    ax.set_yticklabels(yl, fontsize=6.8)
    for sec, ys in secs:
        ax.annotate(sec, xy=(0, ys - 0.15), xycoords=("axes fraction", "data"), xytext=(-4, 0),
                    textcoords="offset points", ha="right", va="center", fontsize=7, fontweight="bold")
    ax.set_ylim(y + 0.6, 0.4)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel(r"Slope of $\log\pi_N$ on $\log\pi_S$ (95% CI)")
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="figs/ms2")
    ap.add_argument("--set", default="og_shared", help="gene set for panel a (all, og_shared, og_shared_len, busco_shared)")
    ap.add_argument("--table", default="species_table.tsv")
    ap.add_argument("--pinpis", default="selection/v2/pinpis_all_species.tsv")
    ap.add_argument("--subsets", default="selection/v2/pinpis_busco_subsets.tsv")
    ap.add_argument("--replicates", default="replicates/compare/replicate_comparison.tsv")
    ap.add_argument("--pop", nargs="*", default=["sylvestris=popval_sylvestris/population/summary.tsv",
                                                  "ioensis=popval_ioensis/population/summary.tsv"],
                    help="populations as epithet=28 summary.tsv (pool trees used); missing files are skipped")
    ap.add_argument("--min-rep-dp", type=float, default=20)
    ap.add_argument("--with-pop", action="store_true", help="also use the wild population trees (--pop)")
    ap.add_argument("--uniform", nargs="*", default=["spectabilis", "prunifolia", "melliana", "floribunda"],
                    help="species epithets drawn open (uniformly heterozygous genomes)")
    ap.add_argument("--beta", type=float, nargs=2, default=[0.2, 0.3])
    ap.add_argument("--anchor", choices=["nonuniform", "core"], default="nonuniform",
                    help="point the reference lines in panel a go through: geometric mean of the core species "
                         "without the uniform genomes (default) or of all core species")
    ap.add_argument("--forest-skip", nargs="*", default=[],
                    help="forest row labels to leave out (e.g. 'Outside core')")
    a = ap.parse_args()
    a.uniform = {u.replace("Malus_", "") for u in a.uniform}
    b1, b2 = a.beta
    refs = [("1", 1.0), (f"1-beta ({b1:g})", 1 - b1), (f"1-beta ({b2:g})", 1 - b2)]

    pts, incl = species_points(a)
    if len(pts) < 4:
        raise SystemExit(f"too few species for set {a.set}")
    ind = individual_points(a, incl, a.min_rep_dp)
    ind_all = individual_points(a, incl, 0) if a.min_rep_dp > 0 else {}
    pops = {}
    if a.with_pop:
        for entry in a.pop:
            name, _, path = entry.partition("=")
            pp = population_points(path)
            if len(pp) >= 3:
                pops[name.replace("Malus_", "")] = pp
            else:
                print(f"NOTE population {name}: {path} missing or < 3 pool trees - skipped")

    # ---------------- statistics
    L = [f"scaling.py  set = {a.set}  beta = {b1:g}-{b2:g}  uniform = {', '.join(sorted(a.uniform))}  "
         f"anchor = {a.anchor}  min-rep-dp = {a.min_rep_dp:g}",
         "log10 piN on log10 piS. Slope 1: piN and piS scale together; slope 1 - beta: piS tracks Ne.", ""]
    est = []
    SP, WI = "Among species", "Within species"
    core = [p for p in pts if p["g"] == "core"]
    b, se, _, n = ols([p["piS"] for p in core], [p["piN"] for p in core])
    report(L, est, f"core species (n {n})", b, se, n - 2, refs, SP, "Core species", f"{n}")
    rest = [p for p in core if not p["uni"]]
    if len(rest) >= 3:
        b, se, _, n = ols([p["piS"] for p in rest], [p["piN"] for p in rest])
        report(L, est, f"core species without uniform genomes (n {n})", b, se, n - 2, refs, SP,
               "Core, no uniform genomes", f"{n}")
    out = [p for p in pts if p["g"] == "outside"]
    if len(out) >= 3:
        b, se, _, n = ols([p["piS"] for p in out], [p["piN"] for p in out])
        report(L, est, f"outside-core species (n {n})", b, se, n - 2, refs, SP, "Outside core", f"{n}")
    b, se, n = *ols([p["piS"] for p in pts], [p["piN"] for p in pts])[:2], len(pts)
    report(L, est, f"all species, no lineage term (n {n})", b, se, n - 2, refs, SP, "All, no lineage term", f"{n}")
    if out and core:
        b, se, d, dse, n = ancova(pts)
        report(L, est, f"all species, common slope with lineage term (n {n})", b, se, n - 3, refs, SP,
               "All, with lineage term", f"{n}")
        q, p = tdist(n - 3)
        t = q(0.975)
        L.append(f"  lineage offset (outside / core piN at equal piS): x{10 ** d:.3f} "
                 f"(95% CI {10 ** (d - t * dse):.3f}-{10 ** (d + t * dse):.3f}), p {p(d / dse):.2g}")
    L.append("")
    if len(ind) >= 2:
        groups = list(ind.values())
        b, se, n, df = within_slope(groups)
        lo, hi = boot_groups(groups)
        report(L, est, f"individuals within species, all genes (n {n} individuals, {len(groups)} species)", b, se,
               df, refs, WI, f"Individuals, ≥ {a.min_rep_dp:g}×" if a.min_rep_dp > 0 else "Individuals",
               f"{n} ind., {len(groups)} spp.")
        L.append(f"  bootstrap over species: 95% CI {lo:.3f} to {hi:.3f}")
        if len(ind_all) >= 2 and sum(map(len, ind_all.values())) > n:
            ga = list(ind_all.values())
            b, se, n2, df2 = within_slope(ga)
            lo2, hi2 = boot_groups(ga)
            report(L, est, f"individuals within species, all depths (n {n2} individuals, {len(ga)} species)", b, se,
                   df2, refs, WI, "Individuals, all depths", f"{n2} ind., {len(ga)} spp.")
            L.append(f"  bootstrap over species: 95% CI {lo2:.3f} to {hi2:.3f}")
        cg = [v for sp, v in ind.items() if group(sp) == "core"]
        if len(cg) >= 2:
            b, se, n3, df3 = within_slope(cg)
            report(L, est, f"individuals within core species (n {n3}, {len(cg)} species)", b, se, df3, refs, WI,
                   "Core individuals", f"{n3} ind., {len(cg)} spp.")
        L.append("  per species: " + ", ".join(f"{ep(sp)} {len(v)}" for sp, v in sorted(ind.items())))
    for name, pp in pops.items():
        b, se, n, df = within_slope([pp])
        rng = max(p[0] for p in pp) / min(p[0] for p in pp)
        report(L, est, f"{poplab(name, tex=False)}, all genes (n {n}; piS range x{rng:.2f})", b, se, df, refs, WI,
               poplab(name), f"{n}", colour=popcol(name))
    if pops:
        L.append("  (one population each: the 1 - beta expectation for Ne differences does not apply; reported for "
                 "completeness. A narrow piS range gives a wide CI)")
    L += ["", "PGLS (pgls.py) on the ratio translates to piN: slope on piN = 1 + slope on piN/piS."]
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "scaling_stats.txt"), "w") as fh:
        fh.write("\n".join(L) + "\n")
    with open(os.path.join(a.out, "scaling_slopes.tsv"), "w") as fh:
        fh.write(f"section\tlabel\tn\tslope\tci_low\tci_high\tse\tdf\tp_vs_1\tp_vs_{1 - b1:g}\tp_vs_{1 - b2:g}\n")
        for e in est:
            fh.write(f"{e['section']}\t{e['label']}\t{e['n']}\t{e['slope']:.4f}\t{e['lo']:.4f}\t{e['hi']:.4f}\t"
                     f"{e['se']:.4f}\t{e['df']}\t{e['p_vs_1']:.3g}\t{e['p_vs_lo']:.3g}\t{e['p_vs_hi']:.3g}\n")
    print("\n".join(L))

    # ---------------- figures: one file per plot, each with its own legend
    # (a) species
    fig, ax = plt.subplots(figsize=(100 * MM, 88 * MM))
    xs = [p["piS"] for p in pts]
    ys = [p["piN"] for p in pts]
    xlo, xhi = min(xs) / 1.12, max(xs) * 1.12
    anchor_pts = rest if (a.anchor == "nonuniform" and len(rest) >= 2) else core
    if a.anchor == "nonuniform" and anchor_pts is core:
        print("NOTE fewer than 2 non-uniform core species: anchoring at the mean of all core species")
    x0, y0 = gmean([p["piS"] for p in anchor_pts]), gmean([p["piN"] for p in anchor_pts])
    ref_lines(ax, x0, y0, xlo, xhi, b1, b2)
    for p in pts:
        g = p["g"]
        if p["uni"]:
            ax.scatter([p["piS"]], [p["piN"]], s=34, marker=MARK[g], facecolor="white", edgecolor=C[g], lw=1.2, zorder=3)
        else:
            ax.scatter([p["piS"]], [p["piN"]], s=34, marker=MARK[g], color=C[g], edgecolor="white", lw=0.5, zorder=3)
    wedge_lo = min(y0 * (xlo / x0), y0 * (xlo / x0) ** (1 - b2))
    wedge_hi = max(y0 * (xhi / x0), y0 * (xhi / x0) ** (1 - b1))
    ylo = min(ys + [wedge_lo]) / 1.12
    yhi = max(ys + [wedge_hi]) * 1.12
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(xlo, xhi)
    ax.set_ylim(ylo, yhi)
    log_ticks(ax.xaxis, xlo, xhi, (0.003, 0.004, 0.005, 0.007, 0.01, 0.015, 0.02, 0.03))
    log_ticks(ax.yaxis, ylo, yhi, (0.001, 0.0015, 0.002, 0.003, 0.004, 0.005, 0.007, 0.01))
    ax.set_xlabel(r"Synonymous heterozygosity, $\pi_S$")
    ax.set_ylabel(r"Nonsynonymous heterozygosity, $\pi_N$")
    ax.text(0.02, 0.98, SETNAME.get(a.set, a.set), transform=ax.transAxes, ha="left", va="top",
            fontsize=6.5, color=C["muted"])
    clean(ax)
    h = [plt.Line2D([], [], ls="", marker=MARK[g], color=C[g], markeredgecolor="white", markersize=5.5,
                    label=LAB[g]) for g in ("core", "outside")]
    h.append(plt.Line2D([], [], ls="", marker="o", markerfacecolor="white", markeredgecolor=C["core"],
                        markeredgewidth=1.2, markersize=5.5, label="uniformly heterozygous genome"))
    h.append(plt.Line2D([], [], color=C["ink"], lw=0.9, label=r"slope 1 ($\pi_N \propto \pi_S$)"))
    h.append(plt.Line2D([], [], color=C["wedge"], lw=6, label=fr"slope 1 $-$ $\beta$ ($\beta$ = {b1:g}–{b2:g}; $\pi_S$ tracks $N_e$)"))
    fig.legend(handles=h, frameon=False, fontsize=6.5, loc="lower center", bbox_to_anchor=(0.5, -0.01), ncol=2)
    fig.tight_layout(rect=(0, 0.17, 1, 1))
    save(fig, a.out, "scaling_species")

    # (b) slope forest
    fig, ax = plt.subplots(figsize=(105 * MM, (78 + 5 * max(0, len(pops) - 1)) * MM))
    draw_forest(ax, est, b1, b2, set(a.forest_skip))
    h = [plt.Line2D([], [], color=C["ink"], lw=0.9, label=r"slope 1 ($\pi_N \propto \pi_S$)"),
         plt.Line2D([], [], color=C["wedge"], lw=6, label=fr"1 $-$ $\beta$ ($\beta$ = {b1:g}–{b2:g}; $\pi_S$ tracks $N_e$)")]
    fig.legend(handles=h, frameon=False, fontsize=6.5, loc="lower center", bbox_to_anchor=(0.5, -0.01), ncol=2)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    save(fig, a.out, "scaling_forest")

    # (c) individuals within species
    if len(ind) >= 2 or pops:
        fig, ax = plt.subplots(figsize=(95 * MM, 92 * MM))
        draw_individuals(ax, ind, pops, b1, b2)
        h = []
        for g in ("core", "outside"):
            h.append(plt.Line2D([], [], ls="", marker=MARK[g], color=C[g], markeredgecolor="white", markersize=5.5,
                                label=LAB[g]))
        for g in ("core", "outside"):
            h.append(plt.Line2D([], [], color=C[f"{g}_light"], lw=1.0, label=f"same species ({g.replace('outside', 'outside core')})"))
        for name in pops:
            h.append(plt.Line2D([], [], ls="", marker="D", color=popcol(name), markeredgecolor="white", markersize=5,
                                label=rf"wild $\it{{M.\ {name}}}$"))
        h.append(plt.Line2D([], [], color=C["ink"], lw=0.9, label="slope 1"))
        h.append(plt.Line2D([], [], color=C["wedge"], lw=6, label=fr"slope 1 $-$ $\beta$ ($\beta$ = {b1:g}–{b2:g})"))
        fig.legend(handles=h, frameon=False, fontsize=6.5, loc="lower center", bbox_to_anchor=(0.5, -0.01), ncol=3)
        fig.tight_layout(rect=(0, 0.18, 1, 1))
        save(fig, a.out, "scaling_individuals")


if __name__ == "__main__":
    main()
