#!/usr/bin/env python3
"""02_psmc_theta.py - long-term theta from PSMC: time-weighted harmonic mean of theta per species (summary table),
with the PSMC curves of all species in mutation-scaled units.

Used for: Supplementary Fig. (PSMC); long-term theta (Supplementary Table: required Ne).

Reads psmc/<sp>/<sp>.psmc (and <sp>.boot.psmc if present) from 01_psmc.sh, last iteration only.

Units (no mutation rate or generation time needed; all species directly comparable):
  x = T * mu      = theta0 * t_k / (2 s)      time, as expected per-bp divergence (mu per generation)
  y = theta_k     = theta0 * lambda_k / s     scaled population size 4*Ne*mu per bp
with s = PSMC bin size (100 bp, fq2psmcfa default) and theta0 from the TR line.
Optional --mu (per bp per generation) and --gen (years per generation) add a second set of
plots in years and Ne (Ne = theta_k / (4 mu), years = x / mu * gen).

Groups (colour + line style): core / outside core / outgroup. Default = species-tree grouping
(01_species_tree.py): core = I+II from our tree (fusca outside); Pyrus = outgroup. Override with --groups
(TSV: species<TAB>group).

Summary table (psmc/psmc_summary.tsv): theta0/s (whole-genome scaled diversity, compare πS),
harmonic-mean theta over the reliable interval range (drops the first --trim-start and last
--trim-end atomic intervals, which PSMC estimates poorly), time-weighted; usable as a long-term
Ne proxy in pgls.py (instead of πS). Bootstrap 2.5/97.5% of the harmonic mean if boot files exist.

Outputs (psmc/plots/, PDF with editable text + 300 dpi PNG, 180/120 mm wide, 8 pt):
  psmc_groups   main figure: one panel per group (core / outside core [/ outgroup]), shared y;
                with --mu --gen: years on a top axis, Ne on a right axis (same curves)
  psmc_all      single-panel overlay
  psmc_by_species  small multiples (supplement), bootstraps as light lines
  psmc_summary.tsv
The recent region (Tmu < --shade-below) is cut by default; --show-recent shows it greyed out.

Usage (from the working directory):
  python scripts/07_ne_and_rates/02_psmc_theta.py
  python scripts/07_ne_and_rates/02_psmc_theta.py --mu 4e-9 --gen 10
"""
import argparse
import glob
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

CORE = {"baccata", "halliana", "sargentii", "micromalus", "domestica", "sylvestris",
        "prunifolia", "floribunda", "melliana", "spectabilis"}
OUTSIDE = {"fusca", "komarovii", "honanensis", "ombrophila", "yunnanensis", "doumeri",
           "ioensis", "coronaria"}
STYLE = {  # validated categorical slots 1-2 (dataviz palette) + neutral for the outgroup
    "core": dict(color="#335d3b", ls="-", label="core (clades I+II)"),
    "outside core": dict(color="#c2585a", ls="--", label="outside core"),
    "outgroup": dict(color="#8c857b", ls=":", label="outgroup (Pyrus)"),
    "other": dict(color="#9a9a94", ls="-.", label="other"),
}
INK = "#2b2b29"
MUTED = "#8a8a84"


def short(sp):
    return sp.split("_", 1)[1] if sp.startswith(("Malus_", "Pyrus_")) else sp


def default_group(sp):
    s = short(sp)
    if sp.startswith("Pyrus") or "Pyrus" in sp:
        return "outgroup"
    if s in CORE:
        return "core"
    if s in OUTSIDE:
        return "outside core"
    return "other"


def parse_psmc(path):
    """Return list of replicates; each = (theta0, [(t_k, lambda_k), ...]) from its last round.
    A new replicate starts when the RD counter does not increase (concatenated boot files)."""
    reps, cur, theta0, last_rd, rs = [], None, None, None, []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            tag = f[0]
            if tag == "RD":
                rd = int(f[1])
                if last_rd is not None and rd <= last_rd and cur is not None:
                    reps.append(cur)
                    cur = None
                last_rd = rd
                rs, theta0 = [], None
            elif tag == "TR":
                theta0 = float(f[1])
            elif tag == "RS":
                rs.append((float(f[2]), float(f[3])))
            elif tag == "//":
                if theta0 is not None and rs:
                    cur = (theta0, rs)
    if cur is not None:
        reps.append(cur)
    return reps


def scaled(theta0, rs, s):
    """Step function in scaled units: x_k = theta0 t_k / (2 s), y_k = theta0 lambda_k / s."""
    xs = [theta0 * t / (2 * s) for t, _ in rs]
    ys = [theta0 * lam / s for _, lam in rs]
    return xs, ys


def harmonic_mean(xs, ys, a, b):
    """Time-weighted harmonic mean of y over atomic intervals a..b-1 (x_k = interval start)."""
    num = den = 0.0
    for k in range(a, min(b, len(xs) - 1)):
        dt = xs[k + 1] - xs[k]
        if dt > 0 and ys[k] > 0:
            num += dt
            den += dt / ys[k]
    return num / den if den > 0 else float("nan")


def step_xy(xs, ys, xmin):
    """Coordinates for a left-continuous step plot on a log x-axis (first x replaced by xmin)."""
    X, Y = [], []
    for k in range(len(xs)):
        x0 = max(xs[k], xmin)
        x1 = xs[k + 1] if k + 1 < len(xs) else xs[k] * 1.5
        X += [x0, x1]
        Y += [ys[k], ys[k]]
    return X, Y


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--psmc-dir", default="psmc")
    ap.add_argument("--out", default="psmc/plots")
    ap.add_argument("--groups", help="TSV species<TAB>group (core / outside core / outgroup)")
    ap.add_argument("--bin", type=int, default=100, help="fq2psmcfa bin size s (default 100)")
    ap.add_argument("--trim-start", type=int, default=4, help="atomic intervals dropped at the recent end")
    ap.add_argument("--trim-end", type=int, default=6, help="atomic intervals dropped at the ancient end")
    ap.add_argument("--mu", type=float, help="mutation rate per bp per generation (optional)")
    ap.add_argument("--gen", type=float, help="generation time in years (optional, with --mu)")
    ap.add_argument("--exclude", nargs="*", default=[], help="species to leave out")
    ap.add_argument("--plateau-from", type=float, default=5e-3,
                    help="Tmu from which the ancient plateau is averaged (default 5e-3)")
    ap.add_argument("--shade-below", type=float, default=1e-4,
                    help="Tmu below which PSMC is unreliable: cut from the plots (0 = keep all)")
    ap.add_argument("--show-recent", action="store_true",
                    help="show the recent region greyed out instead of cutting it")
    a = ap.parse_args()

    groups = {}
    if a.groups:
        for line in open(a.groups):
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2 and p[0] != "species":
                groups[p[0]] = p[1]

    data = {}
    for f in sorted(glob.glob(os.path.join(a.psmc_dir, "*", "*.psmc"))):
        if f.endswith(".boot.psmc"):
            continue
        sp = os.path.basename(f)[:-5]
        if sp in a.exclude or short(sp) in a.exclude:
            continue
        reps = parse_psmc(f)
        if not reps:
            sys.stderr.write(f"WARNING: no complete round in {f}, skipped\n")
            continue
        boots = []
        bf = f[:-5] + ".boot.psmc"
        if os.path.exists(bf):
            boots = parse_psmc(bf)
        data[sp] = dict(main=reps[-1], boots=boots, group=groups.get(sp, default_group(sp)))
    if not data:
        sys.exit(f"no .psmc files under {a.psmc_dir}/*/")
    os.makedirs(a.out, exist_ok=True)

    # ---- summary table
    rows = []
    for sp, d in data.items():
        th0, rs = d["main"]
        xs, ys = scaled(th0, rs, a.bin)
        n = len(xs)
        lo, hi = a.trim_start, n - a.trim_end
        hm = harmonic_mean(xs, ys, lo, hi)
        bh = sorted(harmonic_mean(*scaled(t, r, a.bin), lo, hi) for t, r in d["boots"])
        ci = (bh[int(0.025 * (len(bh) - 1))], bh[int(math.ceil(0.975 * (len(bh) - 1)))]) if len(bh) >= 10 else ("", "")
        k0 = next((k for k in range(n) if xs[k] >= a.plateau_from), hi)
        plat = harmonic_mean(xs, ys, k0, hi)
        rows.append((sp, d["group"], th0 / a.bin, hm, *ci, len(d["boots"]),
                     xs[lo] if lo < n else float("nan"), xs[min(hi, n - 1)], plat))
    rows.sort(key=lambda r: (r[1], r[3]))
    with open(os.path.join(a.out, "psmc_summary.tsv"), "w") as fh:
        fh.write("species\tgroup\ttheta0_per_bp\thm_theta_per_bp\thm_lo95\thm_hi95\tn_boot\t"
                 "hm_from_Tmu\thm_to_Tmu\tplateau_theta_per_bp\n")
        for r in rows:
            fh.write("\t".join(f"{v:.6g}" if isinstance(v, float) else str(v) for v in r) + "\n")

    # ---- figures (publication style: no grid/titles, 8 pt sans, editable PDF text, mm widths)
    MM = 1 / 25.4
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "legend.fontsize": 7, "axes.linewidth": 0.6, "xtick.major.width": 0.6,
        "ytick.major.width": 0.6, "xtick.minor.width": 0.4, "xtick.major.size": 3,
        "ytick.major.size": 3, "xtick.minor.size": 1.8, "xtick.direction": "out",
        "ytick.direction": "out", "pdf.fonttype": 42, "ps.fonttype": 42,
        "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
    })
    allx = [scaled(*d["main"], a.bin)[0] for d in data.values()]
    xmin_data = min(x[1] for x in allx if len(x) > 1) / 2
    xlo = xmin_data if (a.show_recent or not a.shade_below) else a.shade_below
    xhi = max(x[-1] for x in allx) * 1.6
    order = ["core", "outside core", "outgroup", "other"]
    used = [g for g in order if any(d["group"] == g for d in data.values())]
    count = {g: sum(d["group"] == g for d in data.values()) for g in used}
    handles = [plt.Line2D([], [], color=STYLE[g]["color"], ls=STYLE[g]["ls"], lw=1.2,
                          label=f'{STYLE[g]["label"]} (n = {count[g]})') for g in used]
    XLAB = r"Time ($T\mu$, substitutions per bp)"
    YLAB = r"$\theta = 4N_e\mu$ per bp"

    def visible_ymax(sel):
        m = 0
        for d in sel:
            xs, ys = scaled(*d["main"], a.bin)
            m = max([m] + [y for x, y in zip(xs, ys) if x >= xlo])
        return m * 1.08

    def finish(ax, xlabel=XLAB, ylabel=YLAB):
        ax.set_xscale("log")
        ax.set_xlim(xlo, xhi)
        if a.show_recent and a.shade_below:
            ax.axvspan(xmin_data, a.shade_below, color="#ececea", zorder=0, lw=0)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        for sp_ in ("top", "right"):
            ax.spines[sp_].set_visible(False)

    def add_real_units(ax, top=True, right=True):
        if not (a.mu and a.gen):
            return
        if top:
            sx = ax.secondary_xaxis("top", functions=(lambda x: x / a.mu * a.gen,
                                                       lambda y: y * a.mu / a.gen))
            sx.set_xlabel(f"Years ago (\u03bc = {a.mu:g}, g = {a.gen:g} yr)")
            sx.spines["top"].set_linewidth(0.6)
        if right:
            sy = ax.secondary_yaxis("right", functions=(lambda t: t / (4 * a.mu) / 1e3,
                                                        lambda n: n * 1e3 * 4 * a.mu))
            sy.set_ylabel(r"$N_e$ (thousands)")
            sy.spines["right"].set_linewidth(0.6)

    def draw(ax, d, lw=0.9, boots=False):
        st = STYLE[d["group"]]
        if boots:
            for t, r in d["boots"]:
                X, Y = step_xy(*scaled(t, r, a.bin), xmin_data)
                ax.plot(X, Y, color=st["color"], lw=0.4, alpha=0.18)
        X, Y = step_xy(*scaled(*d["main"], a.bin), xmin_data)
        ax.plot(X, Y, color=st["color"], ls=st["ls"], lw=lw, alpha=0.9)

    def save(fig, name):
        for ext in ("pdf", "png"):
            fig.savefig(os.path.join(a.out, f"{name}.{ext}"), dpi=300)
        plt.close(fig)

    ymax_all = visible_ymax(data.values())

    # (1) main figure: one panel per group, shared y; real units on secondary axes if --mu/--gen
    grp = [g for g in used if g in ("core", "outside core", "outgroup")] or used
    fig, axes = plt.subplots(1, len(grp), figsize=(180 * MM, 62 * MM), sharey=True, squeeze=False)
    for i, g in enumerate(grp):
        ax = axes[0][i]
        for d in data.values():
            if d["group"] == g:
                draw(ax, d, boots=True)
        finish(ax, ylabel=YLAB if i == 0 else "")
        ax.set_ylim(0, ymax_all)
        add_real_units(ax, top=True, right=(i == len(grp) - 1))
        ax.text(0.02, 0.97, f"{chr(97 + i)}", transform=ax.transAxes, fontweight="bold",
                fontsize=9, va="top")
        ax.text(0.98, 0.97, f'{STYLE[g]["label"]}, n = {count[g]}', transform=ax.transAxes,
                va="top", ha="right", color=STYLE[g]["color"])
    fig.tight_layout(w_pad=1.0)
    save(fig, "psmc_groups")

    # (2) single-panel overlay
    fig, ax = plt.subplots(figsize=(120 * MM, 70 * MM))
    for g in order:
        for d in data.values():
            if d["group"] == g:
                draw(ax, d)
    finish(ax)
    ax.set_ylim(0, ymax_all)
    add_real_units(ax)
    ax.legend(handles=handles, frameon=False, loc="upper right")
    fig.tight_layout()
    save(fig, "psmc_all")

    # (3) small multiples, shared axes (supplement)
    sps = [r[0] for r in rows]
    ncol = 4
    nrow = math.ceil(len(sps) / ncol)
    fig, axes = plt.subplots(nrow, ncol, figsize=(180 * MM, (34 * nrow + 10) * MM), sharex=True,
                             sharey=True, squeeze=False)
    for i, sp in enumerate(sps):
        ax = axes[i // ncol][i % ncol]
        draw(ax, data[sp], lw=1.0, boots=True)
        finish(ax, xlabel="", ylabel="")
        ax.set_ylim(0, ymax_all)
        ax.text(0.03, 0.95, short(sp), transform=ax.transAxes, va="top", style="italic")
    for j in range(len(sps), nrow * ncol):
        axes[j // ncol][j % ncol].axis("off")
        # keep x tick labels on the last row that has panels
        above = axes[j // ncol - 1][j % ncol]
        above.xaxis.set_tick_params(labelbottom=True)
    fig.supxlabel(XLAB, fontsize=8)
    fig.supylabel(YLAB, fontsize=8)
    fig.legend(handles=handles, frameon=False, loc="lower center", ncol=len(handles),
               bbox_to_anchor=(0.5, 1.0))
    fig.tight_layout()
    save(fig, "psmc_by_species")

    print(f"{len(data)} species -> {a.out}/ (psmc_all, psmc_by_species, psmc_summary.tsv)")
    print(f"{'species':22s}{'group':14s}{'theta0/bp':>11s}{'hm theta/bp':>13s}{'plateau':>10s}")
    for r in rows:
        print(f"{r[0]:22s}{r[1]:14s}{r[2]:11.5f}{r[3]:13.5f}{r[-1]:10.5f}")


if __name__ == "__main__":
    main()
