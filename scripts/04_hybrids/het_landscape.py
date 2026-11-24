#!/usr/bin/env python3
"""het_landscape.py - heterozygosity along the chromosomes: are the high-piS genomes mosaics?

Used for: Supplementary Table (landscapes).

Question: are the five high-piS core genomes (micromalus, melliana, prunifolia, floribunda, spectabilis)
combinations of divergent lineages? If so, their genomes should be mosaics: tracts where the two haplotypes come from
different parental lineages (high heterozygosity, about the parental divergence) and tracts where
they come from the same lineage (low heterozygosity, background). This measures that directly in
4-fold units:
  - window 4-fold heterozygosity (pooled from the per-gene counts of pin_pis.py)
  - a two-class binomial mixture over windows (p_low, p_high, weight f) vs one class (delta BIC)
  - a two-state HMM along each chromosome (Viterbi) -> high-het tracts, their number and length
  - d_high = Jukes-Cantor(p_high): the divergence between the parental haplotypes in the high
    tracts, compared with between-reference 4-fold divergences (pairwise_4fold.tsv, optional).
    d_high above every within-core divergence would point to a parent outside the sampled core.

Controls: run every species. Non-admixed genomes also vary in diversity along the chromosomes
(recombination, selection, reference bias), so a two-class fit alone means little; the signal is
a contrast: high-heterozygosity genomes should show a clearly separated high class (p_high/p_low >> controls),
an intermediate f, and long tracts; controls should not.

Inputs (from the working directory):
  species_table.tsv                     include = yes species, GFF paths (as pin_pis.py and 02_run_pinpis_all.py)
  selection/v2/<sp>.pinpis_genes.tsv    per-gene 0/4-fold het and site counts (pin_pis.py)
  <sp>/target_len.lst + FASTA .fai      chromosome set and lengths
  selection/v2/hump/pairwise_4fold.tsv  between-reference 4-fold divergence (columns pair_type, d_JC), optional
Outputs (selection/v2/landscape/):
  <sp>.windows.tsv        per window: chrom, start, end, genes, 4-fold sites/hets, piS, state
  landscape_summary.tsv   per species: p_low, p_high, d_high, f (mixture), f (HMM), tracts, ...
  landscape_tracks.pdf/png  window piS along the genome, HMM high state shaded, all species
  landscape_summary.pdf/png d_high and p_low per species against between-lineage divergence

Usage:
  python scripts/04_hybrids/het_landscape.py                  # 1-Mb windows, all species
  python scripts/04_hybrids/het_landscape.py --window 500000 --only Malus_micromalus Malus_sylvestris
Needs pin_pis.py in the same folder; numpy, matplotlib.
"""
import argparse
import csv
import importlib.util
import math
import os
import sys
from collections import defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
COL = {"core": "#2a78d6", "outside core": "#eb6834", "outgroup": "#6f6f6a", "other": "#9a9a94"}
INK, MUTED, BAND = "#2b2b29", "#8a8a84", "#e9e9e5"


class Groups:
    """Lineage of each species (core = clades I+II of the species tree; M. fusca outside)."""
    CORE = {"baccata", "halliana", "sargentii", "micromalus", "domestica", "sylvestris",
            "prunifolia", "floribunda", "melliana", "spectabilis"}
    OUTSIDE = {"fusca", "komarovii", "honanensis", "ombrophila", "yunnanensis", "doumeri", "ioensis", "coronaria"}

    @staticmethod
    def short(sp):
        return sp.split("_", 1)[1] if sp.startswith(("Malus_", "Pyrus_")) else sp

    @staticmethod
    def default_group(sp):
        s = Groups.short(sp)
        if "Pyrus" in sp:
            return "outgroup"
        return "core" if s in Groups.CORE else ("outside core" if s in Groups.OUTSIDE else "other")


def load(name, fname):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, fname))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def jc(p):
    return -0.75 * math.log(1 - 4 * p / 3) if 0 <= p < 0.75 else float("nan")


def binom_logpmf(k, n, p):
    p = min(max(p, 1e-9), 1 - 1e-9)
    return k * math.log(p) + (n - k) * math.log(1 - p)   # binomial coefficient cancels in comparisons


def fit_mixture(k, n, iters=500, tol=1e-9):
    """Two-class binomial mixture over windows. Returns p_low, p_high, f_high, loglik2, loglik1."""
    k, n = np.asarray(k, float), np.asarray(n, float)
    p1 = k.sum() / n.sum()
    ll1 = float(np.sum(k * np.log(p1) + (n - k) * np.log(1 - p1)))
    r = k / n
    pl, ph, f = np.quantile(r, 0.25), np.quantile(r, 0.9), 0.3
    if ph <= pl:
        ph = pl * 1.5 + 1e-6
    prev = -np.inf
    for _ in range(iters):
        la = np.log(1 - f) + k * np.log(pl) + (n - k) * np.log(1 - pl)
        lb = np.log(f) + k * np.log(ph) + (n - k) * np.log(1 - ph)
        mx = np.maximum(la, lb)
        lse = mx + np.log(np.exp(la - mx) + np.exp(lb - mx))
        w = np.exp(lb - lse)
        ll = float(lse.sum())
        f = min(max(w.mean(), 1e-4), 1 - 1e-4)
        pl = max(((1 - w) * k).sum() / ((1 - w) * n).sum(), 1e-7)
        ph = max((w * k).sum() / (w * n).sum(), 1e-7)
        if pl > ph:
            pl, ph, f = ph, pl, 1 - f
        if ll - prev < tol:
            break
        prev = ll
    return pl, ph, f, ll, ll1


def viterbi(k, n, pl, ph, f, switch):
    """Two-state HMM along one chromosome (0 = low, 1 = high), stationary start (1-f, f)."""
    T = len(k)
    if T == 0:
        return []
    ls = math.log(switch)
    lst = math.log(1 - switch)
    em = [[binom_logpmf(k[t], n[t], pl), binom_logpmf(k[t], n[t], ph)] for t in range(T)]
    v = [math.log(1 - f) + em[0][0], math.log(f) + em[0][1]]
    back = []
    for t in range(1, T):
        b, nv = [0, 0], [0.0, 0.0]
        for s in (0, 1):
            stay, move = v[s] + lst, v[1 - s] + ls
            b[s], nv[s] = (s, stay) if stay >= move else (1 - s, move)
            nv[s] += em[t][s]
        back.append(b)
        v = nv
    s = 0 if v[0] >= v[1] else 1
    path = [s]
    for b in reversed(back):
        s = b[s]
        path.append(s)
    return path[::-1]


def chrom_lengths(row, sp):
    fai = row["fasta"] + ".fai"
    lens = {}
    if os.path.exists(fai):
        for line in open(fai):
            c = line.split("\t")
            lens[c[0]] = int(c[1])
    tl = os.path.join(sp, "target_len.lst")
    keep = [l.split()[0] for l in open(tl) if l.strip()] if os.path.exists(tl) else sorted(lens)
    return {c: lens.get(c) for c in keep}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", default="species_table.tsv")
    ap.add_argument("--genes-dir", default="selection/v2")
    ap.add_argument("--pairwise", default="selection/v2/hump/pairwise_4fold.tsv")
    ap.add_argument("--out", default="selection/v2/landscape")
    ap.add_argument("--only", nargs="*", help="species to run (default: all include = yes)")
    ap.add_argument("--groups", help="TSV species<TAB>group (default: core = clades I+II of the species tree)")
    ap.add_argument("--window", type=int, default=1_000_000, help="window size, bp")
    ap.add_argument("--min-sites", type=int, default=1500, help="min 4-fold sites per window")
    ap.add_argument("--switch", type=float, default=0.05, help="HMM state-switch probability per window")
    ap.add_argument("--min-dbic", type=float, default=10,
                    help="two classes accepted only if delta BIC >= this; otherwise f/tracts reported as NA")
    a = ap.parse_args()
    m08, m17 = load("m08", "../01_pinpis/pin_pis.py"), Groups
    os.makedirs(a.out, exist_ok=True)

    groups = {}
    if a.groups:
        for line in open(a.groups):
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2 and p[0] != "species":
                groups[p[0]] = p[1]
    grp = lambda sp: groups.get(sp, m17.default_group(sp))  # noqa: E731

    with open(a.table) as fh:
        table = {r["species"]: r for r in csv.DictReader(fh, delimiter="\t")
                 if r["include"].strip().lower() == "yes"}
    species = a.only or sorted(table)

    pair_d = defaultdict(list)
    if os.path.exists(a.pairwise):
        with open(a.pairwise) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                pair_d[r["pair_type"]].append(float(r["d_JC"]))
    core_d = np.array(pair_d.get("within core", []))

    results, tracks = [], {}
    for sp in species:
        row = table.get(sp)
        gfile = os.path.join(a.genes_dir, f"{sp}.pinpis_genes.tsv")
        if row is None or not os.path.exists(gfile):
            print(f"SKIP {sp}: not in table or no {gfile}")
            continue
        cds, _ = m08.read_gff(row["gff"])
        loc = {tid: (segs[0][0], min(s[1] for s in segs), max(s[2] for s in segs)) for tid, segs in cds.items()}
        lens = chrom_lengths(row, sp)
        win = defaultdict(lambda: [0, 0, 0])       # (chrom, idx) -> genes, 4fold sites, 4fold hets
        n_genes = n_placed = 0
        with open(gfile) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                n_genes += 1
                L = loc.get(r["transcript"])
                if L is None or L[0] not in lens:
                    continue
                n_placed += 1
                key = (L[0], ((L[1] + L[2]) // 2) // a.window)
                w = win[key]
                w[0] += 1
                w[1] += int(r["4fold_sites"])
                w[2] += int(r["4fold_het"])
        if n_placed < 0.8 * n_genes:
            print(f"WARNING {sp}: only {n_placed}/{n_genes} genes placed (transcript IDs vs GFF?)")
        chroms = [c for c in lens if any(k[0] == c for k in win)]
        keys = [(c, i) for c in chroms for i in sorted(i for cc, i in win if cc == c)
                if win[(c, i)][1] >= a.min_sites]
        if len(keys) < 20:
            print(f"SKIP {sp}: only {len(keys)} windows with >= {a.min_sites} 4-fold sites")
            continue
        k = np.array([win[x][2] for x in keys])
        n = np.array([win[x][1] for x in keys])
        pl, ph, f, ll2, ll1 = fit_mixture(k, n)
        dbic = (-2 * ll1 + 1 * math.log(len(k))) - (-2 * ll2 + 3 * math.log(len(k)))
        state = {}
        for c in chroms:
            ck = [x for x in keys if x[0] == c]
            path = viterbi([win[x][2] for x in ck], [win[x][1] for x in ck], pl, ph, f, a.switch)
            state.update(zip(ck, path))
        # tracts: runs of high state along each chromosome (consecutive kept windows)
        tract_len = []
        for c in chroms:
            ck = [x for x in keys if x[0] == c]
            run = 0
            for x in ck + [None]:
                if x is not None and state[x] == 1:
                    run += 1
                elif run:
                    tract_len.append(run * a.window / 1e6)
                    run = 0
        f_hmm = float(np.mean([state[x] for x in keys]))
        pis = k.sum() / n.sum()
        disp = float(np.var(k / n) / np.mean(pis * (1 - pis) / n))   # >1 = more variable than binomial
        two = dbic >= a.min_dbic
        if not two:
            state = {x: 0 for x in keys}
            tract_len = []
            f_hmm = 0.0
        d_high = jc(ph)
        res = dict(species=sp, group=grp(sp), piS=pis, windows=len(keys), two_class="yes" if two else "no",
                   p_low=pl, p_high=ph,
                   ratio=ph / pl if pl > 0 else float("nan"), d_high=d_high, f_mix=f, f_hmm=f_hmm,
                   dBIC=dbic, dispersion=disp, n_tracts=len(tract_len),
                   tract_median_Mb=float(np.median(tract_len)) if tract_len else 0.0,
                   tract_max_Mb=float(max(tract_len)) if tract_len else 0.0,
                   d_high_pct_within_core=float((core_d < d_high).mean() * 100) if len(core_d) else float("nan"))
        results.append(res)
        tracks[sp] = (keys, k, n, state, lens)
        with open(os.path.join(a.out, f"{sp}.windows.tsv"), "w") as fh:
            fh.write("chrom\tstart\tend\tgenes\t4fold_sites\t4fold_het\tpiS\tstate\n")
            for x in keys:
                g_, s_, h_ = win[x]
                fh.write(f"{x[0]}\t{x[1] * a.window}\t{(x[1] + 1) * a.window}\t{g_}\t{s_}\t{h_}\t"
                         f"{h_ / s_:.6f}\t{'high' if state[x] else 'low'}\n")
        print(f"  {sp}: {len(keys)} windows, piS {pis:.4f}, p_low {pl:.4f}, p_high {ph:.4f}, "
              f"f {f:.2f}, tracts {len(tract_len)}")

    if not results:
        sys.exit("nothing to summarise")
    cols = ["species", "group", "piS", "windows", "two_class", "p_low", "p_high", "ratio", "d_high", "f_mix", "f_hmm",
            "dBIC", "dispersion", "n_tracts", "tract_median_Mb", "tract_max_Mb", "d_high_pct_within_core"]
    results.sort(key=lambda r: (r["group"] != "core", -r["piS"]))
    with open(os.path.join(a.out, "landscape_summary.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in results:
            fh.write("\t".join(f"{r[c]:.5g}" if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")

    if len(core_d):
        print(f"\nbetween-reference 4-fold divergence: within core {core_d.min():.4f}-{core_d.max():.4f} "
              f"(median {np.median(core_d):.4f})"
              + (f"; core vs outside from {min(pair_d['core - outside core']):.4f}" if pair_d.get("core - outside core") else ""))
    print(f"\n{'species':20s}{'grp':>5s}{'piS':>8s}{'p_low':>8s}{'p_high':>8s}{'ratio':>7s}{'d_high':>8s}"
          f"{'f_mix':>7s}{'f_hmm':>7s}{'tracts':>7s}{'med Mb':>7s}{'dBIC':>8s}{'%core<d_hi':>11s}")
    for r in results:
        if r["two_class"] == "yes":
            tail = (f"{r['ratio']:7.2f}{r['d_high']:8.4f}{r['f_mix']:7.2f}{r['f_hmm']:7.2f}{r['n_tracts']:7d}"
                    f"{r['tract_median_Mb']:7.1f}{r['dBIC']:8.0f}{r['d_high_pct_within_core']:11.0f}")
        else:
            tail = f"{'one class (no separable high-het tracts)':>48s}{r['dBIC']:8.0f}"
        print(f"{m17.short(r['species']):20s}{r['group'][:4]:>5s}{r['piS']:8.4f}{r['p_low']:8.4f}"
              f"{r['p_high']:8.4f}" + tail)

    # ---- figures
    MM = 1 / 25.4
    plt.rcParams.update({"font.family": "sans-serif",
                         "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
                         "font.size": 7, "axes.linewidth": 0.5, "xtick.major.width": 0.5,
                         "ytick.major.width": 0.5, "pdf.fonttype": 42, "savefig.bbox": "tight"})
    order = [r["species"] for r in results]
    ymax = max(np.quantile(t[1] / t[2], 0.995) for t in tracks.values()) * 1.1
    fig, axes = plt.subplots(len(order), 1, figsize=(180 * MM, (9 * len(order) + 12) * MM), sharex=False)
    axes = np.atleast_1d(axes)
    for ax, sp in zip(axes, order):
        keys, k, n, state, lens = tracks[sp]
        res = next(r for r in results if r["species"] == sp)
        offs, x0 = {}, 0
        for c in lens:
            offs[c] = x0
            x0 += (lens[c] or 0) + 5e6
        xs = np.array([offs[c] + (i + 0.5) * a.window for c, i in keys]) / 1e6
        ys = k / n
        hi = np.array([state[x] for x in keys]) == 1
        for c in lens:
            if lens[c]:
                ax.axvspan(offs[c] / 1e6, (offs[c] + lens[c]) / 1e6, color=BAND if list(lens).index(c) % 2 else "white",
                           lw=0, zorder=0)
        ax.scatter(xs[~hi], ys[~hi], s=1.5, color=MUTED, lw=0)
        ax.scatter(xs[hi], ys[hi], s=1.5, color=COL.get(res["group"], MUTED), lw=0)
        if res["two_class"] == "yes":
            ax.axhline(res["p_low"], color=MUTED, lw=0.5, ls=":")
            ax.axhline(res["p_high"], color=COL.get(res["group"], MUTED), lw=0.5, ls=":")
        else:
            ax.axhline(res["piS"], color=MUTED, lw=0.5, ls=":")
        ax.set_xlim(0, x0 / 1e6)
        ax.set_ylim(0, ymax)
        ax.set_yticks([0, round(ymax / 2, 3)])
        ax.tick_params(labelsize=6, length=2)
        ax.set_xticks([])
        for s_ in ("top", "right", "bottom"):
            ax.spines[s_].set_visible(False)
        lab = f"{m17.short(sp)}  f = {res['f_hmm']:.2f}" if res["two_class"] == "yes" else m17.short(sp)
        ax.text(1.005, 0.5, lab, transform=ax.transAxes, va="center",
                style="italic", fontsize=6.5)
    last = axes[-1]
    keys, _, _, _, lens = tracks[order[-1]]
    offs, x0 = {}, 0
    for c in lens:
        offs[c] = x0
        x0 += (lens[c] or 0) + 5e6
    last.set_xticks([(offs[c] + (lens[c] or 0) / 2) / 1e6 for c in lens])
    last.set_xticklabels([str(i + 1) for i in range(len(lens))], fontsize=6)
    last.set_xlabel("Chromosome (window 4-fold heterozygosity; coloured = HMM high-heterozygosity state)")
    fig.supylabel(r"$\pi_S$ per window", fontsize=7)
    fig.tight_layout(h_pad=0.2)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(a.out, f"landscape_tracks.{ext}"), dpi=300)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(120 * MM, 70 * MM))
    if len(core_d):
        ax.axhspan(core_d.min(), core_d.max(), color="#dfe9f7", lw=0, zorder=0)
        ax.text(len(order) - 0.4, core_d.max(), "within-core divergence", ha="right", va="bottom",
                fontsize=6, color=COL["core"])
        co = pair_d.get("core - outside core")
        if co:
            ax.axhspan(min(co), max(co), color="#fbe3d8", lw=0, zorder=0)
            ax.text(len(order) - 0.4, max(co), "core vs outside divergence", ha="right", va="bottom",
                    fontsize=6, color=COL["outside core"])
    for i, r in enumerate(results):
        c = COL.get(r["group"], MUTED)
        if r["two_class"] == "yes":
            ax.plot([i, i], [r["p_low"], r["d_high"]], color=c, lw=0.8, alpha=0.5)
            ax.scatter([i], [r["d_high"]], s=16, color=c, zorder=3)
            ax.scatter([i], [r["p_low"]], s=16, facecolor="white", edgecolor=c, lw=0.8, zorder=3)
        else:
            ax.scatter([i], [r["piS"]], s=16, facecolor="white", edgecolor=c, lw=0.8, marker="s", zorder=3)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([m17.short(s) for s in order], rotation=45, ha="right", style="italic")
    ax.set_ylabel("Per 4-fold site")
    ax.set_ylim(bottom=0)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    ax.legend(handles=[plt.Line2D([], [], ls="", marker="o", color=MUTED, label="high-heterozygosity class (d_high)"),
                       plt.Line2D([], [], ls="", marker="o", markerfacecolor="white", color=MUTED,
                                  label="low class (p_low)"),
                       plt.Line2D([], [], ls="", marker="s", markerfacecolor="white", color=MUTED,
                                  label="one class only (piS)")],
              frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(a.out, f"landscape_summary.{ext}"), dpi=300)
    plt.close(fig)
    print(f"\n-> {a.out}/ (landscape_summary.tsv, <sp>.windows.tsv, landscape_tracks, landscape_summary)")


if __name__ == "__main__":
    main()
