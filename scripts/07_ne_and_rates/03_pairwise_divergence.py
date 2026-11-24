#!/usr/bin/env python3
"""03_pairwise_divergence.py - does the PSMC hump match the divergence between Malus lineages?

Used for: 4-fold divergence between reference assemblies (pairwise_4fold.tsv), input of 04_relative_rates.py.

Hypothesis: the tall PSMC hump in the high-piS core crabapples (micromalus, floribunda, prunifolia,
melliana, spectabilis) comes from hybrid ancestry. Under a split-then-admix history, going back in
time the two haplotypes of one individual sit in separate parental lineages from the admixture
until the lineages' split and cannot coalesce there; PSMC reads this as a large Ne between the two
times. So the hump START approximates the admixture and the hump END (where theta falls back to the
ancestral plateau) approximates the split of the parental lineages. The PEAK is not a
coalescence time. Prediction: the hump end, as pairwise divergence 2*T*mu, lies within the range
of divergences between sampled core lineages; and piS of hump species is of the same order.
Divergence between two references includes ancestral polymorphism (d = 2*mu*T_split + theta_anc),
so the comparable PSMC quantity is d_parents = (2*T*mu_end + plateau theta) * r. Checked against
the exact inverse coalescence rate (msprime) for a split at 4e5 and admixture at 1e5 generations:
hump from 0.99e5 to 4.04e5 generations at the 20% level.

Units. All divergences are per 4-fold degenerate site, as piS from pin_pis.py. PSMC time is per genome-
wide called bp; each species is converted with r = piS / H, where H is the heterozygosity implied
by its own PSMC curve (2 * mean coalescence time in T*mu units), so d = 2 * T*mu * r.

Steps
  1. pairwise divergence between species references at 4-fold sites of the BUSCO codon alignments
     (tree/loci/*.fna from 01_species_tree.py): pooled over loci, Jukes-Cantor, 95% CI by bootstrapping loci.
     References are single sequences, so this is between-lineage divergence plus ancestral
     polymorphism, the same quantity a PSMC split time measures.
  2. per species: peak = max theta in --peak-range (T*mu); edges where theta falls to
     plateau + --edge-frac * (peak - plateau); plateau = harmonic mean theta at T*mu >= --plateau-from.
     Hump species: peak/plateau >= --hump-ratio. PSMC smooths sharp changes, so edges are
     approximate (the end tends to be placed a little early, the start a little late).
  3. where d_end and piS fall among the within-core divergences (percentiles), nearest species.

Outputs (selection/v2/hump/): pairwise_4fold.tsv, hump_summary.tsv, hump_divergence.pdf/.png

Usage (from the working directory):
  python scripts/07_ne_and_rates/03_pairwise_divergence.py
Needs 02_psmc_theta.py in the same folder (PSMC parser), numpy, matplotlib.
"""
import argparse
import csv
import glob
import importlib.util
import math
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
FOURFOLD = {"CT", "GT", "TC", "CC", "AC", "GC", "CG", "GG"}   # first two bases of 4-fold families
COLORS = {"core": "#2a78d6", "outside core": "#eb6834", "outgroup": "#6f6f6a", "other": "#9a9a94"}


def load_17():
    spec = importlib.util.spec_from_file_location("psmc17", os.path.join(HERE, "02_psmc_theta.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            elif line:
                buf.append(line)
    if name:
        seqs[name] = "".join(buf).upper()
    return seqs


def fourfold_counts(a, b):
    """(sites, differences) at 4-fold degenerate third positions shared by both codons."""
    n = d = 0
    for i in range(0, min(len(a), len(b)) - 2, 3):
        ca, cb = a[i:i + 3], b[i:i + 3]
        if ca[:2] != cb[:2] or ca[:2] not in FOURFOLD:
            continue
        if ca[2] not in "ACGT" or cb[2] not in "ACGT":
            continue
        n += 1
        d += ca[2] != cb[2]
    return n, d


def jc(p):
    return -0.75 * math.log(1 - 4 * p / 3) if p < 0.75 else float("nan")


def expected_x(xs, ys):
    """Mean coalescence time in x = T*mu units under the PSMC step function (hazard 2/theta per x)."""
    surv, ex = 1.0, 0.0
    for k in range(len(xs)):
        y = ys[k]
        if k + 1 < len(xs):
            dx = xs[k + 1] - xs[k]
            ex += surv * (y / 2) * (1 - math.exp(-2 * dx / y))
            surv *= math.exp(-2 * dx / y)
        else:
            ex += surv * y / 2
    return ex


def read_table(path, key="species"):
    with open(path) as fh:
        return {r[key]: r for r in csv.DictReader(fh, delimiter="\t")}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--loci", default="tree/loci")
    ap.add_argument("--pinpis", default="selection/v2/pinpis_all_species.tsv")
    ap.add_argument("--psmc-dir", default="psmc")
    ap.add_argument("--out", default="selection/v2/hump")
    ap.add_argument("--groups", help="TSV species<TAB>group (default: as in 02_psmc_theta.py)")
    ap.add_argument("--bin", type=int, default=100)
    ap.add_argument("--trim-start", type=int, default=4)
    ap.add_argument("--peak-range", default="3e-4,5e-3", help="T*mu window searched for the peak")
    ap.add_argument("--r-fixed", type=float,
                    help="use this 4-fold/genome-wide ratio for all species instead of each species' own "
                         "(sensitivity: e.g. the median r)")
    ap.add_argument("--edge-frac", type=float, default=0.2,
                    help="hump edges where theta falls to plateau + frac*(peak - plateau)")
    ap.add_argument("--plateau-from", type=float, default=5e-3)
    ap.add_argument("--hump-ratio", type=float, default=2.5,
                    help="peak/plateau theta at or above which a species counts as a hump species")
    ap.add_argument("--boot", type=int, default=200, help="bootstrap replicates over loci")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    m17 = load_17()
    os.makedirs(a.out, exist_ok=True)
    rng = np.random.default_rng(a.seed)

    groups = {}
    if a.groups:
        for line in open(a.groups):
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2 and p[0] != "species":
                groups[p[0]] = p[1]
    grp = lambda sp: groups.get(sp, m17.default_group(sp))  # noqa: E731

    # ---- 1. pairwise 4-fold divergence
    files = sorted(glob.glob(os.path.join(a.loci, "*.fna")))
    if not files:
        sys.exit(f"no codon alignments in {a.loci} (run 01_species_tree.py align)")
    aln = [read_fasta(f) for f in files]
    taxa = sorted({t for x in aln for t in x})
    T, L = len(taxa), len(aln)
    idx = {t: i for i, t in enumerate(taxa)}
    N = np.zeros((L, T, T))
    D = np.zeros((L, T, T))
    for k, x in enumerate(aln):
        names = [t for t in taxa if t in x]
        for i, s in enumerate(names):
            for t in names[i + 1:]:
                n, d = fourfold_counts(x[s], x[t])
                N[k, idx[s], idx[t]] = N[k, idx[t], idx[s]] = n
                D[k, idx[s], idx[t]] = D[k, idx[t], idx[s]] = d
    Ns, Ds = N.sum(0), D.sum(0)
    boots = []
    for _ in range(a.boot):
        w = np.bincount(rng.integers(0, L, L), minlength=L)
        boots.append(np.tensordot(w, D, 1) / np.maximum(np.tensordot(w, N, 1), 1))
    boots = np.array(boots)
    pairs = []
    with open(os.path.join(a.out, "pairwise_4fold.tsv"), "w") as fh:
        fh.write("sp1\tsp2\tgroup1\tgroup2\tpair_type\tn_4fold_sites\tp\td_JC\tlo95\thi95\n")
        for i in range(T):
            for j in range(i + 1, T):
                s, t = taxa[i], taxa[j]
                g1, g2 = grp(s), grp(t)
                ptype = " - ".join(sorted([g1, g2])) if g1 != g2 else f"within {g1}"
                p = Ds[i, j] / Ns[i, j] if Ns[i, j] else float("nan")
                dj = jc(p)
                lo, hi = (jc(q) for q in np.percentile(boots[:, i, j], [2.5, 97.5]))
                pairs.append((s, t, ptype, dj))
                fh.write(f"{s}\t{t}\t{g1}\t{g2}\t{ptype}\t{int(Ns[i, j])}\t{p:.6g}\t{dj:.6g}\t{lo:.6g}\t{hi:.6g}\n")
    print(f"{L} loci, {T} taxa, {len(pairs)} pairs -> {a.out}/pairwise_4fold.tsv")

    # ---- 2. PSMC hump per species
    pin = read_table(a.pinpis) if os.path.exists(a.pinpis) else {}
    lo_t, hi_t = (float(v) for v in a.peak_range.split(","))
    rows = []
    for f in sorted(glob.glob(os.path.join(a.psmc_dir, "*", "*.psmc"))):
        if f.endswith(".boot.psmc"):
            continue
        sp = os.path.basename(f)[:-5]
        reps = m17.parse_psmc(f)
        if not reps:
            continue
        th0, rs = reps[-1]
        xs, ys = m17.scaled(th0, rs, a.bin)
        n = len(xs)
        H = 2 * expected_x(xs, ys)          # PSMC-implied genome-wide heterozygosity per bp
        mid = [math.sqrt(xs[k] * xs[k + 1]) if xs[k] > 0 else xs[k + 1] / 2 for k in range(n - 1)] + [xs[-1]]
        cand = [k for k in range(a.trim_start, n) if lo_t <= mid[k] <= hi_t]
        if not cand:
            continue
        kp = max(cand, key=lambda k: ys[k])
        plat = m17.harmonic_mean(xs, ys, next((k for k in range(n) if xs[k] >= a.plateau_from), n - 1), n - 1)
        lvl = plat + a.edge_frac * (ys[kp] - plat)
        ke = kp
        while ke + 1 < n and ys[ke] > lvl:
            ke += 1
        ks = kp
        while ks - 1 >= a.trim_start and ys[ks - 1] > lvl:
            ks -= 1
        pis = float(pin[sp]["piS"]) if sp in pin and "piS" in pin[sp] else float("nan")
        r = a.r_fixed if a.r_fixed else (pis / H if H > 0 else float("nan"))
        rows.append(dict(species=sp, group=grp(sp), piS=pis, H_psmc=H, r=r,
                         Tmu_start=xs[ks], Tmu_peak=mid[kp], Tmu_end=xs[ke],
                         theta_peak=ys[kp], plateau=plat, ratio=ys[kp] / plat if plat > 0 else float("nan"),
                         d_start=2 * xs[ks] * r, d_peak=2 * mid[kp] * r, d_end=2 * xs[ke] * r,
                         d_parents=(2 * xs[ke] + plat) * r))
    if not rows:
        sys.exit("no PSMC results found")

    # ---- 3. compare
    by_type = {}
    for s, t, ptype, dj in pairs:
        by_type.setdefault(ptype, []).append(dj)
    core_pairs = np.array(by_type.get("within core", []))
    pct = lambda v: float((core_pairs < v).mean() * 100) if len(core_pairs) else float("nan")  # noqa: E731
    cols = ["species", "group", "piS", "H_psmc", "r", "Tmu_start", "Tmu_peak", "Tmu_end", "theta_peak",
            "plateau", "ratio", "hump", "d_start", "d_peak", "d_end", "d_parents", "d_parents_pct_within_core",
            "piS_pct_within_core", "nearest_species", "d_nearest", "nearest_core_lineage_d"]
    with open(os.path.join(a.out, "hump_summary.tsv"), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for x in rows:
            x["hump"] = "yes" if x["ratio"] >= a.hump_ratio else "no"
            x["d_parents_pct_within_core"] = pct(x["d_parents"])
            x["piS_pct_within_core"] = pct(x["piS"])
            own = [(t if s == x["species"] else s, dj) for s, t, _, dj in pairs if x["species"] in (s, t)]
            near = min(own, key=lambda z: z[1]) if own else ("", float("nan"))
            x["nearest_species"], x["d_nearest"] = near
            core_d = [dj for o, dj in own if grp(o) == "core"]
            x["nearest_core_lineage_d"] = min(core_d) if core_d else float("nan")
            fh.write("\t".join(f"{x[c]:.4g}" if isinstance(x[c], float) else str(x[c]) for c in cols) + "\n")

    rs_ = [x["r"] for x in rows]
    print(f"\nr = piS / PSMC-implied genome-wide het: median {np.nanmedian(rs_):.2f}, "
          f"range {np.nanmin(rs_):.2f}-{np.nanmax(rs_):.2f}")
    print("pairwise 4-fold divergence between references (JC):")
    for ptype, v in sorted(by_type.items()):
        v = np.array(v)
        print(f"  {ptype:28s} n={len(v):3d}  median {np.median(v):.4f}  range {v.min():.4f}-{v.max():.4f}")
    print(f"\nhump edges at {a.edge_frac:g} of (peak - plateau); d = 2*Tmu*r per 4-fold site; "
          f"d_par = d_end + plateau*r = expected divergence between the parental lineages")
    print(f"{'species':22s}{'group':14s}{'piS':>8s}{'r':>6s}{'pk/plat':>8s} hump{'d_start':>9s}{'d_peak':>8s}"
          f"{'d_end':>8s}{'d_par':>8s}{'%core<d_par':>12s}{'%core<piS':>10s}")
    for x in sorted(rows, key=lambda z: (-z["ratio"])):
        print(f"{x['species']:22s}{x['group']:14s}{x['piS']:8.4f}{x['r']:6.2f}{x['ratio']:8.2f} {x['hump']:4s}"
              f"{x['d_start']:9.4f}{x['d_peak']:8.4f}{x['d_end']:8.4f}{x['d_parents']:8.4f}"
              f"{x['d_parents_pct_within_core']:12.0f}{x['piS_pct_within_core']:10.0f}")

    # ---- figure
    plt.rcParams.update({"font.family": "sans-serif",
                         "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
                         "font.size": 8, "axes.linewidth": 0.6, "pdf.fonttype": 42,
                         "savefig.bbox": "tight"})
    order = [t for t in ("within core", "within outside core", "core - outside core",
                         "core - outgroup", "outgroup - outside core") if t in by_type]
    hump = sorted([x for x in rows if x["hump"] == "yes"], key=lambda z: z["d_peak"])
    fig, ax = plt.subplots(figsize=((95 + 12 * len(hump)) / 25.4, 70 / 25.4))
    for i, t in enumerate(order):
        v = np.array(by_type[t])
        jit = (rng.random(len(v)) - 0.5) * 0.35
        ax.scatter(i + jit, v, s=9, color="#9a9a94", alpha=0.7, lw=0)
        ax.plot([i - 0.25, i + 0.25], [np.median(v)] * 2, color="#2b2b29", lw=1.2)
    x0 = len(order) + 0.3
    hx = [x0 + 0.45 * j for j in range(len(hump))]
    for xx, x in zip(hx, hump):
        c = COLORS.get(x["group"], "#9a9a94")
        ax.scatter([xx - 0.08], [x["d_parents"]], s=22, color=c, marker="o", zorder=3)
        ax.scatter([xx + 0.08], [x["piS"]], s=22, facecolor="white", edgecolor=c, marker="s", lw=1, zorder=3)
    if hump:
        ax.axvline(len(order) - 0.2, color="#d0d0cc", lw=0.6)
    ax.set_xticks(list(range(len(order))) + hx)
    short_lab = {"within core": "within\ncore", "within outside core": "within\noutside",
                 "core - outside core": "core vs\noutside"}
    ax.set_xticklabels([short_lab.get(t, t.replace(" - ", " vs\n")) for t in order]
                       + [m17.short(x["species"]) for x in hump])
    for lab in ax.get_xticklabels()[len(order):]:
        lab.set_style("italic")
        lab.set_rotation(40)
        lab.set_ha("right")
    ax.set_ylabel("Divergence per 4-fold site")
    ax.set_ylim(bottom=0)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    h = [plt.Line2D([], [], ls="", marker="o", color="#9a9a94", label="pairwise between references"),
         plt.Line2D([], [], ls="", marker="o", color=COLORS["core"], label="parental divergence from PSMC\n(hump end + ancestral plateau)"),
         plt.Line2D([], [], ls="", marker="s", markerfacecolor="white", color=COLORS["core"],
                    label=r"$\pi_S$ (heterozygosity)")]
    ax.legend(handles=h, frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=7)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(a.out, f"hump_divergence.{ext}"), dpi=300)
    print(f"\n-> {a.out}/ (pairwise_4fold.tsv, hump_summary.tsv, hump_divergence.pdf/png)")


if __name__ == "__main__":
    main()
