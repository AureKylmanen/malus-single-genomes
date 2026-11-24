#!/usr/bin/env python3
"""02_dfe_compare.py - compare the DFE of a core-clade population (M. sylvestris) with an outside-core
population (M. ioensis, clade VII).

Used for: Pairwise DFE comparisons and predicted piN/piS ratios (Fig. 5; Supplementary Table: DFE).

Question: is the lineage difference in piN/piS (outside core x1.11) a difference in long-term Ne under a shared
DFE, or a difference in the DFE itself?

Predictions (gamma DFE of deleterious mutations, shape b, mean S_d = 4 Ne s):
  shared DFE, Ne differs  -> same b; the piN/piS ratio between the two populations is (pi4_core/pi4_out)^b
                             (S_d and pi4 both scale with Ne, so |S_d|/pi4 = s/mu would also be equal - but S_d is
                             weakly identified at n = 12: in the self-test a truly shared DFE gave s/mu ratio 0.65,
                             CI 0.48-0.82. Report |S_d|/pi4 as descriptive only, never as a test).
  DFE differs             -> b and/or s/mu differ; more effectively neutral new mutations (|S| < 1, C1) outside.
(|S_d|/pi4 assumes equal mutation rates; the relative-rate test gave a x1.15 faster synonymous rate in the core,
 which by itself LOWERS core s/mu by ~13% - state it next to the result.)

Input: the 01_dfe_sfs.py 'sfs' output of each population (<dir>/sfs_genes.npz = per-gene unfolded projected
spectra, 0-fold and 4-fold). If the two were projected to different sample sizes, the larger is projected down
(hypergeometric) so both share one n.

Steps (one command):
  1. marginal gamma fits (fastDFE, as in 01_dfe_sfs.py: p_b 0, h 0.5, eps 0, folded, no divergence)
  2. joint fits: (a) b shared, S_d free; (b) b and S_d shared. fastDFE likelihood-ratio tests against the
     marginal fits (fastDFE notes that joint optimisation can inflate the statistic -> p slightly too small).
  Decision rests on (i) the LRT for a shared b plus the bootstrap CI of delta b, and (ii) observed vs predicted
  piN/piS ratio (prediction from the pi4 ratio under the core b).
  3. gene bootstrap (--gene-boot N, genes resampled independently in each population, marginals refitted):
     95% CIs of b in each, delta b, (|S_d|/pi4)_core / (|S_d|/pi4)_out, C1 outside/core, observed piN/piS
     ratio out/core and the ratio a shared DFE predicts from the pi4 ratio.
Outputs (--out, default dfe_compare/): compare_summary.tsv, compare_boot.tsv, dfe_compare.png/.pdf (discretised
DFE C1-C4 per population with bootstrap CIs), log on screen.

Run from the working directory, after 01_dfe_sfs.py sfs for both populations:
  nohup python3 scripts/08_dfe_popgen/02_dfe_compare.py --gene-boot 100 > dfe_compare.log 2>&1 &
  python3 scripts/08_dfe_popgen/02_dfe_compare.py --test      # self-test on simulated spectra (minutes)
Needs fastdfe (tested with 1.5.0), scipy, numpy, matplotlib. Writes files only (no display).
"""
import argparse
import csv
import logging
import math
import os
import sys
import time

import numpy as np

FIXED = {"p_b": 0, "S_b": 1, "h": 0.5, "eps": 0}
C_EDGES = np.array([-np.inf, -100, -10, -1, 0])   # discretised classes, returned most deleterious first
C_NAMES = ["C1 |S| 0-1", "C2 |S| 1-10", "C3 |S| 10-100", "C4 |S| >100"]


# ====================================================================== spectra
def project(A, N, M):
    """Per-gene unfolded spectra (G, 2, N+1) projected down to M chromosomes."""
    if M == N:
        return A
    from scipy.stats import hypergeom
    T = np.array([hypergeom.pmf(np.arange(M + 1), N, k, M) for k in range(N + 1)])  # (N+1, M+1)
    return A @ T


def fold(v, N):
    return np.array([v[0] + v[N]] + [v[i] + v[N - i] for i in range(1, N // 2)] + ([v[N // 2]] if N % 2 == 0 else []))


def folded_totals(A, N, w=None):
    B = A if w is None else A * w[:, None, None]
    return fold(B[:, 0].sum(0), N), fold(B[:, 1].sum(0), N)   # 0-fold, 4-fold


def pi_folded(s, N):
    w = np.array([2 * i * (N - i) / (N * (N - 1)) for i in range(len(s))])
    return float((w * s).sum() / s.sum())


def spectrum(fd, s_fold, N):
    v = np.zeros(N + 1)
    v[:len(s_fold)] = s_fold
    return fd.Spectrum(v).fold()


# ====================================================================== fits
def fit_marginal(fd, s0, s4, N, seed, n_runs):
    inf = fd.BaseInference(sfs_neut=spectrum(fd, s4, N), sfs_sel=spectrum(fd, s0, N),
                           fixed_params={"all": dict(FIXED)}, do_bootstrap=False, parallelize=False, seed=seed,
                           include_divergence=False, n_runs=n_runs)
    inf.run()
    p = inf.params_mle
    c = discretised(inf)
    return dict(b=float(p["b"]), S_d=float(p["S_d"]), ll=float(inf.likelihood), C=c)


def discretised(inf):
    try:
        vals, _ = inf.get_discretized(intervals=C_EDGES, confidence_intervals=False, point_estimate="original")
        v = np.asarray(vals, float).ravel()
        return [float(v[3]), float(v[2]), float(v[1]), float(v[0])]   # C1..C4
    except Exception:  # noqa: BLE001
        return [float("nan")] * 4


def fit_joint(fd, spec, N, shared, seed, n_runs):
    """spec: {type: (s0, s4)}; shared: list of parameter names shared between types."""
    neut = fd.Spectra.from_spectra({t: spectrum(fd, s4, N) for t, (s0, s4) in spec.items()})
    sel = fd.Spectra.from_spectra({t: spectrum(fd, s0, N) for t, (s0, s4) in spec.items()})
    inf = fd.JointInference(sfs_neut=neut, sfs_sel=sel, include_divergence=False,
                            fixed_params={"all": dict(FIXED)},
                            shared_params=[fd.SharedParams(params=shared, types="all")],
                            do_bootstrap=False, parallelize=False, seed=seed, n_runs=n_runs)
    inf.run()
    p_lrt = float(inf.perform_lrt_shared())
    pars = {}
    for t, sub in inf.get_inferences().items():
        if not t.startswith("joint.") or t == "joint.all":
            continue
        pars[t.split(".", 1)[1]] = dict(b=float(sub.params_mle["b"]), S_d=float(sub.params_mle["S_d"]))
    return dict(p=p_lrt, ll=float(inf.likelihood), params=pars)


def summarise(m, s0, s4, N):
    pi4, pi0 = pi_folded(s4, N), pi_folded(s0, N)
    m = dict(m)
    m.update(pi4=pi4, pi0=pi0, w=pi0 / pi4, sd_pi=abs(m["S_d"]) / pi4)
    return m


def contrasts(mc, mo):
    """Core (c) vs outside (o) quantities that separate the two explanations."""
    return dict(
        delta_b=mo["b"] - mc["b"],
        sdpi_ratio=mc["sd_pi"] / mo["sd_pi"],                 # 1 under a shared DFE (equal mu)
        C1_ratio=mo["C"][0] / mc["C"][0],                     # > 1 if outside has more nearly neutral mutations
        w_ratio_obs=mo["w"] / mc["w"],                        # observed piN/piS out/core in these populations
        w_ratio_ne=(mc["pi4"] / mo["pi4"]) ** mc["b"],        # predicted from pi4 alone, shared DFE (core b)
        pi4_ratio=mc["pi4"] / mo["pi4"],
    )


# ====================================================================== main analysis
def load(d):
    f = os.path.join(d, "sfs_genes.npz")
    if not os.path.exists(f):
        sys.exit(f"no {f}: run 01_dfe_sfs.py sfs for this population first")
    z = np.load(f)
    samples = [str(x) for x in z["samples"]] if "samples" in z else []
    genes = [str(x) for x in z["genes"]] if "genes" in z else []
    return z["A"], int(z["N"]), samples, genes


def sanitize(x):
    """as 03_gene_sets.py: gene- prefix dropped, other characters -> _"""
    import re
    return re.sub(r"[^A-Za-z0-9_.-]", "_", x.replace("gene-", ""))


def shared_orthogroups(path, sp_core, sp_out, require, genes_c, genes_o):
    """Orthogroups single-copy in sp_core and sp_out (and in every species of `require`, if given), with both genes
    present in the per-gene spectra. Returns index arrays into genes_c and genes_o, in the same orthogroup order."""
    ic = {sanitize(g): i for i, g in enumerate(genes_c)}
    io = {sanitize(g): i for i, g in enumerate(genes_o)}
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")

        def col(sp):
            hits = [i for i, h in enumerate(header) if h == sp or h.split(".")[0] == sp]
            if len(hits) != 1:
                sys.exit(f"no unique column for {sp} in {path}")
            return hits[0]
        cc, co = col(sp_core), col(sp_out)
        req = [col(sp) for sp in require]
        xc, xo, n_sc = [], [], 0
        for line in fh:
            c = line.rstrip("\n").split("\t")

            def cell(i):
                v = c[i].strip() if i < len(c) else ""
                return [sanitize(x.strip()) for x in v.split(",") if x.strip()]
            gc, go = cell(cc), cell(co)
            if len(gc) != 1 or len(go) != 1 or any(len(cell(i)) != 1 for i in req):
                continue
            n_sc += 1
            if gc[0] in ic and go[0] in io:
                xc.append(ic[gc[0]])
                xo.append(io[go[0]])
    print(f"orthogroups single-copy in {sp_core} and {sp_out}" + (f" and {len(require)} other species" if require else "")
          + f": {n_sc:,}; with both genes in the spectra: {len(xc):,}")
    if len(xc) < 200:
        sys.exit("too few shared genes - check gene IDs (sanitised as in 03_gene_sets.py) against Orthogroups.tsv")
    return np.array(xc), np.array(xo)


def ci(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return (float("nan"), float("nan")) if len(x) < 2 else tuple(np.percentile(x, [2.5, 97.5]))


def analyse(fd, Ac, Ao, N, labels, gene_boot, seed, n_runs, out):
    lc, lo = labels
    say = lambda m: print(f"[{time.strftime('%H:%M:%S')}] {m}", flush=True)  # noqa: E731
    sc, so = folded_totals(Ac, N), folded_totals(Ao, N)
    say(f"n = {N} chromosomes; {lc}: {sc[1].sum():,.0f} 4-fold / {sc[0].sum():,.0f} 0-fold sites; "
        f"{lo}: {so[1].sum():,.0f} / {so[0].sum():,.0f}")
    say("marginal fits")
    mc = summarise(fit_marginal(fd, *sc, N, seed, n_runs), *sc, N)
    mo = summarise(fit_marginal(fd, *so, N, seed, n_runs), *so, N)
    con = contrasts(mc, mo)
    say("joint fit: b shared")
    jb = fit_joint(fd, {"core": sc, "outside": so}, N, ["b"], seed, n_runs)   # fastDFE type names: no dots
    say("joint fit: b and S_d shared")
    jall = fit_joint(fd, {"core": sc, "outside": so}, N, ["b", "S_d"], seed, n_runs)

    boots = []
    if gene_boot > 0:
        rng = np.random.default_rng(seed)
        for r in range(gene_boot):
            wc = np.bincount(rng.integers(0, Ac.shape[0], Ac.shape[0]), minlength=Ac.shape[0]).astype(float)
            wo = np.bincount(rng.integers(0, Ao.shape[0], Ao.shape[0]), minlength=Ao.shape[0]).astype(float)
            bc, bo = folded_totals(Ac, N, wc), folded_totals(Ao, N, wo)
            try:
                rc = summarise(fit_marginal(fd, *bc, N, seed + r + 1, max(3, n_runs // 2)), *bc, N)
                ro = summarise(fit_marginal(fd, *bo, N, seed + r + 1, max(3, n_runs // 2)), *bo, N)
            except Exception as e:  # noqa: BLE001
                print(f"  bootstrap {r}: failed ({e})")
                continue
            boots.append(dict(rep=r, b_core=rc["b"], b_out=ro["b"], Sd_core=rc["S_d"], Sd_out=ro["S_d"],
                              C1_core=rc["C"][0], C1_out=ro["C"][0], C4_core=rc["C"][3], C4_out=ro["C"][3],
                              C2_core=rc["C"][1], C2_out=ro["C"][1], C3_core=rc["C"][2], C3_out=ro["C"][2],
                              **contrasts(rc, ro)))
            if (r + 1) % 10 == 0:
                say(f"  gene bootstrap {r + 1}/{gene_boot}")

    os.makedirs(out, exist_ok=True)
    rows = []

    def add(q, v, key=None):
        lo_, hi_ = ci([b[key] for b in boots]) if key and boots else (float("nan"), float("nan"))
        rows.append(dict(quantity=q, estimate=f"{v:.6g}", ci_low=f"{lo_:.6g}", ci_high=f"{hi_:.6g}"))

    for lab, m, k in ((lc, mc, "core"), (lo, mo, "out")):
        add(f"{lab}: b (shape)", m["b"], f"b_{k}")
        add(f"{lab}: S_d (4Ne s)", m["S_d"], f"Sd_{k}")
        add(f"{lab}: pi4", m["pi4"])
        add(f"{lab}: piN/piS (pi0/pi4)", m["w"])
        add(f"{lab}: |S_d|/pi4 (s/mu)", m["sd_pi"])
        for i, nm in enumerate(C_NAMES):
            add(f"{lab}: {nm}", m["C"][i], f"C{i + 1}_{k}")
    add("delta b (outside - core)", con["delta_b"], "delta_b")
    add("(|S_d|/pi4) core / outside  [descriptive: S_d weakly identified]", con["sdpi_ratio"], "sdpi_ratio")
    add("C1 outside / core", con["C1_ratio"], "C1_ratio")
    add("pi4 core / outside", con["pi4_ratio"], "pi4_ratio")
    add("piN/piS outside / core, observed", con["w_ratio_obs"], "w_ratio_obs")
    add("piN/piS outside / core, predicted by pi4 under shared DFE", con["w_ratio_ne"], "w_ratio_ne")
    add("LRT p: b shared vs separate", jb["p"])
    add("LRT p: b and S_d shared vs separate", jall["p"])
    for t, p in jb["params"].items():
        name = {"core": lc, "outside": lo}.get(t, t)
        add(f"joint (b shared): {name} b", p["b"])
        add(f"joint (b shared): {name} S_d", p["S_d"])
    with open(os.path.join(out, "compare_summary.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["quantity", "estimate", "ci_low", "ci_high"], delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    if boots:
        with open(os.path.join(out, "compare_boot.tsv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(boots[0]), delimiter="\t")
            w.writeheader()
            w.writerows(boots)
    print(f"\n{'quantity':62s} {'estimate':>10s}  95% CI (gene bootstrap)")
    for r in rows:
        c = "" if r["ci_low"] == "nan" else f"{float(r['ci_low']):.4g} - {float(r['ci_high']):.4g}"
        print(f"{r['quantity']:62s} {float(r['estimate']):>10.4g}  {c}")
    plot(mc, mo, boots, labels, os.path.join(out, "dfe_compare"))
    print(f"-> {out}/compare_summary.tsv" + (", compare_boot.tsv" if boots else "") + ", dfe_compare.png/.pdf")
    return mc, mo, con, jb, jall, boots


def plot(mc, mo, boots, labels, stem):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6, 3.6))
    x = np.arange(4)
    for k, (m, key, lab, col, dx) in enumerate(((mc, "core", labels[0], "#335d3b", -0.18),
                                               (mo, "out", labels[1], "#c2585a", 0.18))):
        y = np.array(m["C"])
        err = None
        if boots:
            lo = np.array([ci([b[f"C{i + 1}_{key}"] for b in boots])[0] for i in range(4)])
            hi = np.array([ci([b[f"C{i + 1}_{key}"] for b in boots])[1] for i in range(4)])
            err = [y - lo, hi - y]
        ax.bar(x + dx, y, width=0.36, color=col, label=lab, yerr=err, capsize=2, error_kw=dict(lw=0.8))
    ax.set_xticks(x)
    ax.set_xticklabels(["0-1", "1-10", "10-100", ">100"])
    ax.set_xlabel("|4N$_e$s| of new nonsynonymous mutations")
    ax.set_ylabel("proportion")
    ax.legend(frameon=False, fontsize=8)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(stem + ".png", dpi=200)
    fig.savefig(stem + ".pdf")
    plt.close(fig)


# ====================================================================== self-test
def simulate_genes(fd, N, n_sites, theta, b, S_d, G, rng):
    """Per-gene unfolded spectra (G, 2, N+1) from expected neutral and selected spectra (Poisson per gene)."""
    neut = np.zeros(N + 1)
    neut[1:N] = n_sites * theta / np.arange(1, N)
    neut[0] = n_sites - neut[1:N].sum()
    sim = fd.Simulation(sfs_neut=fd.Spectrum(neut), params=dict(FIXED, b=b, S_d=S_d), parallelize=False)
    sel = np.asarray(sim.run().data, float)          # same number of sites, selected class
    sel = sel * (2.4 * n_sites / sel.sum())           # 0-fold sites ~2.4x 4-fold, as in Malus
    wts = rng.gamma(2.0, 0.5, G)
    wts /= wts.sum()
    A = np.zeros((G, 2, N + 1))
    for c, e in ((0, sel), (1, neut)):
        A[:, c, 1:N] = rng.poisson(np.outer(wts, e[1:N]))
        A[:, c, 0] = np.outer(wts, e[0])[:, 0]       # monomorphic counts (large) without noise
    return A


def self_test(fd, gene_boot):
    rng = np.random.default_rng(7)
    N, G, n4 = 12, 3000, 5.7e6
    print("== scenario 1: shared DFE (b 0.15), core Ne 2x outside (S_d and theta both x2) ==")
    Ac = simulate_genes(fd, N, n4, 0.0072, 0.15, -1300, G, rng)
    Ao = simulate_genes(fd, N, n4, 0.0036, 0.15, -650, G, rng)
    r1 = analyse(fd, Ac, Ao, N, ("core", "outside"), gene_boot, 1, 5, "dfe_compare_test/shared")
    print("\n== scenario 2: equal Ne (theta), outside DFE shape differs (b 0.25 vs 0.15, same S_d) ==")
    Ao2 = simulate_genes(fd, N, n4, 0.0072, 0.25, -1300, G, rng)
    r2 = analyse(fd, Ac, Ao2, N, ("core", "outside"), gene_boot, 1, 5, "dfe_compare_test/differs")
    print("\n== self-test verdicts ==")
    for name, r, want_diff in (("shared DFE", r1, False), ("DFE differs", r2, True)):
        mc, mo, con, jb, jall, boots = r
        lo, hi = ci([b["delta_b"] for b in boots]) if boots else (float("nan"), float("nan"))
        print(f"  {name:12s} b core {mc['b']:.3f} out {mo['b']:.3f}; delta b CI {lo:.3f}-{hi:.3f}; "
              f"LRT b shared p {jb['p']:.3g}; s/mu ratio {con['sdpi_ratio']:.2f}; "
              f"piN/piS ratio obs {con['w_ratio_obs']:.3f} vs shared-DFE prediction {con['w_ratio_ne']:.3f} "
              f"(expect {'a difference' if want_diff else 'no difference'})")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--core", default="popval_sylvestris/population/dfe", help="01_dfe_sfs.py sfs output of the core population")
    ap.add_argument("--outside", default="popval_ioensis/population/dfe", help="01_dfe_sfs.py sfs output of the outside population")
    ap.add_argument("--labels", nargs=2, default=["M. sylvestris (core)", "M. ioensis (clade VII)"])
    ap.add_argument("--n", type=int, help="common sample size (chromosomes); default the smaller of the two")
    ap.add_argument("--gene-boot", type=int, default=100)
    ap.add_argument("--n-runs", type=int, default=10, help="optimiser starts per fit")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", default="dfe_compare")
    ap.add_argument("--test", action="store_true", help="self-test on simulated spectra")
    ap.add_argument("--orthogroups", help="OrthoFinder Orthogroups.tsv: restrict both populations to orthogroups that "
                                          "are single-copy in both species (same genes, like the main analysis)")
    ap.add_argument("--species", nargs=2, default=["Malus_sylvestris", "Malus_ioensis"],
                    help="Orthogroups.tsv column names of the core and outside species")
    ap.add_argument("--require-all", action="store_true",
                    help="with --orthogroups: also single-copy in every include = yes species of --table (= og_shared)")
    ap.add_argument("--table", default="species_table.tsv")
    a = ap.parse_args()
    try:
        import fastdfe as fd
    except ImportError:
        sys.exit("fastdfe not installed: pip install fastdfe")
    logging.getLogger("fastdfe").setLevel(logging.ERROR)
    if a.test:
        return self_test(fd, min(a.gene_boot, 20))
    Ac, Nc, sc, gc = load(a.core)
    Ao, No, so, go = load(a.outside)
    if a.orthogroups:
        req = []
        if a.require_all:
            import csv as _csv
            with open(a.table) as fh:
                req = [r["species"] for r in _csv.DictReader(fh, delimiter="\t")
                       if r["include"].strip().lower() == "yes" and r["species"].startswith("Malus_")
                       and r["species"] not in a.species]
        xc, xo = shared_orthogroups(a.orthogroups, a.species[0], a.species[1], req, gc, go)
        Ac, Ao = Ac[xc], Ao[xo]
    N = a.n or min(Nc, No)
    if N > min(Nc, No) or N % 2:
        sys.exit(f"--n must be even and <= {min(Nc, No)}")
    print(f"core {a.core}: n {Nc} ({', '.join(sc)}); outside {a.outside}: n {No} ({', '.join(so)}); common n {N}")
    analyse(fd, project(Ac, Nc, N), project(Ao, No, N), N, tuple(a.labels), a.gene_boot, a.seed, a.n_runs, a.out)
    print("\nReading: b shared (LRT p > 0.05, delta-b CI spans 0) AND the observed piN/piS ratio matches the "
          "pi4-based prediction -> the difference between these two populations is consistent with Ne under one DFE. "
          "A clear delta b, or an observed ratio far from the prediction -> the DFE differs. |S_d|/pi4 is "
          "descriptive only (S_d weakly identified at this n; self-test bias ~0.65 for a true 1). The LRT can be "
          "slightly liberal (fastDFE note on joint optimisation; self-test shared case p 0.08).")


if __name__ == "__main__":
    main()
