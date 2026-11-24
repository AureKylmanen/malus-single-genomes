#!/usr/bin/env python3
"""01_dfe_sfs.py - distribution of fitness effects (DFE) of new nonsynonymous mutations from a population
sample, as in the nearly-neutral literature (site frequency spectrum of 0-fold vs 4-fold sites, gamma DFE).

Used for: Site frequency spectra and single-population DFEs (Supplementary Tables: DFE).

Why: the lineage difference in piN/piS (outside core ×1.11) would need a 1.4-2.8-fold larger long-term Ne in the
core under a constant gamma DFE (shape beta 0.3-0.1), but neutral diversity is not larger there. A Malus beta
measured from data says how large that gap really is; with a second population (outside the core) the two DFEs
can be compared directly.

Reuses the population run of 03_population_pinpis.py (no new mapping or calling):
  <workdir>/samples.tsv            roles; the 'pool' samples (optionally one --group) are the population
  <workdir>/sites/<chrom>.npz      0/4-fold sites (pin_pis.py rules)
  <workdir>/extract/<id>/<chrom>.tsv.gz   POS REF ALT DP GT per sample
Same genotype filters as 03_population_pinpis.py: INFO/DP 5..max_dp, biallelic SNP, the same ALT base in every sample. A site is used
if >= --min-called pool samples are callable (default 80%); every site is projected (hypergeometric) down to
2 x min-called chromosomes, so all sites share one sample size. Spectra are FOLDED (no outgroup needed).

Steps
  sfs   -> <workdir>/dfe[_<group>]/sfs.tsv (folded 0-fold and 4-fold spectra) and sfs_genes.npz (per gene,
           for gene bootstraps). Minutes.
  dfe   gamma DFE of deleterious mutations with fastDFE (pip install fastdfe; p_b = 0, h = 0.5, eps = 0 for folded
           data): shape b (= beta) and mean S_d = 4 Ne s, fastDFE parametric bootstrap and optional gene bootstrap
           (--gene-boot N, refits on resampled genes). Also piS (4-fold pairwise diversity from the SFS) and
           |S_d| / piS, which is proportional to the mean s if mutation rates are equal (for comparing populations).
           Prints the Ne ratio a constant DFE would need for the lineage difference (--ratio, default 1.11):
           ratio^(1/b). Shares of new mutations with |4Ne s| in 0-1, 1-10, 10-100, >100 (C1-C4, as in
           Chen, Glemin & Lascoux 2017, for placing the result in their table).  -> dfe_summary.tsv, dfe_bootstraps.tsv, plots.
Run from the working directory. Examples
  python3 scripts/08_dfe_popgen/01_dfe_sfs.py sfs --species Malus_sylvestris
  python3 scripts/08_dfe_popgen/01_dfe_sfs.py sfs --species Malus_sylvestris --group Germany
  nohup python3 scripts/08_dfe_popgen/01_dfe_sfs.py dfe --species Malus_sylvestris --gene-boot 100 \\
        > popval_sylvestris/population/dfe/dfe.log 2>&1 &
Caveat: pooled samples from structured populations (Germany + Macedonia + UK) distort the SFS; compare the
all-pool and --group Germany results. Writes files only (no display).
"""
import argparse
import csv
import gzip
import math
import os
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

MIN_DP = 5
BASECODE = {"A": 1, "C": 2, "G": 3, "T": 4}


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def epithet(sp):
    return sp.replace("Malus_", "")


def outdir(a):
    wd = a.workdir or os.path.join(f"popval_{epithet(a.species)}", "population")
    od = os.path.join(wd, "dfe" + (f"_{a.group}" if a.group else ""))
    os.makedirs(od, exist_ok=True)
    return wd, od


# ====================================================================== sfs
def hyper_table(n2, N):
    """P(j of N projected chromosomes carry ALT | k of n2 do), rows k = 0..n2."""
    from scipy.stats import hypergeom
    T = np.zeros((n2 + 1, N + 1))
    for k in range(n2 + 1):
        T[k] = hypergeom.pmf(np.arange(N + 1), n2, k, N)
    return T


def chrom_worker(task):
    chrom, npz, paths, maxdps, min_called, N = task
    d = np.load(npz)
    pos, gene, cls = d["pos"], d["gene"].astype(np.int64), d["cls"].astype(np.int64)
    n, S = len(pos), len(paths)
    G = int(gene.max()) + 1 if n else 0
    if n == 0:
        return chrom, {}, dict(sites=0, used=0, bad=0)
    index = dict(zip(pos.tolist(), range(n)))
    ac = np.full((S, n), -1, np.int8)
    code = np.zeros((S, n), np.int8)
    bad = np.zeros(n, bool)
    for s, (path, maxdp) in enumerate(zip(paths, maxdps)):
        seen = np.zeros(n, bool)
        with gzip.open(path, "rt") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 5:
                    continue
                i = index.get(int(f[0]))
                if i is None:
                    continue
                ref, alt = f[1], f[2]
                if len(ref) != 1:
                    continue
                if "," in alt:
                    if all(len(x) == 1 for x in alt.split(",")):
                        bad[i] = True
                    continue
                if alt != "." and len(alt) != 1:
                    continue
                if seen[i]:
                    bad[i] = True
                    continue
                seen[i] = True
                if f[3] == ".":
                    continue
                dp = int(float(f[3]))
                if dp < MIN_DP or dp > maxdp:
                    continue
                g = f[4].replace("|", "/").split("/")
                if len(g) != 2 or "." in g:
                    continue
                x, y = int(g[0]), int(g[1])
                if x > 1 or y > 1:
                    bad[i] = True
                    continue
                k = x + y
                if k > 0:
                    c = BASECODE.get(alt.upper())
                    if c is None:
                        continue
                    code[s, i] = c
                ac[s, i] = k
    lo = np.where(code > 0, code, 99).min(0)
    hi = code.max(0)
    bad |= (lo != 99) & (lo != hi)
    called = (ac >= 0) & ~bad[None, :]
    nc = called.sum(0)
    k = np.where(called, ac, 0).astype(np.int64).sum(0)
    use = nc >= min_called
    out = {}   # (gene, cls) -> projected spectrum (N+1)
    tables = {}
    idx = np.nonzero(use)[0]
    for i in idx:
        n2 = 2 * int(nc[i])
        T = tables.get(n2)
        if T is None:
            T = tables[n2] = hyper_table(n2, N)
        key = (int(gene[i]), int(cls[i]))
        v = out.get(key)
        if v is None:
            v = out[key] = np.zeros(N + 1)
        v += T[int(k[i])]
    return chrom, out, dict(sites=n, used=int(use.sum()), bad=int(bad.sum()))


def cmd_sfs(a):
    wd, od = outdir(a)
    sheet = os.path.join(wd, "samples.tsv")
    if not os.path.exists(sheet):
        sys.exit(f"no {sheet}: run 03_population_pinpis.py first")
    rows = read_tsv(sheet)
    pool = [r for r in rows if r["role"].strip() == "pool" and (not a.group or r["group"] == a.group)
            and r["label"] not in set(a.exclude)]
    if len(pool) < 3:
        sys.exit(f"only {len(pool)} pool samples" + (f" in group {a.group}" if a.group else ""))
    m = a.min_called or math.ceil(0.8 * len(pool))
    N = 2 * m
    sdir, xdir = os.path.join(wd, "sites"), os.path.join(wd, "extract")
    chroms = sorted(f[:-4] for f in os.listdir(sdir) if f.endswith(".npz"))
    genes = [r["gene"] for r in read_tsv(os.path.join(sdir, "genes.tsv"))]
    G = len(genes)
    for r in pool:
        for c in chroms:
            p = os.path.join(xdir, r["id"], f"{c}.tsv.gz")
            if not os.path.exists(p):
                sys.exit(f"missing {p} (03_population_pinpis.py extract not finished?)")
    print(f"{a.species}: {len(pool)} pool samples ({', '.join(r['label'] for r in pool)}); "
          f"site used if >= {m} callable; projected to {N} chromosomes")
    tasks = [(c, os.path.join(sdir, f"{c}.npz"), [os.path.join(xdir, r["id"], f"{c}.tsv.gz") for r in pool],
              [int(float(r["max_dp"])) for r in pool], m, N) for c in chroms]
    A = np.zeros((G, 2, N + 1))
    tot = defaultdict(int)
    with ProcessPoolExecutor(max_workers=min(a.cpu_jobs, len(tasks))) as ex:
        for f in as_completed([ex.submit(chrom_worker, t) for t in tasks]):
            chrom, out, cnt = f.result()
            for (g, c), v in out.items():
                A[g, c] += v
            for k_, v in cnt.items():
                tot[k_] += v
            print(f"  {chrom}: {cnt['sites']:,} sites, {cnt['used']:,} used, {cnt['bad']:,} multi-allelic", flush=True)
    np.savez_compressed(os.path.join(od, "sfs_genes.npz"), A=A, genes=np.array(genes), N=N,
                        samples=np.array([r["label"] for r in pool]))
    fold = lambda v: np.array([v[0] + v[N]] + [v[i] + v[N - i] for i in range(1, N // 2)] +  # noqa: E731
                              ([v[N // 2]] if N % 2 == 0 else []))
    s0, s4 = fold(A[:, 0].sum(0)), fold(A[:, 1].sum(0))
    with open(os.path.join(od, "sfs.tsv"), "w") as fh:
        fh.write("class\tn_chrom\t" + "\t".join(f"m{i}" for i in range(len(s0))) + "\n")
        for name, s in (("0fold", s0), ("4fold", s4)):
            fh.write(f"{name}\t{N}\t" + "\t".join(f"{x:.3f}" for x in s) + "\n")
    print(f"used {tot['used']:,} of {tot['sites']:,} 0/4-fold sites")
    for name, s in (("0-fold", s0), ("4-fold", s4)):
        print(f"  {name}: {s.sum():,.0f} sites, {s[1:].sum():,.0f} polymorphic; minor-allele classes "
              + " ".join(f"{x:,.0f}" for x in s[1:]))
    print(f"-> {od}/sfs.tsv, sfs_genes.npz")


# ====================================================================== dfe
def pi_from_folded(s, N):
    """Pairwise diversity per site from a folded SFS (index = minor allele count)."""
    w = np.array([2 * i * (N - i) / (N * (N - 1)) for i in range(len(s))])
    return float((w * s).sum() / s.sum())


def unfolded_vec(s_fold, N):
    """fastDFE wants a length-(N+1) spectrum; put folded counts in the first half (fold() is then identity)."""
    v = np.zeros(N + 1)
    v[:len(s_fold)] = s_fold
    return v


def fit(fd, s0, s4, N, nboot, seed):
    inf = fd.BaseInference(sfs_neut=fd.Spectrum(unfolded_vec(s4, N)).fold(),
                           sfs_sel=fd.Spectrum(unfolded_vec(s0, N)).fold(),
                           fixed_params={"all": {"p_b": 0, "S_b": 1, "h": 0.5, "eps": 0}},
                           do_bootstrap=nboot > 0, n_bootstraps=max(nboot, 2), parallelize=False, seed=seed,
                           include_divergence=False, n_runs=10)
    inf.run()
    return inf


def cmd_dfe(a):
    try:
        import fastdfe as fd
    except ImportError:
        sys.exit("fastdfe not installed: pip install fastdfe")
    import logging
    logging.getLogger("fastdfe").setLevel(logging.WARNING)
    _, od = outdir(a)
    z = np.load(os.path.join(od, "sfs_genes.npz"))
    A, N = z["A"], int(z["N"])

    def folded(B):
        def f(v):
            return np.array([v[0] + v[N]] + [v[i] + v[N - i] for i in range(1, N // 2)] +
                            ([v[N // 2]] if N % 2 == 0 else []))
        return f(B[:, 0].sum(0)), f(B[:, 1].sum(0))

    s0, s4 = folded(A)
    inf = fit(fd, s0, s4, N, a.boot, a.seed)
    p = inf.params_mle
    b, Sd = float(p["b"]), float(p["S_d"])
    pi4, pi0 = pi_from_folded(s4, N), pi_from_folded(s0, N)
    rows = [("b (shape beta)", b), ("S_d (mean 4Ne s)", Sd), ("piS (4-fold)", pi4), ("piN (0-fold)", pi0),
            ("piN/piS", pi0 / pi4), ("|S_d| / piS", abs(Sd) / pi4), (f"Ne ratio needed for x{a.ratio:g}", a.ratio ** (1 / b))]
    boots = []
    if a.boot > 0 and inf.bootstraps is not None:
        bs = inf.bootstraps
        boots.append(("fastDFE parametric", bs["b"].to_numpy(), bs["S_d"].to_numpy()))
    if a.gene_boot > 0:
        rng = np.random.default_rng(a.seed)
        gb, gs = [], []
        for r in range(a.gene_boot):
            w = np.bincount(rng.integers(0, A.shape[0], A.shape[0]), minlength=A.shape[0])
            g0, g4 = folded(A * w[:, None, None])
            try:
                ii = fit(fd, g0, g4, N, 0, a.seed + r + 1)
                gb.append(float(ii.params_mle["b"]))
                gs.append(float(ii.params_mle["S_d"]))
            except Exception as e:  # noqa: BLE001
                print(f"  gene bootstrap {r}: failed ({e})")
            if (r + 1) % 10 == 0:
                print(f"  gene bootstrap {r + 1}/{a.gene_boot}", flush=True)
        boots.append(("gene bootstrap", np.array(gb), np.array(gs)))
    # share of new nonsynonymous mutations per |Ns| class, as C1-C4 in Chen, Glemin & Lascoux 2017
    bins = [("C1 |S| 0-1", 3), ("C2 |S| 1-10", 2), ("C3 |S| 10-100", 1), ("C4 |S| >100", 0)]
    disc = []
    try:
        vals, errs = inf.get_discretized(intervals=np.array([-np.inf, -100, -10, -1, 0]),
                                         confidence_intervals=a.boot > 0, ci_level=0.025, point_estimate="original")
        vals = np.asarray(vals, dtype=float).ravel()
        e = None if errs is None else np.asarray(errs, dtype=float).reshape(2, -1)
        for name, k in bins:
            lo = hi = float("nan")
            if e is not None:
                lo, hi = vals[k] - e[0, k], vals[k] + e[1, k]
            disc.append((name, float(vals[k]), lo, hi))
    except Exception as ex:  # noqa: BLE001
        print(f"  (discretized DFE skipped: {ex})")
    with open(os.path.join(od, "dfe_summary.tsv"), "w") as fh:
        fh.write("quantity\testimate\tci_method\tci_low\tci_high\n")
        for name, v in rows:
            fh.write(f"{name}\t{v:.6g}\t\t\t\n")
        for name, v, lo, hi in disc:
            fh.write(f"{name}\t{v:.6g}\tfastDFE parametric\t{lo:.6g}\t{hi:.6g}\n")
        for meth, bb, ss in boots:
            if len(bb) < 2:
                continue
            for name, x in (("b (shape beta)", bb), ("S_d (mean 4Ne s)", ss),
                            (f"Ne ratio needed for x{a.ratio:g}", a.ratio ** (1 / bb))):
                lo, hi = np.nanpercentile(x, [2.5, 97.5])
                fh.write(f"{name}\t\t{meth}\t{lo:.6g}\t{hi:.6g}\n")
    with open(os.path.join(od, "dfe_bootstraps.tsv"), "w") as fh:
        fh.write("method\tb\tS_d\n")
        for meth, bb, ss in boots:
            for x, y in zip(bb, ss):
                fh.write(f"{meth}\t{x:.6g}\t{y:.6g}\n")
    print(f"\n{a.species}{' (' + a.group + ')' if a.group else ''}: n = {N} chromosomes")
    for name, v in rows:
        print(f"  {name:32s} {v:.4g}")
    for meth, bb, ss in boots:
        if len(bb) >= 2:
            lo, hi = np.nanpercentile(bb, [2.5, 97.5])
            nlo, nhi = a.ratio ** (1 / hi), a.ratio ** (1 / lo)
            print(f"  b 95% CI ({meth}): {lo:.3f}-{hi:.3f} -> Ne ratio needed {nlo:.2f}-{nhi:.2f}")
    for name, v, lo, hi in disc:
        print(f"  {name:32s} {v:.3f}" + (f" ({lo:.3f}-{hi:.3f})" if lo == lo else ""))
    print("  observed long-term Ne ratio core/outside (PSMC harmonic mean, non-hybrid core): ~0.96")
    for meth_name, fn in (("sfs_fit", "plot_sfs_comparison"), ("dfe", "plot_discretized")):
        try:
            getattr(inf, fn)(file=os.path.join(od, f"{meth_name}.png"), show=False)
        except Exception as e:  # noqa: BLE001
            print(f"  (plot {meth_name} skipped: {e})")
    print(f"-> {od}/dfe_summary.tsv, dfe_bootstraps.tsv, sfs_fit.png, dfe.png")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["sfs", "dfe"])
    ap.add_argument("--species", default="Malus_sylvestris")
    ap.add_argument("--workdir", help="28 workdir (default popval_<epithet>/population)")
    ap.add_argument("--group", help="use only pool samples of this group (e.g. Germany)")
    ap.add_argument("--exclude", nargs="*", default=[], help="sample labels to leave out")
    ap.add_argument("--min-called", type=int, help="pool samples callable per site (default 80%%); sets projection")
    ap.add_argument("--cpu-jobs", type=int, default=8)
    ap.add_argument("--boot", type=int, default=100, help="fastDFE parametric bootstraps")
    ap.add_argument("--gene-boot", type=int, default=0, help="gene bootstrap refits (slower, more honest)")
    ap.add_argument("--ratio", type=float, default=1.11, help="outside/core piN/piS ratio to translate")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    {"sfs": cmd_sfs, "dfe": cmd_dfe}[a.step](a)


if __name__ == "__main__":
    main()
