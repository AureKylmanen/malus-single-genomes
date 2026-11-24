#!/usr/bin/env python3
"""pgls_depth.py - does sequencing depth explain the lineage difference in piN/piS?

Used for: Supplementary Table (lineage): sequencing depth as covariate.

Why: depth ranges from ~15x to ~190x, and the M. sylvestris population run showed that depth alone moves
piN/piS by ~0.009 (same tree at 16x vs 186x). If depth differed systematically between core and outside-core
species, part of the lineage effect could be technical. This adds log10(mean depth) as a covariate to the PGLS
of pgls.py (same tree, rooting, grouping and GLS/lambda code, imported from pgls.py).

Models (y = log10 piN/piS), each OLS and Pagel's lambda:
  depth           y ~ log10 depth
  lineage         y ~ lineage                     (= 14, for comparison)
  lineage+depth   y ~ lineage + log10 depth
  full            y ~ lineage + log10 piS + log10 depth
Reported: lineage effect as a ratio (x outside/core) with p, depth slope with p; plus mean depth per group.
Inputs (Run from the working directory): species_table.tsv (include = yes), het_only_summary.tsv (species, mean_dp;
01_het_only_vcf.sh), selection/v2/pinpis_all_species.tsv (set all), selection/v2/pinpis_busco_subsets.tsv (other sets),
tree/concat.treefile rooted on Pyrus_betulifolia.
Output: selection/v2/pgls_depth.tsv + printed table. Seconds.
Usage: python3 scripts/05_lineage/pgls_depth.py [--sets all og_shared og_shared_len busco_shared]
"""
import argparse
import csv
import importlib.util
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def load14():
    p = os.path.join(HERE, "pgls.py")
    if not os.path.exists(p):
        sys.exit(f"{p} not found (44 uses its tree and GLS code)")
    spec = importlib.util.spec_from_file_location("pgls14", p)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", default="species_table.tsv")
    ap.add_argument("--depth", default="het_only_summary.tsv", help="TSV with species and mean_dp (01_het_only_vcf.sh)")
    ap.add_argument("--depth-col", default="mean_dp")
    ap.add_argument("--pinpis", default="selection/v2/pinpis_all_species.tsv")
    ap.add_argument("--subsets", default="selection/v2/pinpis_busco_subsets.tsv")
    ap.add_argument("--tree", default="tree/concat.treefile")
    ap.add_argument("--outgroup", default="Pyrus_betulifolia")
    ap.add_argument("--core", default="Malus_domestica,Malus_baccata")
    ap.add_argument("--sets", nargs="+", default=["all", "og_shared", "og_shared_len", "busco_shared"])
    ap.add_argument("--out", default="selection/v2/pgls_depth.tsv")
    a = ap.parse_args()
    P = load14()

    incl = {r["species"] for r in read_tsv(a.table) if r["include"].strip().lower() == "yes"
            and r["species"].startswith("Malus_")}
    drows = read_tsv(a.depth)
    if drows and a.depth_col not in drows[0]:
        sys.exit(f"no column {a.depth_col} in {a.depth}; columns: {', '.join(drows[0])}")
    dp = {}
    for r in drows:
        try:
            dp[r["species"]] = float(r[a.depth_col])
        except (KeyError, ValueError):
            pass
    sub = {}
    if os.path.exists(a.subsets):
        for r in read_tsv(a.subsets):
            sub.setdefault(r["gene_set"], {})[r["species"]] = r
    base = {r["species"]: r for r in read_tsv(a.pinpis)}

    out_rows = []
    print(f"{'set':14s} {'model':14s} {'lineage x (p)':>20s} {'depth slope (p)':>20s} {'piS slope (p)':>18s} {'lambda':>6s}")
    for gs in a.sets:
        src = base if gs == "all" else sub.get(gs, {})
        names = sorted(sp for sp in incl if sp in src and sp in dp)
        miss = sorted(sp for sp in incl if sp not in dp)
        if miss:
            print(f"NOTE {gs}: no depth for {', '.join(miss)} (left out)")
        if len(names) < 6:
            print(f"skip {gs}: {len(names)} species")
            continue
        w = np.array([float(src[s]["piN_piS"]) for s in names])
        ps = np.array([float(src[s]["piS"]) for s in names])
        d = np.array([dp[s] for s in names])
        tree, _ = P.load_tree(a.tree, set(names), [a.outgroup])
        core_sp = [c for c in a.core.split(",") if c in names]
        core = {t.name for t in tree.common_ancestor(*core_sp).get_terminals()}
        deep = np.array([s not in core for s in names], dtype=float)
        V = P.bm_vcv(tree, names)
        V = V / V.max()
        y, lx, ld = np.log10(w), np.log10(ps), np.log10(d)
        one = np.ones_like(y)
        if gs == a.sets[0]:
            gm = lambda v: math.exp(np.mean(np.log(v)))  # noqa: E731
            print(f"  mean depth (geometric): core {gm(d[deep == 0]):.0f}x (n {int((deep == 0).sum())}), "
                  f"outside {gm(d[deep == 1]):.0f}x (n {int(deep.sum())}); "
                  f"range {d.min():.0f}-{d.max():.0f}x")
        specs = [("depth", np.column_stack([one, ld]), {"depth": 1}),
                 ("lineage", np.column_stack([one, deep]), {"lineage": 1}),
                 ("lineage+depth", np.column_stack([one, deep, ld]), {"lineage": 1, "depth": 2}),
                 ("full", np.column_stack([one, deep, lx, ld]), {"lineage": 1, "piS": 2, "depth": 3})]
        for name, X, terms in specs:
            for fit_name, m in (("OLS", P.gls(y, X, np.eye(len(y)))), ("lambda", P.fit_lambda(y, X, V))):
                row = dict(gene_set=gs, model=name, fit=fit_name, n=len(y), lam=m.get("lambda", 0.0))
                for t, j in terms.items():
                    row[f"{t}_est"], row[f"{t}_se"], row[f"{t}_p"] = m["beta"][j], m["se"][j], m["p"][j]
                out_rows.append(row)
                if fit_name == "lambda":
                    lin = (f"x{10 ** row['lineage_est']:.3f} ({row['lineage_p']:.2g})" if "lineage" in terms else "")
                    dep = (f"{row['depth_est']:+.3f} ({row['depth_p']:.2g})" if "depth" in terms else "")
                    pis = (f"{row['piS_est']:+.3f} ({row['piS_p']:.2g})" if "piS" in terms else "")
                    print(f"{gs:14s} {name:14s} {lin:>20s} {dep:>20s} {pis:>18s} {row['lam']:6.2f}")
    cols = ["gene_set", "model", "fit", "n", "lam"] + [f"{t}_{k}" for t in ("lineage", "piS", "depth")
                                                       for k in ("est", "se", "p")]
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    with open(a.out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in out_rows:
            fh.write("\t".join("" if r.get(c) is None else (f"{r[c]:.5g}" if isinstance(r.get(c), float) else str(r.get(c, "")))
                               for c in cols) + "\n")
    print(f"\ndepth slope = change in log10 piN/piS per 10-fold depth; lineage x = outside/core at equal depth (and piS)")
    print(f"-> {a.out}")


if __name__ == "__main__":
    main()
