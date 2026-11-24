#!/usr/bin/env python3
"""04_relative_rates.py - relative rate of synonymous substitution in the core clade and outside it, with clade VII
as the reference.

Used for: relative-rate test (Supplementary methods; Supplementary Table: required Ne, "synonymous distance to
clade VII").

Clade VII is sister to all other Malus, so the path from a clade VII species to a core species and the path to a
species of another outside-core lineage span the same time since their common ancestor. A larger 4-fold distance to
the core species therefore means a faster synonymous substitution rate per unit time on the core side.

For each clade VII reference (default M. doumeri and M. ioensis; M. coronaria if present) and pooled over them,
the geometric mean Jukes-Cantor 4-fold distance (d_JC) is computed to
  core_low      low-heterozygosity core genomes (sylvestris, domestica, baccata)
  core_hybrid   uniformly heterozygous and mosaic core genomes (floribunda, melliana, prunifolia, spectabilis,
                micromalus); kept apart because distances between single-haplotype assemblies include
                within-species polymorphism, which is large in these genomes
  fusca_kom     M. fusca and M. komarovii
  clade_VI      M. honanensis, M. ombrophila, M. yunnanensis
and the ratios of the core groups to the other outside-core lineages (each, and both pooled).

Input:  pairwise_4fold.tsv from 03_pairwise_divergence.py (columns sp1, sp2, d_JC; default selection/v2/hump/).
Output: printed table; --out TSV with one row per reference (and 'pooled').
Usage (from the working directory):
  python3 scripts/07_ne_and_rates/04_relative_rates.py
  python3 scripts/07_ne_and_rates/04_relative_rates.py --pairwise selection/v2/hump/pairwise_4fold.tsv --out selection/v2/relative_rates.tsv
"""
import argparse
import csv
import math
import os
import sys

GROUPS = {
    "core_low": ["sylvestris", "domestica", "baccata"],
    "core_hybrid": ["floribunda", "melliana", "prunifolia", "spectabilis", "micromalus"],
    "fusca_kom": ["fusca", "komarovii"],
    "clade_VI": ["honanensis", "ombrophila", "yunnanensis"],
}
CLADE_VII = ["doumeri", "ioensis", "coronaria"]


def short(sp):
    return sp.split("_", 1)[1] if sp.startswith(("Malus_", "Pyrus_")) else sp


def gmean(xs):
    return math.exp(sum(math.log(x) for x in xs) / len(xs)) if xs else float("nan")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pairwise", default="selection/v2/hump/pairwise_4fold.tsv")
    ap.add_argument("--refs", nargs="+", default=CLADE_VII, help="clade VII species used as references")
    ap.add_argument("--out", help="TSV output (optional)")
    a = ap.parse_args()
    if not os.path.exists(a.pairwise):
        sys.exit(f"no {a.pairwise} (run 03_pairwise_divergence.py)")
    d = {}
    with open(a.pairwise) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            try:
                v = float(r["d_JC"])
            except (KeyError, ValueError):
                continue
            if v > 0:
                x, y = short(r["sp1"]), short(r["sp2"])
                d[(x, y)] = d[(y, x)] = v
    present = {s for pair in d for s in pair}
    refs = [s for s in a.refs if s in present]
    if not refs:
        sys.exit(f"none of {a.refs} in {a.pairwise}")
    missing = [s for s in a.refs if s not in present]
    if missing:
        print(f"NOTE not in {a.pairwise}: {', '.join(missing)}")

    def dists(ref_list, group):
        return [d[(r, s)] for r in ref_list for s in GROUPS[group] if (r, s) in d]

    rows = []
    for label, rl in [(r, [r]) for r in refs] + [("pooled", refs)]:
        g = {k: dists(rl, k) for k in GROUPS}
        other = g["fusca_kom"] + g["clade_VI"]
        row = dict(reference=label)
        for k, xs in g.items():
            row[f"d_{k}"] = gmean(xs)
            row[f"n_{k}"] = len(xs)
        for core in ("core_low", "core_hybrid"):
            row[f"{core}/fusca_kom"] = row[f"d_{core}"] / row["d_fusca_kom"]
            row[f"{core}/clade_VI"] = row[f"d_{core}"] / row["d_clade_VI"]
            row[f"{core}/other_outside"] = row[f"d_{core}"] / gmean(other)
        rows.append(row)

    print(f"{'reference':10s} {'core_low':>9s} {'core_hyb':>9s} {'fusca_kom':>9s} {'clade_VI':>9s}"
          f" {'low/other':>10s} {'hyb/other':>10s}")
    for r in rows:
        print(f"{r['reference']:10s} {r['d_core_low']:9.4f} {r['d_core_hybrid']:9.4f} {r['d_fusca_kom']:9.4f}"
              f" {r['d_clade_VI']:9.4f} {r['core_low/other_outside']:10.3f} {r['core_hybrid/other_outside']:10.3f}")
    print("geometric mean d_JC at 4-fold sites; ratios > 1: longer synonymous distance (faster rate) on the core side")
    if a.out:
        with open(a.out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            for r in rows:
                w.writerow({k: (f"{v:.5g}" if isinstance(v, float) else v) for k, v in r.items()})
        print(f"-> {a.out}")


if __name__ == "__main__":
    main()
