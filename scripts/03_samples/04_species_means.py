#!/usr/bin/env python3
"""
04_species_means.py - species values of piS and piN/piS as the MEAN OVER INDEPENDENT INDIVIDUALS
(the original sample + independent replicate individuals from 01_second_individuals.py), on the same gene sets as 03_gene_sets.py.

Used for: Supplementary Table (lineage): species means over independent individuals.

Why: the replicates (01_second_individuals.py) show that individuals of one species differ by ~2% (core) to ~6% (outside
core) in genome-wide piN/piS (e.g. ioensis original 0.434 vs replicates 0.387 / 0.405). A species
mean over independent individuals is a better species value than one genome; this is the
sensitivity analysis for 13 / 14 / 26.

Individuals per species:
  original     selection/v2/<sp>.pinpis_genes.tsv                       (pin_pis.py via 02_run_pinpis_all.py)
  replicates   replicates/selection/<replicate_id>.pinpis_genes.tsv     (pin_pis.py via 01_second_individuals.py)
               only rows of replicates/compare/replicate_comparison.tsv with relation
               'independent individual' and dedup = no. Clones of the original (same genotype)
               are left out (--include-clones to add them); rows set to use = no in
               candidates.tsv (e.g. the misidentified ioensis M22) are not in compare anyway.
Gene sets (same definitions as 03_gene_sets.py; gene IDs identical for an original and its replicates, since
replicates were analysed with the same reference + annotation):
  all            every gene in that individual's pin_pis.py output
  busco_sc       BUSCO complete single-copy in that species (tree/busco/<sp>/run_*/full_table.tsv)
  busco_shared   BUSCOs single-copy in ALL analysed species
  og_shared      orthogroups single-copy in every species, gene in every original pin_pis.py output
  og_shared_len  og_shared with all protein lengths within --len-tol of the orthogroup median
Per individual: pooled piN/piS (ratio of sums over the set's genes). Species value = arithmetic
mean over individuals (each individual weighted equally); piS likewise. 95% CI: gene bootstrap,
the same resampled genes for all individuals of a species, mean recomputed each time.

Outputs (--outdir, default selection/species_means/):
  pinpis_<set>.tsv          one row per species, columns as 02_run_pinpis_all.py (species, n_genes, piN, piS,
                            piN_piS, ci_low, ci_high) + n_individuals, individuals
                            -> 14: --data selection/species_means/pinpis_all.tsv
                                   --outdir selection/species_means/pgls/all   (same for each set)
  pinpis_subsets.tsv        all sets in the 03_gene_sets.py format (species, clade, group, gene_set, ...)
                            -> 26: plot --pinpis selection/species_means/pinpis_all.tsv
                                        --busco selection/species_means/pinpis_subsets.tsv --out hetgw_means
  pinpis_individuals.tsv    every individual x set (original / replicate id, piS, piN/piS)
  summary on screen: original-only vs species-mean values; core / outside means, ranges,
  overlap, exact permutation p (no phylogeny; PGLS = pgls.py).

  python3 scripts/03_samples/04_species_means.py          (Run from the working directory; seconds-minutes)
"""
import argparse
import csv
import glob
import itertools
import os
import re
import sys

import numpy as np

CORE = {"baccata", "halliana", "sargentii", "micromalus", "domestica", "sylvestris",
        "prunifolia", "floribunda", "melliana", "spectabilis"}
CLADE = {"domestica": "I", "fusca": "I", "sylvestris": "I", "spectabilis": "I", "melliana": "I",
         "micromalus": "I", "baccata": "II", "prunifolia": "II", "halliana": "II", "sargentii": "II",
         "floribunda": "II", "komarovii": "V", "yunnanensis": "VI", "honanensis": "VI",
         "ombrophila": "VI", "ioensis": "VII", "doumeri": "VII", "coronaria": "VII"}
SETS = ("all", "busco_sc", "busco_shared", "og_shared", "og_shared_len")


# ------------------------------------------------------------------ input helpers (as in 03_gene_sets.py)
def sanitize(x):
    return re.sub(r"[^A-Za-z0-9_.-]", "_", x.replace("gene-", ""))


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_genes(path):
    out = {}
    for r in read_tsv(path):
        out[sanitize(r["gene"])] = (int(r["0fold_het"]), int(r["0fold_sites"]),
                                    int(r["4fold_het"]), int(r["4fold_sites"]))
    return out


def busco_single(table):
    single = {}
    with open(table) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) > 2 and c[1] == "Complete":
                single[c[0]] = sanitize(c[2])
    return single


def faa_lengths(path):
    L, name, n = {}, None, 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    L[name] = n
                name, n = sanitize(line[1:].split()[0]), 0
            else:
                n += len(line.strip().rstrip("*"))
    if name is not None:
        L[name] = n
    return L


def shared_orthogroups(path, sps, genes):
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        col = {}
        for sp in sps:
            hits = [i for i, h in enumerate(header) if h == sp or h.split(".")[0] == sp]
            if len(hits) != 1:
                raise ValueError(f"{sp}: {len(hits)} matching columns in {path}")
            col[sp] = hits[0]
        out = {}
        for line in fh:
            c = line.rstrip("\n").split("\t")
            sel = {}
            for sp, i in col.items():
                cell = c[i].strip() if i < len(c) else ""
                g = [x.strip() for x in cell.split(",") if x.strip()]
                if len(g) != 1:
                    break
                sel[sp] = sanitize(g[0])
            else:
                if all(sel[sp] in genes[sp] for sp in sps):
                    out[c[0]] = sel
    return out


def perm_p(a, b):
    x = np.array(a + b)
    obs = abs(np.mean(b) - np.mean(a))
    n, k = len(x), len(a)
    tot = x.sum()
    cnt = tot_n = 0
    for idx in itertools.combinations(range(n), k):
        sa = x[list(idx)].sum()
        cnt += abs((tot - sa) / (n - k) - sa / k) >= obs - 1e-12
        tot_n += 1
    return cnt / tot_n


# ------------------------------------------------------------------ estimates
def ratio(sums):
    """sums: (..., 4) arrays of 0-fold het, 0-fold sites, 4-fold het, 4-fold sites."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return (sums[..., 0] / sums[..., 1]) / (sums[..., 2] / sums[..., 3])


def species_estimate(mats, boot, rng):
    """mats: list (one per individual) of (n_genes, 4) arrays on the same gene order."""
    stack = np.stack(mats)                       # ind x genes x 4
    s = stack.sum(axis=1)                        # ind x 4
    w_ind = ratio(s)
    pis_ind = s[:, 2] / s[:, 3]
    pin_ind = s[:, 0] / s[:, 1]
    n = stack.shape[1]
    bs = np.empty(boot)
    for b in range(boot):
        i = rng.integers(0, n, n)
        bs[b] = np.nanmean(ratio(stack[:, i, :].sum(axis=1)))
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    return dict(n=n, w=float(np.nanmean(w_ind)), piS=float(np.mean(pis_ind)), piN=float(np.mean(pin_ind)),
                lo=float(lo), hi=float(hi), w_ind=w_ind, pis_ind=pis_ind)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--base", default=".")
    ap.add_argument("--table", default="species_table.tsv")
    ap.add_argument("--seldir", default="selection/v2")
    ap.add_argument("--repsel", default="replicates/selection")
    ap.add_argument("--compare", default="replicates/compare/replicate_comparison.tsv")
    ap.add_argument("--treedir", default="tree")
    ap.add_argument("--orthogroups", default="category/Orthogroups.tsv")
    ap.add_argument("--faa-dir", default="tree")
    ap.add_argument("--len-tol", type=float, default=0.2)
    ap.add_argument("--include-clones", action="store_true", help="also average in same-genotype replicates")
    ap.add_argument("--outdir", default="selection/species_means")
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    b = os.path.abspath(a.base)
    P = lambda p: os.path.join(b, p)  # noqa: E731
    rng = np.random.default_rng(a.seed)
    od = P(a.outdir)
    os.makedirs(od, exist_ok=True)

    sps = [r["species"] for r in read_tsv(P(a.table)) if r["include"].strip().lower() == "yes"]
    genes, busco = {}, {}
    for sp in sps:
        g = P(os.path.join(a.seldir, f"{sp}.pinpis_genes.tsv"))
        if not os.path.exists(g):
            sys.exit(f"missing {g}")
        genes[sp] = load_genes(g)
        t = glob.glob(P(os.path.join(a.treedir, "busco", sp, "run_*", "full_table.tsv")))
        busco[sp] = busco_single(t[0]) if t else None
        if not t:
            print(f"NOTE no BUSCO table for {sp} -> busco sets skipped for all species")

    # individuals
    ind = {sp: [("original", genes[sp])] for sp in sps}
    if os.path.exists(P(a.compare)):
        for r in read_tsv(P(a.compare)):
            if r.get("dedup", "no") != "no" or r["species"] not in ind:
                continue
            rel = r.get("relation", "")
            if not (rel.startswith("independent") or (a.include_clones and rel.startswith("same"))):
                continue
            f = P(os.path.join(a.repsel, f"{r['replicate_id']}.pinpis_genes.tsv"))
            if not os.path.exists(f):
                print(f"NOTE {f} missing -> {r['replicate_id']} skipped")
                continue
            ind[r["species"]].append((r["replicate_id"], load_genes(f)))
    else:
        print(f"NOTE {a.compare} not found -> originals only")
    n_rep = sum(len(v) - 1 for v in ind.values())
    print(f"{len(sps)} species, {n_rep} replicate individuals added "
          f"({'independent + clones' if a.include_clones else 'independent only'})")

    # gene sets per species (gene id lists)
    sel = {s: {} for s in SETS}
    have_busco = all(busco[sp] is not None for sp in sps)
    if have_busco:
        shared = set.intersection(*(set(busco[sp]) for sp in sps))
        for sp in sps:
            sel["busco_sc"][sp] = sorted(set(busco[sp].values()) & set(genes[sp]))
            sel["busco_shared"][sp] = sorted({busco[sp][i] for i in shared} & set(genes[sp]))
        print(f"BUSCOs single-copy in all species: {len(shared)}")
    if os.path.exists(P(a.orthogroups)):
        ogs = shared_orthogroups(P(a.orthogroups), sps, genes)
        for sp in sps:
            sel["og_shared"][sp] = [m[sp] for m in ogs.values()]
        faas = {sp: P(os.path.join(a.faa_dir, f"{sp}.faa")) for sp in sps}
        if all(os.path.exists(p) for p in faas.values()):
            L = {sp: faa_lengths(p) for sp, p in faas.items()}
            keep = []
            for og, m in ogs.items():
                ls = [L[sp].get(m[sp]) for sp in sps]
                if any(not v for v in ls):
                    continue
                med = float(np.median(ls))
                if max(abs(v - med) / med for v in ls) <= a.len_tol:
                    keep.append(m)
            for sp in sps:
                sel["og_shared_len"][sp] = [m[sp] for m in keep]
        print(f"orthogroups single-copy in all species with counts: {len(ogs)}"
              + (f", length-filtered: {len(sel['og_shared_len'][sps[0]])}" if sel["og_shared_len"] else ""))
    else:
        print(f"NOTE {a.orthogroups} not found -> og sets skipped")

    rows, irows = {}, []
    for sp in sps:
        for s in SETS:
            if s == "all":
                gl = sorted(set().union(*(set(g) for _, g in ind[sp])))
            elif sp in sel[s]:
                gl = sel[s][sp]
            else:
                continue
            if not gl:
                continue
            mats = [np.array([g.get(x, (0, 0, 0, 0)) for x in gl], dtype=float) for _, g in ind[sp]]
            e = species_estimate(mats, a.boot, rng)
            rows[(sp, s)] = dict(species=sp, clade=CLADE.get(sp.replace("Malus_", ""), "-"),
                                 group="core" if sp.replace("Malus_", "") in CORE else "outside core",
                                 gene_set=s, n_genes=e["n"], piN=e["piN"], piS=e["piS"], piN_piS=e["w"],
                                 ci_low=e["lo"], ci_high=e["hi"], n_individuals=len(ind[sp]),
                                 individuals=",".join(n for n, _ in ind[sp]))
            for (name, _), w, pis in zip(ind[sp], e["w_ind"], e["pis_ind"]):
                irows.append(dict(species=sp, gene_set=s, individual=name, piS=pis, piN_piS=w))

    fmt = lambda v: f"{v:.6g}" if isinstance(v, float) else v  # noqa: E731
    cols09 = ["species", "n_genes", "piN", "piS", "piN_piS", "ci_low", "ci_high", "n_individuals", "individuals"]
    cols13 = ["species", "clade", "group", "gene_set", "n_genes", "piN", "piS", "piN_piS", "ci_low", "ci_high",
              "n_individuals", "individuals"]
    done_sets = [s for s in SETS if any(k[1] == s for k in rows)]
    for s in done_sets:
        with open(os.path.join(od, f"pinpis_{s}.tsv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols09, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            for sp in sps:
                if (sp, s) in rows:
                    w.writerow({k: fmt(v) for k, v in rows[(sp, s)].items()})
    with open(os.path.join(od, "pinpis_subsets.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols13, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for s in done_sets:
            for sp in sps:
                if (sp, s) in rows:
                    w.writerow({k: fmt(v) for k, v in rows[(sp, s)].items()})
    with open(os.path.join(od, "pinpis_individuals.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["species", "gene_set", "individual", "piS", "piN_piS"], delimiter="\t")
        w.writeheader()
        for r in irows:
            w.writerow({k: fmt(v) for k, v in r.items()})

    # ---- summary
    orig = {(r["species"], r["gene_set"]): r["piN_piS"] for r in irows if r["individual"] == "original"}
    print(f"\n{'species':22s} {'n':>2s} {'all: original -> mean [95% CI]':>36s}   " +
          "  ".join(f"{s:>13s}" for s in done_sets[1:]))
    for sp in sorted(sps, key=lambda s: (rows[(s, 'all')]["group"] != "core", s)):
        r = rows[(sp, "all")]
        line = (f"{sp:22s} {r['n_individuals']:2d} {orig[(sp, 'all')]:8.4f} -> {r['piN_piS']:.4f} "
                f"[{r['ci_low']:.3f}-{r['ci_high']:.3f}]   ")
        line += "  ".join(f"{orig[(sp, s)]:.3f}->{rows[(sp, s)]['piN_piS']:.3f}" if (sp, s) in rows else f"{'-':>13s}"
                          for s in done_sets[1:])
        print(line)
    print(f"\ncore vs outside core, species means (originals only in brackets); p = exact permutation, no phylogeny")
    for s in done_sets:
        core = [rows[(sp, s)]["piN_piS"] for sp in sps if (sp, s) in rows and rows[(sp, s)]["group"] == "core"]
        outs = [rows[(sp, s)]["piN_piS"] for sp in sps if (sp, s) in rows and rows[(sp, s)]["group"] != "core"]
        oc = [orig[(sp, s)] for sp in sps if (sp, s) in orig and rows[(sp, s)]["group"] == "core"]
        oo = [orig[(sp, s)] for sp in sps if (sp, s) in orig and rows[(sp, s)]["group"] != "core"]
        print(f"  {s:13s} core {np.mean(core):.3f} [{min(core):.3f}-{max(core):.3f}]  outside {np.mean(outs):.3f} "
              f"[{min(outs):.3f}-{max(outs):.3f}]  ratio {np.mean(outs) / np.mean(core):.3f} "
              f"(orig {np.mean(oo) / np.mean(oc):.3f})  overlap {'yes' if max(core) >= min(outs) else 'none'}  "
              f"p {perm_p(core, outs):.2g}")
    print(f"\n-> {od}/pinpis_<set>.tsv, pinpis_subsets.tsv, pinpis_individuals.tsv")
    print(f"next: python3 scripts/05_lineage/pgls.py --data {a.outdir}/pinpis_all.tsv --outdir {a.outdir}/pgls/all"
          f"\n      (and --data {a.outdir}/pinpis_og_shared.tsv --outdir {a.outdir}/pgls/og_shared, ...)")


if __name__ == "__main__":
    main()
