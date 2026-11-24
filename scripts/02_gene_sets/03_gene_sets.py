#!/usr/bin/env python3
"""
03_gene_sets.py - recompute genome-wide piN/piS on conserved gene sets, to test whether
between-species / between-group differences are driven by annotation quality (pseudogenes,
TE-derived ORFs, fragmented models sit near omega ~ 1 and inflate the pooled ratio) or by which
genes each annotation contains (RefSeq domestica/sylvestris 37-39k genes vs BRAKER 43-48k).

Used for: Methods: shared orthogroups, length-matched orthogroups, shared BUSCO genes.

Uses existing outputs only (no rerun of pin_pis.py):
  selection/v2/<sp>.pinpis_genes.tsv           per-gene 0-fold/4-fold het and site counts (pin_pis.py)
  tree/busco/<sp>/run_*/full_table.tsv         BUSCO results (01_species_tree.py, busco step)
  category/Orthogroups.tsv                     OrthoFinder orthogroups (on tree/<sp>.faa; optional)
  tree/<sp>.faa                                proteins given to OrthoFinder (01_species_tree.py extract; for the
                                               length filter, optional)
Gene IDs: BUSCO / OrthoFinder sequence names are the pin_pis.py gene IDs with any 'gene-' prefix removed and
characters other than A-Z a-z 0-9 _ . - replaced by '_' (01_species_tree.py extract).

Gene sets per species:
  all            every gene in the pin_pis.py output
  busco_sc       BUSCO complete single-copy in that species
  busco_shared   BUSCOs single-copy in ALL analysed species (same orthologs everywhere)
  nonbusco       all genes minus busco_sc
  og_shared      orthogroups with exactly one gene in EVERY analysed species, and that gene present
                 in every species' pin_pis.py output (same genes everywhere; ~4,000 vs ~630 BUSCOs)
  og_shared_len  og_shared, keeping only orthogroups where every species' protein length is within
                 --len-tol (default 20%) of the orthogroup median -> removes orthogroups where the
                 gene MODELS differ between annotations (RefSeq vs BRAKER exon structure)
The og_* sets are skipped (with a note) if --orthogroups does not exist; og_shared_len also needs
tree/<sp>.faa. Pyrus: with include = no it is not required to be single-copy .
For each set: n genes, pooled piN, piS, piN/piS (ratio of sums) + gene-bootstrap 95% CI.

Groups for the summary (--groups):
  tree (default)  core = all tips under the MRCA of --core (domestica, baccata) in the species tree
                  from 01_species_tree.py (--tree), as in pgls.py; everything else in Malus = outside core; the --outgroup
                  (Pyrus) is reported separately and not used in group means. Falls back to the fixed
                  CORE set below if the tree or biopython is unavailable (printed).
  li              Li et al. 2025 Fig. 1c clades: I+II = core, V-VII = outside (fusca in I there).
  <file.tsv>      species<TAB>group (core / outside core / outgroup)
The species table "include" column decides which species are analysed (Pyrus include = no for the
paper; with include = yes it is added to the table as outgroup, but the shared sets then also require
the gene to be single-copy in Pyrus).

  python3 03_gene_sets.py                  (Run from the working directory)
  python3 03_gene_sets.py --groups li      (sensitivity: Li et al. labels)
  python3 03_gene_sets.py --len-tol 0.1    (stricter gene-model length filter)
Output: selection/v2/pinpis_busco_subsets.tsv (columns incl. clade (Li) and group); selection/v2/sets/pinpis_<set>.tsv,
one table per gene set (species, piS, piN_piS, ci_low, ci_high) as input for the comparative scripts; printed summary:
group means, ranges, ratio outside/core, whether ranges overlap, and an exact two-sided
Mann-Whitney / permutation p on species values (no phylogeny; PGLS is in pgls.py); for the og_* sets
also each species' value against the two group ranges.
"""
import argparse
import csv
import glob
import itertools
import os
import re
import sys

import numpy as np

# Li et al. 2025 Fig. 1c (+ coronaria, clade VII as ioensis)
CLADE = {"domestica": "I", "fusca": "I", "sylvestris": "I", "spectabilis": "I", "melliana": "I",
         "micromalus": "I", "sieversii": "I", "orientalis": "I", "zumi": "I",
         "baccata": "II", "prunifolia": "II", "halliana": "II", "sargentii": "II", "floribunda": "II",
         "mandshurica": "II", "komarovii": "V", "yunnanensis": "VI", "honanensis": "VI",
         "ombrophila": "VI", "ioensis": "VII", "doumeri": "VII", "florentina": "VII", "coronaria": "VII"}
# core from our species tree (01_species_tree.py) - fallback when the tree cannot be read
CORE = {"baccata", "halliana", "sargentii", "micromalus", "domestica", "sylvestris",
        "prunifolia", "floribunda", "melliana", "spectabilis"}
BASE_SETS = ("all", "busco_sc", "busco_shared", "nonbusco")
OG_SETS = ("og_shared", "og_shared_len")


def sanitize(x):
    return re.sub(r"[^A-Za-z0-9_.-]", "_", x.replace("gene-", ""))


def busco_single(table):
    single = {}
    with open(table) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) > 2 and c[1] == "Complete":
                single[c[0]] = c[2]
    return single


def load_genes(path):
    out = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out[sanitize(r["gene"])] = (
                int(r["0fold_het"]), int(r["0fold_sites"]), int(r["4fold_het"]), int(r["4fold_sites"]))
    return out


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
    """Orthogroups single-copy in every species of sps, gene present in every pin_pis.py output.
    Returns {og: {sp: gene}} and a dict of counts for the log."""
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        col = {}
        for sp in sps:
            hits = [i for i, h in enumerate(header) if h == sp or h.split(".")[0] == sp]
            if len(hits) != 1:
                raise ValueError(f"{sp}: {len(hits)} matching columns in {path} header")
            col[sp] = hits[0]
        n_all = n_sc = 0
        out = {}
        for line in fh:
            c = line.rstrip("\n").split("\t")
            n_all += 1
            sel = {}
            for sp, i in col.items():
                cell = c[i].strip() if i < len(c) else ""
                g = [x.strip() for x in cell.split(",") if x.strip()]
                if len(g) != 1:
                    break
                sel[sp] = sanitize(g[0])
            else:
                n_sc += 1
                if all(sel[sp] in genes[sp] for sp in sps):
                    out[c[0]] = sel
    return out, dict(orthogroups=n_all, single_copy_all=n_sc, with_counts_all=len(out))


def pooled(rows, boot, rng):
    a = np.array(rows, dtype=float)
    if len(a) == 0:
        return dict(n=0, piN=np.nan, piS=np.nan, w=np.nan, lo=np.nan, hi=np.nan)

    def ratio(x):
        s = x.sum(axis=0)
        return (s[0] / s[1]) / (s[2] / s[3]) if s[1] and s[3] and s[2] else np.nan

    s = a.sum(axis=0)
    w = ratio(a)
    bs = [ratio(a[rng.integers(0, len(a), len(a))]) for _ in range(boot)]
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    return dict(n=len(a), piN=s[0] / s[1], piS=s[2] / s[3], w=w, lo=lo, hi=hi)


def groups_from_tree(tree_path, sps, core_spec, outgroup):
    from Bio import Phylo
    tree = Phylo.read(tree_path, "newick")
    tips = {t.name for t in tree.get_terminals()}
    if outgroup in tips:
        tree.root_with_outgroup(outgroup)
    core_sp = [c for c in core_spec.split(",") if c in tips]
    if len(core_sp) < 2:
        raise ValueError(f"--core species not in tree: {core_spec}")
    core = {t.name for t in tree.common_ancestor(*core_sp).get_terminals()}
    missing = [s for s in sps if s not in tips]
    if missing:
        raise ValueError(f"not in tree: {', '.join(missing)}")
    return {s: "outgroup" if s == outgroup else ("core" if s in core else "outside core") for s in sps}


def assign_groups(args, b, sps):
    if args.groups == "li":
        g = {}
        for s in sps:
            c = CLADE.get(s.replace("Malus_", ""))
            g[s] = ("outgroup" if s == args.outgroup else "core" if c in ("I", "II")
                    else "outside core" if c in ("III", "IV", "V", "VI", "VII") else "other")
        return g, "Li et al. 2025 clades (I+II = core)"
    if args.groups != "tree":
        g = {}
        with open(args.groups) as fh:
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) >= 2 and p[0] != "species" and not line.startswith("#"):
                    g[p[0]] = p[1]
        return {s: g.get(s, "other") for s in sps}, f"file {args.groups}"
    try:
        return groups_from_tree(os.path.join(b, args.tree), sps, args.core, args.outgroup), \
            f"species tree {args.tree} (core = MRCA of {args.core})"
    except Exception as e:  # noqa: BLE001
        print(f"NOTE tree grouping failed ({e}); using the fixed core set from 01_species_tree.py")
        return {s: "outgroup" if s == args.outgroup else
                ("core" if s.replace("Malus_", "") in CORE else "outside core") for s in sps}, "fixed core set"


def perm_p(a, b):
    """Exact two-sided permutation p for the difference in means (all splits; n <= ~20 is fine)."""
    x = np.array(a + b)
    obs = abs(np.mean(b) - np.mean(a))
    n, k = len(x), len(a)
    tot = x.sum()
    cnt = tot_n = 0
    for idx in itertools.combinations(range(n), k):
        sa = x[list(idx)].sum()
        d = abs((tot - sa) / (n - k) - sa / k)
        cnt += d >= obs - 1e-12
        tot_n += 1
    return cnt / tot_n


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--base", default=".")
    ap.add_argument("--table", default="species_table.tsv")
    ap.add_argument("--seldir", default="selection/v2")
    ap.add_argument("--treedir", default="tree")
    ap.add_argument("--tree", default="tree/concat.treefile")
    ap.add_argument("--groups", default="tree", help="tree (default) | li | species<TAB>group file")
    ap.add_argument("--core", default="Malus_domestica,Malus_baccata",
                    help="species whose MRCA defines the core clade (--groups tree)")
    ap.add_argument("--outgroup", default="Pyrus_betulifolia")
    ap.add_argument("--orthogroups", default="category/Orthogroups.tsv",
                    help="OrthoFinder Orthogroups.tsv -> og_shared / og_shared_len sets")
    ap.add_argument("--faa-dir", default="tree", help="<sp>.faa used for OrthoFinder (protein lengths)")
    ap.add_argument("--len-tol", type=float, default=0.2,
                    help="og_shared_len: max relative deviation of each protein length from the orthogroup median")
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    b = os.path.abspath(args.base)
    rng = np.random.default_rng(args.seed)

    with open(os.path.join(b, args.table)) as fh:
        sps = [r["species"] for r in csv.DictReader(fh, delimiter="\t") if r["include"].strip().lower() == "yes"]

    genes, busco = {}, {}
    for sp in sps:
        g = os.path.join(b, args.seldir, f"{sp}.pinpis_genes.tsv")
        t = glob.glob(os.path.join(b, args.treedir, "busco", sp, "run_*", "full_table.tsv"))
        if not os.path.exists(g) or not t:
            sys.exit(f"missing input for {sp}: {g if not os.path.exists(g) else 'BUSCO full_table.tsv'}")
        genes[sp] = load_genes(g)
        busco[sp] = busco_single(t[0])

    group, gdesc = assign_groups(args, b, sps)
    shared = set.intersection(*(set(d) for d in busco.values()))
    print(f"{len(sps)} species; BUSCOs single-copy in all: {len(shared)}")
    print(f"groups: {gdesc}")

    # ---- orthogroup sets
    og_sel = {}                       # set name -> {sp: set(gene ids)}
    ogp = os.path.join(b, args.orthogroups)
    if os.path.exists(ogp):
        ogs, cnt = shared_orthogroups(ogp, sps, genes)
        print(f"orthogroups ({args.orthogroups}): {cnt['orthogroups']:,} total, {cnt['single_copy_all']:,} "
              f"single-copy in all {len(sps)} species, {cnt['with_counts_all']:,} with the gene in every pin_pis.py output")
        og_sel["og_shared"] = {sp: {m[sp] for m in ogs.values()} for sp in sps}
        faas = {sp: os.path.join(b, args.faa_dir, f"{sp}.faa") for sp in sps}
        miss = [sp for sp, p in faas.items() if not os.path.exists(p)]
        if miss:
            print(f"NOTE no {args.faa_dir}/<sp>.faa for {', '.join(miss)} -> og_shared_len skipped")
        else:
            L = {sp: faa_lengths(p) for sp, p in faas.items()}
            keep, nolen = {}, 0
            dev_by_sp = {sp: [] for sp in sps}
            for og, m in ogs.items():
                ls = {sp: L[sp].get(m[sp]) for sp in sps}
                if any(v is None or v == 0 for v in ls.values()):
                    nolen += 1
                    continue
                med = float(np.median(list(ls.values())))
                devs = {sp: abs(v - med) / med for sp, v in ls.items()}
                for sp, d in devs.items():
                    dev_by_sp[sp].append(d > args.len_tol)
                if max(devs.values()) <= args.len_tol:
                    keep[og] = m
            print(f"og_shared_len: {len(keep):,} of {len(ogs):,} orthogroups with all protein lengths within "
                  f"{100 * args.len_tol:.0f}% of the median" + (f" ({nolen} without a length)" if nolen else ""))
            print("   share of orthogroups where this species' model is the length outlier: " + ", ".join(
                f"{sp.replace('Malus_', '')} {100 * np.mean(v):.1f}%"
                for sp, v in sorted(dev_by_sp.items(), key=lambda z: -np.mean(z[1]))[:6]) + " ...")
            og_sel["og_shared_len"] = {sp: {m[sp] for m in keep.values()} for sp in sps}
    else:
        print(f"NOTE {args.orthogroups} not found -> og_shared / og_shared_len skipped (run OrthoFinder on tree/<sp>.faa)")
    SETS = BASE_SETS + tuple(k for k in OG_SETS if k in og_sel)

    rows_out = []
    for sp in sps:
        G, B = genes[sp], busco[sp]
        sc_genes = set(B.values())
        sh_genes = {B[i] for i in shared}
        sets = {
            "all": list(G.values()),
            "busco_sc": [G[x] for x in sc_genes if x in G],
            "busco_shared": [G[x] for x in sh_genes if x in G],
            "nonbusco": [v for k, v in G.items() if k not in sc_genes],
        }
        for k, sel in og_sel.items():
            sets[k] = [G[x] for x in sel[sp]]
        n_map = len([x for x in sc_genes if x in G])
        if n_map < 0.5 * len(sc_genes):
            print(f"WARNING {sp}: only {n_map}/{len(sc_genes)} BUSCO genes found in the pin_pis.py output "
                  f"(gene IDs out of sync? rerun 01_species_tree.py extract + busco after an annotation change)")
        for name in SETS:
            r = pooled(sets[name], args.boot, rng)
            rows_out.append(dict(species=sp, clade=CLADE.get(sp.replace("Malus_", ""), "-"), group=group[sp],
                                 gene_set=name, n_genes=r["n"], piN=r["piN"], piS=r["piS"], piN_piS=r["w"],
                                 ci_low=r["lo"], ci_high=r["hi"]))

    out = os.path.join(b, args.seldir, "pinpis_busco_subsets.tsv")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows_out[0]), delimiter="\t")
        w.writeheader()
        for r in rows_out:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})

    # one table per shared gene set (species, piS, piN_piS, ci_low, ci_high) as input for the comparative scripts,
    # and the same for all genes from the per-species summary of 02_run_pinpis_all.py
    setdir = os.path.join(b, args.seldir, "sets")
    os.makedirs(setdir, exist_ok=True)
    cols = ["species", "piS", "piN_piS", "ci_low", "ci_high"]
    for name in ("og_shared", "og_shared_len", "busco_shared"):
        rs = [r for r in rows_out if r["gene_set"] == name]
        with open(os.path.join(setdir, f"pinpis_{name}.tsv"), "w", newline="") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in rs:
                fh.write("\t".join([r["species"]] + [f"{r[c]:.6g}" if isinstance(r[c], (int, float)) else str(r[c])
                                                      for c in cols[1:]]) + "\n")
    allsp = os.path.join(b, args.seldir, "pinpis_all_species.tsv")
    if os.path.exists(allsp):
        with open(allsp, newline="") as fh, open(os.path.join(setdir, "pinpis_all.tsv"), "w") as fo:
            fo.write("\t".join(cols) + "\n")
            for r in csv.DictReader(fh, delimiter="\t"):
                fo.write("\t".join(r[c] for c in cols) + "\n")
    print(f"-> {setdir}/pinpis_<set>.tsv (og_shared, og_shared_len, busco_shared, all)")

    by = {(r["species"], r["gene_set"]): r for r in rows_out}
    order = {"core": 0, "outside core": 1, "outgroup": 2}
    sps_sorted = sorted(sps, key=lambda s: (order.get(group[s], 3), s))
    print(f"\n{'species':22s} {'group':13s} {'Li':4s} {'all':>14s} {'busco_sc':>20s} {'busco_shared':>20s} {'nonbusco':>8s}")
    for sp in sps_sorted:
        a, s, h, n = (by[(sp, k)] for k in BASE_SETS)
        print(f"{sp:22s} {group[sp]:13s} {a['clade']:4s} {a['piN_piS']:6.3f} ({a['n_genes']:5d}) "
              f"{s['piN_piS']:6.3f} [{s['ci_low']:.3f}-{s['ci_high']:.3f}] "
              f"{h['piN_piS']:6.3f} [{h['ci_low']:.3f}-{h['ci_high']:.3f}] {n['piN_piS']:8.3f}")

    # og sets: each species against the two group ranges (the question: where do domestica /
    # sylvestris sit on like-for-like genes?)
    for k in (s for s in OG_SETS if s in og_sel):
        core = {sp: by[(sp, k)]["piN_piS"] for sp in sps if group[sp] == "core"}
        outs = {sp: by[(sp, k)]["piN_piS"] for sp in sps if group[sp] == "outside core"}
        n = by[(sps[0], k)]["n_genes"]
        print(f"\n{k} ({n:,} genes): core {min(core.values()):.3f}-{max(core.values()):.3f}, "
              f"outside {min(outs.values()):.3f}-{max(outs.values()):.3f}")
        for sp in sorted(sps, key=lambda s: by[(s, k)]["piN_piS"]):
            r = by[(sp, k)]
            v = r["piN_piS"]
            if group[sp] == "core":
                pos = f"{'below' if v < min(outs.values()) else 'AT/ABOVE'} outside min ({min(outs.values()):.3f})"
                ci = " - CI reaches outside min" if r["ci_high"] >= min(outs.values()) else ""
            elif group[sp] == "outside core":
                pos = f"{'above' if v > max(core.values()) else 'AT/BELOW'} core max ({max(core.values()):.3f})"
                ci = " - CI reaches core max" if r["ci_low"] <= max(core.values()) else ""
            else:
                pos, ci = "", ""
            print(f"   {sp:22s} {group[sp]:13s} {v:.3f} [{r['ci_low']:.3f}-{r['ci_high']:.3f}]  {pos}{ci}")

    print(f"\npiN/piS by group ({gdesc}); p = exact permutation test on species means, no phylogeny (see pgls.py)")
    print(f"  {'gene set':13s} {'core mean [range]':>24s} {'outside mean [range]':>24s} {'diff':>7s} {'ratio':>6s} "
          f"{'overlap':>8s} {'p':>8s}")
    for k in SETS:
        core = [by[(sp, k)]["piN_piS"] for sp in sps if group[sp] == "core"]
        outs = [by[(sp, k)]["piN_piS"] for sp in sps if group[sp] == "outside core"]
        if not core or not outs:
            continue
        ov = "yes" if max(core) >= min(outs) else "none"
        p = perm_p(core, outs)
        print(f"  {k:13s} {np.mean(core):.3f} [{min(core):.3f}-{max(core):.3f}] (n {len(core):2d}) "
              f"{np.mean(outs):.3f} [{min(outs):.3f}-{max(outs):.3f}] (n {len(outs):2d}) "
              f"{np.mean(outs) - np.mean(core):+7.3f} {np.mean(outs) / np.mean(core):6.2f} {ov:>8s} {p:8.2g}")
    og = [sp for sp in sps if group[sp] == "outgroup"]
    for sp in og:
        print(f"  outgroup {sp}: " + ", ".join(f"{k} {by[(sp, k)]['piN_piS']:.3f}" for k in SETS))
    other = [sp for sp in sps if group[sp] not in order]
    if other:
        print(f"  not in any group: {', '.join(other)}")
    print(f"\n-> {out}")


if __name__ == "__main__":
    main()
