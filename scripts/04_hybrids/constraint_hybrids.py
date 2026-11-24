#!/usr/bin/env python3
"""
constraint_hybrids.py - does hybrid-origin heterozygosity lower piN/piS specifically in the most
constrained genes?

Used for: Supplementary Note S5: constraint classes in uniformly heterozygous genomes.

Why (Chen et al. 2026 Curr Biol): cultivated apples carry a lower ratio of SIFT-deleterious to
synonymous derived alleles than wild relatives, read as purging. Our genome-wide result says
heterozygosity gained by hybridisation leaves piN/piS unchanged (slope of piN on piS = 1). Both can
hold if hybrid heterozygosity (~ divergence between core lineages) carries nearly neutral
nonsynonymous variation in proportion but is depleted of strongly deleterious variants, which rarely
fix. Then a hybrid genome should have the SAME piN/piS in weakly constrained genes and LOWER piN/piS
in the most constrained genes, without any change in the efficacy of selection.

Genes = orthogroups single-copy in every analysed genome's species and in the divergence table(s),
binned into --bins quantiles of divergence dN/dS (bin 1 = most constrained). Constraint comes from
divergence to Pyrus, independent of the polymorphism data (as in 02_orthogroups_constraint_go.py).

Per genome g and bin k: omega_gk = ((0fold_het + 0.5)/0fold_sites) / ((4fold_het + 0.5)/4fold_sites),
summed over the bin's orthogroups (ratio of sums, as in pin_pis.py, 03_gene_sets.py and 02_orthogroups_constraint_go.py).

Contrasts (log scale; exp() = ratio):
  group    D_k = mean_{hybrid} log omega_gk - mean_{background} log omega_gk
           default hybrid = the four uniformly heterozygous core reference trees (floribunda,
           melliana, prunifolia, spectabilis); background = non-hybrid core (sylvestris, domestica,
           baccata). Different species and annotations -> species effects enter D_k, but they are
           constant across bins, so the test is on the PROFILE of D_k over bins.
  paired   P_k = mean over pairs of [log omega(hi) - log omega(lo)] for two genomes of one species
           with the same reference + annotation: default reference tree (F1-like, ~94% hybrid state)
           vs independent second tree (mosaic, 60-76% hybrid state) for prunifolia and spectabilis.
           Cleanest contrast: same species, same gene models; only the hybrid fraction differs.

Tests per contrast (orthogroup labels permuted across bins, --perm times; genome x gene counts move
together, so overdispersion and the cross-genome correlation of a gene are kept):
  first-vs-rest  D_1 - D_rest   (admixture prediction: < 0)
  trend          OLS slope of D_k on bin index 1..K   (admixture prediction: > 0)
  heterogeneity  Q = sum_k n_k (D_k - D_all)^2
Two-sided permutation p. 95% CIs from bootstrapping orthogroups within bins.
Expectation without a bin-specific effect: D_k flat (all bins equal to D_all), first-vs-rest ~ 0.

Inputs (defaults = server layout, Run from the working directory):
  per-gene pin_pis.py tables   selection/v2/<species>.pinpis_genes.tsv
                       replicates/selection/<replicate_id>.pinpis_genes.tsv
  second trees         replicates/compare/replicate_comparison.tsv (independent individuals of the
                       --pair-species; picked automatically, printed; override with --genomes)
  orthogroups          category/Orthogroups.tsv
  divergence           category/divergence_Malus_domestica_Pyrus_betulifolia.tsv
                       category/divergence_Malus_ioensis_Pyrus_betulifolia.tsv (pooled per gene;
                       the main constraint definition of the manuscript). Missing files are dropped
                       with a warning; at least one is needed.
  --genomes FILE       optional, overrides all of the above choices of genomes: TSV with header
                       label  species  group  path  [pair  role]
                       group = hybrid | background | other (other: in the table, not in the group
                       contrast); pair = id shared by the two genomes of a pair; role = hi | lo.

Outputs (--out, default constraint_hybrid/):
  omega_by_bin.tsv     genome x bin: hets, sites, piS, piN/piS (+ the genome over all bins)
  contrasts.tsv        per contrast x bin: ratio with 95% CI; summary rows first_vs_rest, trend,
                       heterogeneity with permutation p
  constraint_hybrid.pdf/.png   (a) piN/piS per bin and genome; (b) contrasts per bin with CI
  summary.txt          what was used and the test results

Steps:
  list   show which per-gene tables, replicate rows and divergence tables were found (quick check)
  run    the analysis (seconds to a few minutes; runs in the foreground)

Examples:
  python3 scripts/04_hybrids/constraint_hybrids.py list
  python3 scripts/04_hybrids/constraint_hybrids.py run
  python3 scripts/04_hybrids/constraint_hybrids.py run --bins 4 --tag q4
  python3 scripts/04_hybrids/constraint_hybrids.py run --background Malus_sylvestris Malus_domestica Malus_baccata Malus_micromalus --tag with_micromalus

Caveats: gene-level constraint bins, not site-level SIFT predictions; 4 vs 3 genomes in the group
contrast and 2 pairs in the paired contrast; core divergence is shallow, so between-lineage
heterozygosity is largely shared ancestral polymorphism and the expected effect is small (low power).
A null result means 'no detectable bin-specific deficit', not 'no effect'.

Needs numpy, matplotlib.
"""
import argparse
import csv
import math
import os
import re
import sys

import numpy as np

HYBRID_DEFAULT = ["Malus_floribunda", "Malus_melliana", "Malus_prunifolia", "Malus_spectabilis"]
BACKGROUND_DEFAULT = ["Malus_sylvestris", "Malus_domestica", "Malus_baccata"]
PAIR_DEFAULT = ["Malus_prunifolia", "Malus_spectabilis"]
DIV_DEFAULT = ["category/divergence_Malus_domestica_Pyrus_betulifolia.tsv",
               "category/divergence_Malus_ioensis_Pyrus_betulifolia.tsv"]


# ---------------------------------------------------------------- input helpers
def clean_id(g):
    """Gene ID as written to tree/<sp>.faa by 01_species_tree.py extract (same as 02_orthogroups_constraint_go.py)."""
    return re.sub(r"[^A-Za-z0-9_.-]", "_", g.replace("gene-", ""))


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_pinpis(path):
    out = {}
    for r in read_tsv(path):
        out[clean_id(r["gene"])] = (int(r["0fold_het"]), int(r["0fold_sites"]),
                                    int(r["4fold_het"]), int(r["4fold_sites"]))
    return out


def read_orthogroups(path):
    """OrthoFinder Orthogroups.tsv -> {og: {species: [genes]}}."""
    ogs = {}
    with open(path) as fh:
        rd = csv.reader(fh, delimiter="\t")
        sps = next(rd)[1:]
        for row in rd:
            d = {}
            for sp, cell in zip(sps, row[1:]):
                genes = [g.strip() for g in cell.split(",") if g.strip()]
                if genes:
                    d[sp] = genes
            ogs[row[0]] = d
    return ogs


def jc(p):
    return -0.75 * math.log(1 - 4 * p / 3) if p < 0.75 else float("nan")


def pooled_constraint(files, min_codons, max_ds):
    """Divergence dN/dS per orthogroup; several tables pooled per gene (sum S, N, Sd, Nd, then JC),
    exactly as 02_orthogroups_constraint_go.py pooled_constraint()."""
    tabs = []
    for p in files:
        t = {}
        for r in read_tsv(p):
            t[r["og"]] = (int(r["codons"]), float(r["S"]), float(r["N"]), float(r["Sd"]), float(r["Nd"]))
        tabs.append(t)
    common = set.intersection(*(set(t) for t in tabs))
    w = {}
    for og in common:
        rows = [t[og] for t in tabs]
        if min(r[0] for r in rows) < min_codons:
            continue
        S, N, Sd, Nd = (sum(r[i] for r in rows) for i in (1, 2, 3, 4))
        if S == 0 or N == 0:
            continue
        dN, dS = jc(Nd / N), jc(Sd / S)
        if not dS > 0 or math.isnan(dN) or (max_ds and dS > max_ds):
            continue
        w[og] = dN / dS
    return w


def find_second_trees(args, species):
    """Independent second individuals of `species` from 01_second_individuals.py's replicate_comparison.tsv.
    Column names are matched loosely (species / replicate id / relation / dedup)."""
    path = os.path.join(args.base, args.compare)
    if not os.path.exists(path):
        return {}, f"{path} not found"
    rows = read_tsv(path)
    if not rows:
        return {}, f"{path} empty"
    cols = list(rows[0])

    def col(*keys):
        for k in keys:
            for c in cols:
                if c.lower() == k:
                    return c
        for k in keys:
            for c in cols:
                if k in c.lower():
                    return c
        return None

    c_sp, c_id = col("species"), col("replicate_id", "replicate", "rep_id", "id")
    c_rel, c_dd = col("relation"), col("dedup")
    if not (c_sp and c_id and c_rel):
        return {}, f"{path}: could not find species / replicate id / relation columns in {cols}"
    out = {}
    for r in rows:
        sp = r[c_sp] if r[c_sp].startswith("Malus_") else "Malus_" + r[c_sp]
        if sp not in species or "independent" not in r[c_rel].lower():
            continue
        if c_dd and r[c_dd].strip().lower() not in ("no", "", "false", "0"):
            continue
        rid = r[c_id]
        f = os.path.join(args.base, args.repsel, f"{rid}.pinpis_genes.tsv")
        if os.path.exists(f):
            out.setdefault(sp, []).append((rid, f))
    return out, None


def genome_table(args):
    """-> list of dicts: label, species, group, path, pair, role."""
    if args.genomes:
        g = read_tsv(args.genomes)
        for r in g:
            r.setdefault("pair", "")
            r.setdefault("role", "")
            r["pair"], r["role"] = (r["pair"] or "").strip(), (r["role"] or "").strip().lower()
            if not os.path.isabs(r["path"]):
                r["path"] = os.path.join(args.base, r["path"])
        return g, []
    notes, g = [], []
    for grp, sps in (("hybrid", args.hybrid), ("background", args.background)):
        for sp in sps:
            g.append({"label": sp.replace("Malus_", ""), "species": sp, "group": grp,
                      "path": os.path.join(args.base, args.seldir, f"{sp}.pinpis_genes.tsv"),
                      "pair": sp if sp in args.pair_species else "", "role": "hi" if sp in args.pair_species else ""})
    if args.pair_species:
        reps, err = find_second_trees(args, set(args.pair_species))
        if err:
            notes.append(f"second trees: {err}; paired contrast skipped (or pass --genomes)")
        for sp in args.pair_species:
            if sp not in reps:
                notes.append(f"no independent second tree of {sp} found; that pair is skipped")
                continue
            rid, f = reps[sp][0]
            if len(reps[sp]) > 1:
                notes.append(f"{sp}: {len(reps[sp])} independent second trees, using {rid} "
                             f"(others: {', '.join(x for x, _ in reps[sp][1:])})")
            g.append({"label": f"{sp.replace('Malus_', '')}_2nd", "species": sp, "group": "other",
                      "path": f, "pair": sp, "role": "lo"})
    # a pair needs both members
    for p in {r["pair"] for r in g if r["pair"]}:
        roles = sorted(r["role"] for r in g if r["pair"] == p)
        if roles != ["hi", "lo"]:
            for r in g:
                if r["pair"] == p:
                    r["pair"], r["role"] = "", ""
    return g, notes


# ---------------------------------------------------------------- statistics
def log_omega(c):
    """c [..., 4] = (0het, 0sites, 4het, 4sites) -> log piN/piS (pseudocount 0.5 on het counts)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.log((c[..., 0] + 0.5) / c[..., 1]) - np.log((c[..., 2] + 0.5) / c[..., 3])


def contrasts(binsum, groups, pairs):
    """binsum [K, G, 4] -> dict name -> D [K] (log scale)."""
    lw = log_omega(binsum)                      # [K, G]
    out = {}
    if groups is not None:
        hyb, bg = groups
        out["group"] = lw[:, hyb].mean(axis=1) - lw[:, bg].mean(axis=1)
    if pairs:
        out["paired"] = np.mean([lw[:, hi] - lw[:, lo] for hi, lo in pairs], axis=0)
    return out


def summary_stats(X, bin_of, K, groups, pairs):
    """X [n_og, G, 4], bin_of [n_og] in 0..K-1 -> per contrast: D_k, D_all, first-vs-rest, trend, Q."""
    binsum = np.stack([X[bin_of == k].sum(axis=0) for k in range(K)])          # [K, G, 4]
    allsum = X.sum(axis=0)[None]                                                # [1, G, 4]
    rest = (allsum[0] - binsum[0])[None]
    D = contrasts(binsum, groups, pairs)
    Da = contrasts(allsum, groups, pairs)
    Dr = contrasts(rest, groups, pairs)
    n_k = np.bincount(bin_of, minlength=K)
    x = np.arange(1, K + 1) - (K + 1) / 2
    res = {}
    for name in D:
        d = D[name]
        res[name] = {"D": d, "D_all": float(Da[name][0]), "first_vs_rest": float(d[0] - Dr[name][0]),
                     "trend": float(np.sum(x * d) / np.sum(x * x)),
                     "Q": float(np.sum(n_k * (d - Da[name][0]) ** 2))}
    return res, binsum


# ---------------------------------------------------------------- steps
def cmd_list(args):
    g, notes = genome_table(args)
    print("genomes:")
    for r in g:
        ok = "ok " if os.path.exists(r["path"]) else "MISSING"
        print(f"  {ok} {r['label']:24s} {r['group']:10s} pair={r['pair'] or '-':18s} role={r['role'] or '-':3s} {r['path']}")
    for n in notes:
        print("  NOTE " + n)
    print("divergence tables:")
    for f in args.constraint:
        p = os.path.join(args.base, f)
        print(f"  {'ok ' if os.path.exists(p) else 'MISSING'} {p}")
    p = os.path.join(args.base, args.orthogroups)
    print(f"orthogroups: {'ok ' if os.path.exists(p) else 'MISSING'} {p}")


def cmd_run(args):
    out = os.path.join(args.base, args.out)
    os.makedirs(out, exist_ok=True)
    log = []

    def say(s):
        print(s, flush=True)
        log.append(s)

    g, notes = genome_table(args)
    for n in notes:
        say("NOTE " + n)
    miss = [r for r in g if not os.path.exists(r["path"])]
    for r in miss:
        say(f"WARNING {r['label']}: {r['path']} missing; left out")
    g = [r for r in g if os.path.exists(r["path"])]
    for p in {r["pair"] for r in g if r["pair"]}:
        if sorted(r["role"] for r in g if r["pair"] == p) != ["hi", "lo"]:
            for r in g:
                if r["pair"] == p:
                    r["pair"] = r["role"] = ""
    labels = [r["label"] for r in g]
    say("genomes used:")
    for r in g:
        say(f"  {r['label']:24s} {r['group']:10s} {('pair ' + r['pair'] + ' ' + r['role']) if r['pair'] else ''}")

    hyb = np.array([i for i, r in enumerate(g) if r["group"] == "hybrid"], int)
    bg = np.array([i for i, r in enumerate(g) if r["group"] == "background"], int)
    groups = (hyb, bg) if len(hyb) >= 1 and len(bg) >= 1 else None
    if groups is None:
        say("NOTE group contrast skipped (needs >= 1 hybrid and >= 1 background genome)")
    pairs = []
    for p in sorted({r["pair"] for r in g if r["pair"]}):
        hi = [i for i, r in enumerate(g) if r["pair"] == p and r["role"] == "hi"][0]
        lo = [i for i, r in enumerate(g) if r["pair"] == p and r["role"] == "lo"][0]
        pairs.append((hi, lo))
    if not pairs:
        say("NOTE paired contrast skipped (no complete hi/lo pair)")
    if groups is None and not pairs:
        sys.exit("nothing to test")

    # orthogroups and constraint
    ogs = read_orthogroups(os.path.join(args.base, args.orthogroups))
    divs = [os.path.join(args.base, f) for f in args.constraint]
    for f in divs:
        if not os.path.exists(f):
            say(f"WARNING divergence table {f} missing; dropped")
    divs = [f for f in divs if os.path.exists(f)]
    if not divs:
        sys.exit("no divergence table found")
    w = pooled_constraint(divs, args.min_codons, args.max_ds)
    say(f"constraint: divergence dN/dS from {', '.join(os.path.basename(f) for f in divs)} "
        f"(pooled per gene); {len(w)} orthogroups with an estimate")

    data = {r["label"]: load_pinpis(r["path"]) for r in g}
    sps = sorted({r["species"] for r in g})
    keep, rows = [], []
    n_multi = n_nodiv = n_nocount = 0
    for og, d in ogs.items():
        if any(len(d.get(sp, [])) != 1 for sp in sps):
            n_multi += 1
            continue
        if og not in w:
            n_nodiv += 1
            continue
        vals = []
        for r in g:
            gene = clean_id(d[r["species"]][0])
            vals.append(data[r["label"]].get(gene, (0, 0, 0, 0)))
        if any(v[1] == 0 or v[3] == 0 for v in vals):
            n_nocount += 1
            continue
        keep.append(og)
        rows.append(vals)
    X = np.array(rows, float)                                   # [n_og, G, 4]
    say(f"orthogroups: {len(ogs)} total; {n_multi} not single-copy in all of {len(sps)} species; "
        f"{n_nodiv} without divergence dN/dS; {n_nocount} without callable 0-/4-fold sites in a genome; "
        f"{len(keep)} kept")
    K = args.bins
    if len(keep) < K * 50:
        sys.exit(f"only {len(keep)} orthogroups for {K} bins")
    wk = np.array([w[o] for o in keep])
    order = np.argsort(wk, kind="stable")
    bin_of = np.empty(len(keep), int)
    for k, idx in enumerate(np.array_split(order, K)):
        bin_of[idx] = k
    edges = [(wk[bin_of == k].min(), wk[bin_of == k].max()) for k in range(K)]
    say("bins (1 = most constrained): " + "; ".join(
        f"{k + 1}: dN/dS {lo:.3f}-{hi:.3f} (n {int((bin_of == k).sum())})" for k, (lo, hi) in enumerate(edges)))

    obs, binsum = summary_stats(X, bin_of, K, groups, pairs)

    # permutation null: shuffle bin labels across orthogroups
    rng = np.random.default_rng(args.seed)
    keys = ("first_vs_rest", "trend", "Q")
    exceed = {c: {k: 0 for k in keys} for c in obs}
    for it in range(args.perm):
        pb = rng.permutation(bin_of)
        perm, _ = summary_stats(X, pb, K, groups, pairs)
        for c in obs:
            for k in ("first_vs_rest", "trend"):
                exceed[c][k] += abs(perm[c][k]) >= abs(obs[c][k]) - 1e-12
            exceed[c]["Q"] += perm[c]["Q"] >= obs[c]["Q"] - 1e-12
    pval = {c: {k: (exceed[c][k] + 1) / (args.perm + 1) for k in keys} for c in obs}

    # bootstrap within bins
    members = [np.where(bin_of == k)[0] for k in range(K)]
    boot = {c: {"D": np.empty((args.boot, K)), "first_vs_rest": np.empty(args.boot),
                "trend": np.empty(args.boot), "D_all": np.empty(args.boot)} for c in obs}
    for b in range(args.boot):
        sel = np.concatenate([m[rng.integers(0, len(m), len(m))] for m in members])
        bs, _ = summary_stats(X[sel], bin_of[sel], K, groups, pairs)
        for c in obs:
            boot[c]["D"][b] = bs[c]["D"]
            for k in ("first_vs_rest", "trend", "D_all"):
                boot[c][k][b] = bs[c][k]

    def ci(a):
        return np.nanpercentile(a, [2.5, 97.5], axis=0)

    def boot_p(b):
        """Two-sided bootstrap p for H0: statistic = 0 (log scale)."""
        b = b[~np.isnan(b)]
        lo, hi = np.sum(b <= 0), np.sum(b >= 0)
        return min(1.0, 2 * (min(lo, hi) + 1) / (len(b) + 1))

    for c in obs:
        pval[c]["first_vs_rest_boot"] = boot_p(boot[c]["first_vs_rest"])

    # ---- outputs
    lw = log_omega(binsum)
    tot = X.sum(axis=0)
    with open(os.path.join(out, f"omega_by_bin{args.suffix}.tsv"), "w") as fh:
        fh.write("genome\tspecies\tgroup\tpair\trole\tbin\tdnds_low\tdnds_high\tn_og\t"
                 "0fold_het\t0fold_sites\t4fold_het\t4fold_sites\tpiS\tpiN_piS\n")
        for i, r in enumerate(g):
            for k in range(K):
                c = binsum[k, i]
                fh.write(f"{r['label']}\t{r['species']}\t{r['group']}\t{r['pair']}\t{r['role']}\t{k + 1}\t"
                         f"{edges[k][0]:.4f}\t{edges[k][1]:.4f}\t{int((bin_of == k).sum())}\t"
                         f"{int(c[0])}\t{int(c[1])}\t{int(c[2])}\t{int(c[3])}\t{c[2] / c[3]:.6f}\t{math.exp(lw[k, i]):.5f}\n")
            c = tot[i]
            fh.write(f"{r['label']}\t{r['species']}\t{r['group']}\t{r['pair']}\t{r['role']}\tall\t\t\t{len(keep)}\t"
                     f"{int(c[0])}\t{int(c[1])}\t{int(c[2])}\t{int(c[3])}\t{c[2] / c[3]:.6f}\t"
                     f"{math.exp(log_omega(c)):.5f}\n")
    say("piS / piN/piS per genome (all kept orthogroups; bin 1 ... bin K piN/piS):")
    for i, r in enumerate(g):
        c = tot[i]
        say(f"  {r['label']:24s} piS {c[2] / c[3]:.5f}  piN/piS {math.exp(log_omega(c)):.4f} | " +
            " ".join(f"{math.exp(lw[k, i]):.3f}" for k in range(K)))

    with open(os.path.join(out, f"contrasts{args.suffix}.tsv"), "w") as fh:
        fh.write("contrast\trow\tvalue\tci_low\tci_high\tp_perm\tscale\n")
        for c in obs:
            lo, hi = ci(boot[c]["D"])
            for k in range(K):
                fh.write(f"{c}\tbin{k + 1}\t{math.exp(obs[c]['D'][k]):.5f}\t{math.exp(lo[k]):.5f}\t"
                         f"{math.exp(hi[k]):.5f}\t\tratio\n")
            l2, h2 = ci(boot[c]["D_all"])
            fh.write(f"{c}\tall\t{math.exp(obs[c]['D_all']):.5f}\t{math.exp(l2):.5f}\t{math.exp(h2):.5f}\t\tratio\n")
            l2, h2 = ci(boot[c]["first_vs_rest"])
            fh.write(f"{c}\tfirst_vs_rest\t{math.exp(obs[c]['first_vs_rest']):.5f}\t{math.exp(l2):.5f}\t"
                     f"{math.exp(h2):.5f}\t{pval[c]['first_vs_rest_boot']:.4g}\tratio of ratios (bootstrap p)\n")
            fh.write(f"{c}\tfirst_vs_rest_perm\t{math.exp(obs[c]['first_vs_rest']):.5f}\t\t\t"
                     f"{pval[c]['first_vs_rest']:.4g}\tpermutation p (slightly liberal, see notes)\n")
            l2, h2 = ci(boot[c]["trend"])
            fh.write(f"{c}\ttrend\t{obs[c]['trend']:+.5f}\t{l2:+.5f}\t{h2:+.5f}\t{pval[c]['trend']:.4g}\t"
                     f"log ratio per bin\n")
            fh.write(f"{c}\theterogeneity\t{obs[c]['Q']:.5g}\t\t\t{pval[c]['Q']:.4g}\tQ, permutation p (slightly liberal)\n")

    say(f"contrasts ({args.perm} permutations, {args.boot} bootstraps; ratio = hybrid/background "
        f"or hi/lo piN/piS):")
    for c in obs:
        lo, hi = ci(boot[c]["D"])
        say(f"  {c}: " + "  ".join(f"bin{k + 1} {math.exp(obs[c]['D'][k]):.3f} "
                                    f"({math.exp(lo[k]):.3f}-{math.exp(hi[k]):.3f})" for k in range(K)))
        l2, h2 = ci(boot[c]["first_vs_rest"])
        say(f"    all genes {math.exp(obs[c]['D_all']):.3f}; first vs rest x{math.exp(obs[c]['first_vs_rest']):.3f} "
            f"({math.exp(l2):.3f}-{math.exp(h2):.3f}), bootstrap p {pval[c]['first_vs_rest_boot']:.3g} "
            f"(permutation {pval[c]['first_vs_rest']:.3g}); "
            f"trend {obs[c]['trend']:+.4f}/bin, p {pval[c]['trend']:.3g}; "
            f"heterogeneity p {pval[c]['Q']:.3g}")
        say("    admixture prediction: first vs rest < 1 and trend > 0")

    with open(os.path.join(out, f"summary{args.suffix}.txt"), "w") as fh:
        fh.write("\n".join(log) + "\n")
    plot(args, out, g, K, edges, lw, obs, boot, pval, ci)


def plot(args, out, g, K, edges, lw, obs, boot, pval, ci):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ink, muted, grid = "#1f2328", "#8b949e", "#d0d7de"
    col = {"hybrid": "#c2410c", "background": "#2563c9", "other": "#7c3aed"}
    x = np.arange(1, K + 1)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
    ax = axes[0]
    gname = {"hybrid": "uniformly heterozygous core", "background": "non-hybrid core", "other": "second trees"}
    seen = set()
    for i, r in enumerate(g):
        ls = "--" if r["group"] == "other" else "-"
        lab = gname.get(r["group"], r["group"]) if r["group"] not in seen else None
        seen.add(r["group"])
        ax.plot(x, np.exp(lw[:, i]), ls, marker="o", ms=3.5, lw=1.1, color=col.get(r["group"], muted),
                alpha=0.9, label=lab)
    ax.set_yscale("log")
    from matplotlib.ticker import FuncFormatter, LogLocator
    ax.yaxis.set_major_locator(LogLocator(base=10, subs=(1, 1.5, 2, 3, 5, 7)))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_formatter(FuncFormatter(lambda v, _: ""))
    ax.set_xticks(x)
    ax.set_xticklabels([f"{k}\n{lo:.2f}-{hi:.2f}" for k, (lo, hi) in enumerate(edges, 1)], fontsize=7)
    ax.set_xlabel("constraint bin (divergence dN/dS); 1 = most constrained", fontsize=8, color=ink)
    ax.set_ylabel("πN/πS (log scale)", fontsize=9, color=ink)
    ax.legend(fontsize=7, frameon=False, loc="upper left")
    ax.set_title("a  πN/πS per genome", fontsize=9, loc="left", color=ink)
    ax = axes[1]
    off = {"group": -0.08, "paired": 0.08}
    cc = {"group": "#c2410c", "paired": "#7c3aed"}
    name = {"group": "hybrid / non-hybrid core", "paired": "reference tree / second tree"}
    for c in obs:
        lo, hi = ci(boot[c]["D"])
        xs = x + off.get(c, 0)
        for k in range(K):
            ax.plot([xs[k]] * 2, [math.exp(lo[k]), math.exp(hi[k])], color=cc.get(c, muted), lw=2,
                    solid_capstyle="round")
        ax.plot(xs, np.exp(obs[c]["D"]), "o-", color=cc.get(c, muted), ms=6, mec="white", mew=1.2, lw=1,
                label=f"{name.get(c, c)} (first vs rest p {pval[c]['first_vs_rest_boot']:.2g}, "
                      f"trend p {pval[c]['trend']:.2g})")
        ax.axhline(math.exp(obs[c]["D_all"]), color=cc.get(c, muted), lw=0.8, ls=":")
    ax.axhline(1, color=muted, lw=0.8)
    ax.set_xticks(x)
    ax.set_xlabel("constraint bin; 1 = most constrained", fontsize=8, color=ink)
    ax.set_ylabel("πN/πS ratio (95% CI)", fontsize=9, color=ink)
    ax.set_title("b  contrast per bin (dotted = all genes)", fontsize=9, loc="left", color=ink)
    ax.legend(fontsize=7, frameon=False, loc="best")
    for a in axes:
        for sp in ("top", "right"):
            a.spines[sp].set_visible(False)
        a.tick_params(labelsize=8, colors=ink)
        a.grid(axis="y", color=grid, lw=0.5)
        a.set_axisbelow(True)
    fig.tight_layout()
    pdf = os.path.join(out, f"constraint_hybrid{args.suffix}.pdf")
    fig.savefig(pdf)
    fig.savefig(pdf[:-4] + ".png", dpi=150)
    plt.close(fig)
    print(f"  -> {pdf} (+ .png), {os.path.join(out, f'contrasts{args.suffix}.tsv')}, "
          f"{os.path.join(out, f'omega_by_bin{args.suffix}.tsv')}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["list", "run"])
    ap.add_argument("--base", default=".")
    ap.add_argument("--seldir", default="selection/v2")
    ap.add_argument("--repsel", default="replicates/selection")
    ap.add_argument("--compare", default="replicates/compare/replicate_comparison.tsv")
    ap.add_argument("--orthogroups", default="category/Orthogroups.tsv")
    ap.add_argument("--constraint", nargs="+", default=DIV_DEFAULT)
    ap.add_argument("--genomes", help="TSV label species group path [pair role]; overrides defaults")
    ap.add_argument("--hybrid", nargs="+", default=HYBRID_DEFAULT)
    ap.add_argument("--background", nargs="+", default=BACKGROUND_DEFAULT)
    ap.add_argument("--pair-species", nargs="*", default=PAIR_DEFAULT,
                    help="species whose reference tree (hi) is paired with an independent second tree (lo)")
    ap.add_argument("--bins", type=int, default=5)
    ap.add_argument("--min-codons", type=int, default=100)
    ap.add_argument("--max-ds", type=float, default=0)
    ap.add_argument("--perm", type=int, default=2000)
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", default="constraint_hybrid")
    ap.add_argument("--tag", default="", help="suffix for output file names")
    args = ap.parse_args()
    args.base = os.path.abspath(args.base)
    args.suffix = f"_{args.tag}" if args.tag else ""
    {"list": cmd_list, "run": cmd_run}[args.step](args)


if __name__ == "__main__":
    main()
