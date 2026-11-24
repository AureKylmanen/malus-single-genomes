#!/usr/bin/env python3
"""
02_branch_dnds.py - branch dN/dS (divergence, codeml) on the 19-taxon species tree:
is omega lower on core-lineage branches than on outside-core branches, and is the shift already on
the core STEM (long-term, Ne) or only on the short internal/terminal core branches (recent)?

Used for: Branch dN/dS (Supplementary methods: branch-specific divergence).

Inputs come from the annotated reference assemblies, one sequence per species, via 01_codon_alignments.py:
  possel/aln/<OG>.fna     codon alignments of the 3,424 single-copy orthogroups (19 taxa, masked/trimmed)
  tree/concat.treefile    species tree from 01_species_tree.py (v2, 19 taxa incl. Pyrus)
The resequenced individuals (SwarmGenomics VCFs, replicates) are NOT used here.

Steps (Run from the working directory; output in branchdnds/)
  run        per gene: codeml free-ratio model (model = 1) on the species tree -> expected
             nonsynonymous (N*dN) and synonymous (S*dS) substitutions on every branch.
             BACKGROUND by default (branchdnds/logs/), resumable (finished genes skipped).
  concat     concatenated alignment of all (or --concat-genes N random) genes; codeml branch
             models (model = 2) with the label sets below, run in parallel; LRTs.
             BACKGROUND by default. Slow (hours): one codeml per model on ~1.5 M codons.
  summarize  pooled omega per branch class = sum(N*dN) / sum(S*dS) over genes and branches of the
             class, 95% CI by resampling genes; per-branch table + figure; LRT table from concat.
             Repeated on genes whose own gene tree (01_codon_alignments.py: possel/trees/<OG>.nodes.json) has the core
             monophyletic (robustness to discordance).
  heterogeneity  is the core-internal / outside-internal shift broad or carried by a few genes?
             Ratio (gene-bootstrap CI) within quartiles of gene length, tree-wide dS, omega on the
             Pyrus branch (not part of the contrast) and whole-gene omega; after dropping the top
             1/5/10% genes by leave-one-out influence (the genes pulling the ratio down most) and by
             substitutions; core-monophyletic vs other genes (+ their properties); per-gene sign
             count (noisy; calibrate against the 27b null simulation).
             -> heterogeneity.tsv/.txt/.pdf, per_gene_contrast.tsv

Branch classes (tree rooted on Pyrus; codeml sees it unrooted, so the Pyrus branch = Pyrus + Malus stem)
  bg            Pyrus/Malus stem
  outside_int   internal branches outside the core (clade VII, VI, fusca+komarovii, backbone)
  outside_term  terminal branches of the 8 outside-core species
  core_stem     the stem of the 10 core species (clades I+II, tree grouping as in 02_orthogroups_constraint_go.py: fusca outside)
  core_int      internal branches inside the core
  core_term     terminal branches of the 10 core species

Why classes and not single branches: the core is unresolved at the gene-tree level (gCF 3-7), so for a
discordant gene some substitutions land on the wrong core branch - but they stay inside the core, so
the class sums are robust. The core stem itself is well supported (gCF 40).

Terminal branches carry within-species POLYMORPHISM: each assembly is one haplotype of a
heterozygous tree, so a terminal branch = fixed differences + ~pi of that species. On the short core
terminals polymorphism is a large share, which pulls their omega towards piN/piS. The clean
long-term comparison is internal branches (core_stem + core_int vs outside_int).

concat models (codeml model = 2) and LRTs (df 1 each):
  one        bg | Malus
  group      bg | outside | core                  group vs one:        core != outside
  stem       bg | outside | core_stem | core_rest stem vs group:        stem != rest of core
  stem_out   bg | outside+core_stem | core_rest   stem vs stem_out:     stem != outside
  int        bg | out_int | out_term | core_int(+stem) | core_term
  int0       bg | internal | out_term | core_term int vs int0:          core internal != outside internal
LRT p-values from one concatenation ignore gene-to-gene heterogeneity (too small); the gene-bootstrap
CI from `summarize` is the honest uncertainty. Report both.

Examples
  python3 02_branch_dnds.py run --codeml codeml --max-genes 50   # pilot + timing
  python3 02_branch_dnds.py run --codeml ...          # all genes (background)
  python3 02_branch_dnds.py concat --codeml ...       # background, 6 models in parallel
  python3 02_branch_dnds.py summarize

Needs: PAML codeml (conda install -c bioconda paml), biopython, numpy, matplotlib.
Outputs (branchdnds/): genes/<OG>.tsv, branch_classes.tsv, classes_pooled.tsv, branches_pooled.tsv,
concat/<model>/mlc, concat_lrt.tsv (pooled omega = (sum N*dN / sum N) / (sum S*dS / sum S)), branch_dnds.pdf/.png, summary.txt
"""
import argparse
import csv
import glob
import json
import math
import os
import random
import re
import shutil
import subprocess
import sys
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed

OUTGROUP = "Pyrus_betulifolia"
# tree grouping as in 02_orthogroups_constraint_go.py (Li et al. 2025 clades I+II = core; fusca outside with komarovii)
CORE = {"domestica", "sylvestris", "spectabilis", "melliana", "micromalus", "sieversii", "orientalis",
        "zumi", "baccata", "prunifolia", "halliana", "sargentii", "floribunda", "mandshurica"}
CLASSES = ["bg", "outside_int", "outside_term", "core_stem", "core_int", "core_term"]
MODELS = {   # model -> class -> label number (0 = background, codeml's first omega)
    "one":      {"bg": 0, "outside_int": 1, "outside_term": 1, "core_stem": 1, "core_int": 1, "core_term": 1},
    "group":    {"bg": 0, "outside_int": 1, "outside_term": 1, "core_stem": 2, "core_int": 2, "core_term": 2},
    "stem":     {"bg": 0, "outside_int": 1, "outside_term": 1, "core_stem": 2, "core_int": 3, "core_term": 3},
    "stem_out": {"bg": 0, "outside_int": 1, "outside_term": 1, "core_stem": 1, "core_int": 2, "core_term": 2},
    "int":      {"bg": 0, "outside_int": 1, "outside_term": 2, "core_stem": 3, "core_int": 3, "core_term": 4},
    "int0":     {"bg": 0, "outside_int": 1, "outside_term": 2, "core_stem": 1, "core_int": 1, "core_term": 3},
}
OMEGA_NAMES = {"one": ["bg", "Malus"], "group": ["bg", "outside", "core"],
               "stem": ["bg", "outside", "core_stem", "core_rest"],
               "stem_out": ["bg", "outside+core_stem", "core_rest"],
               "int": ["bg", "outside_int", "outside_term", "core_int+stem", "core_term"],
               "int0": ["bg", "internal", "outside_term", "core_term"]}
LRTS = [("group", "one", "core vs outside omega differ"),
        ("stem", "group", "core stem differs from the rest of the core"),
        ("stem", "stem_out", "core stem differs from outside branches"),
        ("int", "int0", "core internal (incl. stem) differs from outside internal")]


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            elif line:
                buf.append(line)
    if name:
        seqs[name] = "".join(buf)
    return seqs


def is_core(sp):
    return sp.replace("Malus_", "") in CORE


# ------------------------------------------------------------------ species tree + classes
class Node:
    def __init__(self, name=None):
        self.name, self.kids = name, []

    def tips(self):
        return [self.name] if not self.kids else [t for k in self.kids for t in k.tips()]


def species_tree(path, taxa):
    """Species tree as Node, rooted on Pyrus, written as the trifurcation (Pyrus, A, B)."""
    from Bio import Phylo
    t = Phylo.read(path, "newick")
    names = {c.name for c in t.get_terminals()}
    miss = set(taxa) - names
    if miss:
        sys.exit(f"species tree {path} lacks: {', '.join(sorted(miss))}")
    for tip in list(t.get_terminals()):
        if tip.name not in taxa:
            t.prune(tip)
    t.root_with_outgroup(OUTGROUP)

    def conv(c):
        n = Node(c.name if c.is_terminal() else None)
        n.kids = [conv(k) for k in c.clades]
        return n
    root = conv(t.root)
    # flatten single-child nodes left by pruning/rooting
    def flat(n):
        n.kids = [flat(k) for k in n.kids]
        while len(n.kids) == 1 and n.kids[0].kids:
            n.kids = n.kids[0].kids
        if len(n.kids) == 1:
            return n.kids[0]
        return n
    root = flat(root)
    pyr = [k for k in root.kids if k.name == OUTGROUP]
    rest = [k for k in root.kids if k.name != OUTGROUP]
    if not pyr:
        sys.exit("rooting on Pyrus failed")
    if len(rest) == 1 and rest[0].kids:   # (Pyrus, Malus) -> (Pyrus, A, B)
        root.kids = [pyr[0]] + rest[0].kids
    return root


def classify(tips, core_set):
    """Class of the branch above the set of tips (tree rooted on Pyrus)."""
    ts = set(tips)
    if OUTGROUP in ts:
        return "bg"
    if ts == core_set:
        return "core_stem"
    if ts <= core_set:
        return "core_term" if len(ts) == 1 else "core_int"
    if len(ts) == 1:
        return "outside_term"
    return "outside_int"


def branch_classes(root, taxa):
    """{frozenset(tips below branch): class} for every branch of the unrooted tree."""
    core_set = {t for t in taxa if is_core(t)}
    out = {}

    def walk(n):
        for k in n.kids:
            out[frozenset(k.tips())] = classify(k.tips(), core_set)
            walk(k)
    walk(root)
    # core must be monophyletic in the species tree
    if frozenset(core_set) not in out:
        sys.exit("the 10 core species are not monophyletic in the species tree - check CORE / the tree")
    return out


def newick(n, label=None):
    """Newick with codeml branch labels (' #k'); label(tips) -> int or None."""
    def lab(m):
        if label is None:
            return ""
        k = label(m.tips())
        return f" #{k}" if k else ""
    if not n.kids:
        return n.name
    inner = ",".join(newick(k, label) + (lab(k) if k.kids else "") if k.kids else k.name + lab(k)
                     for k in n.kids)
    return f"({inner})"


# ------------------------------------------------------------------ codeml
CTL = """seqfile = {seq}
treefile = {tree}
outfile = mlc
noisy = 0
verbose = 0
runmode = 0
seqtype = 1
CodonFreq = 2
clock = 0
aaDist = 0
model = {model}
NSsites = 0
icode = 0
Mgene = 0
fix_kappa = 0
kappa = 2
fix_omega = 0
omega = 0.4
fix_alpha = 1
alpha = 0
Malpha = 0
ncatG = 1
getSE = 0
RateAncestor = 0
Small_Diff = .5e-6
cleandata = 0
method = {method}
"""


def write_phylip(path, aln, order):
    L = len(aln[order[0]])
    with open(path, "w") as fh:
        fh.write(f" {len(order)} {L}\n")
        for t in order:
            fh.write(f"{t}  {aln[t]}\n")


def run_codeml(codeml, wd, seqfile, treestr, model, method):
    os.makedirs(wd, exist_ok=True)
    with open(os.path.join(wd, "tree.nwk"), "w") as fh:
        fh.write(f" {treestr.count(',') + 1} 1\n{treestr};\n")
    with open(os.path.join(wd, "codeml.ctl"), "w") as fh:
        fh.write(CTL.format(seq=os.path.abspath(seqfile), tree="tree.nwk", model=model, method=method))
    r = subprocess.run([codeml, "codeml.ctl"], cwd=wd, capture_output=True, text=True,
                       input="\n")   # codeml waits for <Enter> on some errors
    mlc = os.path.join(wd, "mlc")
    if not os.path.exists(mlc) or "lnL" not in open(mlc).read():
        raise RuntimeError(f"codeml failed: {(r.stdout + r.stderr)[-300:]}")
    return mlc


def parse_lnl(mlc):
    txt = open(mlc).read()
    m = re.search(r"lnL\(ntime:\s*(\d+)\s+np:\s*(\d+)\):\s*(-?\d+\.\d+)", txt)
    if not m:
        raise RuntimeError("no lnL in mlc")
    return float(m.group(3)), int(m.group(2))


def parse_branch_table(mlc, order):
    """'dN & dS for each branch' -> list of (frozenset(tips below), N, S, dN, dS, N*dN, S*dS).
    Node numbers: tips 1..n in sequence order, internal nodes > n; parent..child."""
    lines = open(mlc).read().split("dN & dS for each branch")[1].splitlines()
    rows, kids = [], defaultdict(list)
    for line in lines:
        m = re.match(r"\s*(\d+)\.\.(\d+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)", line)
        if m:
            a, b = int(m.group(1)), int(m.group(2))
            N, S, dN, dS = (float(m.group(i)) for i in (4, 5, 7, 8))
            rows.append((a, b, N, S, dN, dS))
            kids[a].append(b)
        elif rows and line.strip().startswith("tree length"):
            break
    n = len(order)

    def tips(x):
        return [order[x - 1]] if x <= n else [t for k in kids[x] for t in tips(k)]
    return [(frozenset(tips(b)), N, S, dN, dS, N * dN, S * dS) for a, b, N, S, dN, dS in rows]


def gene_job(job):
    og, aln_path, treestr, cfg = job
    out = os.path.join(cfg["out"], "genes", f"{og}.tsv")
    wd = os.path.join(cfg["out"], "tmp", og)
    t0 = time.time()
    try:
        aln = read_fasta(aln_path)
        order = cfg["order"]
        if set(aln) != set(order):
            raise RuntimeError(f"alignment taxa != species tree taxa ({len(aln)} vs {len(order)})")
        seq = os.path.join(wd, "aln.phy")
        os.makedirs(wd, exist_ok=True)
        write_phylip(seq, aln, order)
        mlc = run_codeml(cfg["codeml"], wd, seq, treestr, 1, cfg["method"])
        lnl, _ = parse_lnl(mlc)
        rows = parse_branch_table(mlc, order)
        if len(rows) != 2 * len(order) - 3:
            raise RuntimeError(f"{len(rows)} branches parsed, expected {2 * len(order) - 3}")
        tmp = out + ".part"
        with open(tmp, "w") as fh:
            fh.write(f"# lnL {lnl}\ttips\tN\tS\tdN\tdS\tNdN\tSdS\n")
            for ts, N, S, dN, dS, nd, sd in rows:
                fh.write(f"\t{','.join(sorted(ts))}\t{N:.1f}\t{S:.1f}\t{dN:.4f}\t{dS:.4f}\t{nd:.4f}\t{sd:.4f}\n")
        os.replace(tmp, out)
        shutil.rmtree(wd, ignore_errors=True)
        return og, "ok", time.time() - t0
    except Exception as e:
        with open(os.path.join(cfg["out"], "failed", f"{og}.txt"), "w") as fh:
            fh.write(str(e) + "\n")
        return og, f"failed: {e}", time.time() - t0


def setup(args):
    alns = sorted(glob.glob(os.path.join(args.base, args.alndir, "*.fna")))
    if not alns:
        sys.exit(f"no alignments in {args.alndir} (run 01_codon_alignments.py first)")
    taxa = sorted(read_fasta(alns[0]))
    root = species_tree(args.species_tree, set(taxa))
    classes = branch_classes(root, taxa)
    return alns, taxa, root, classes


def write_classes(args, classes):
    with open(os.path.join(args.out, "branch_classes.tsv"), "w") as fh:
        fh.write("class\tn_tips\ttips\n")
        for ts, c in sorted(classes.items(), key=lambda kv: (CLASSES.index(kv[1]), len(kv[0]))):
            fh.write(f"{c}\t{len(ts)}\t{','.join(sorted(t.replace('Malus_', '') for t in ts))}\n")
    cnt = defaultdict(int)
    for c in classes.values():
        cnt[c] += 1
    print("  branch classes: " + ", ".join(f"{c} {cnt[c]}" for c in CLASSES)
          + f"  -> {args.out}/branch_classes.tsv (CHECK)")


def check_codeml(args):
    if not (shutil.which(args.codeml) or os.path.exists(args.codeml)):
        sys.exit(f"codeml not found: {args.codeml} (conda install -c bioconda paml; pass --codeml PATH)")


def cmd_run(args):
    check_codeml(args)
    alns, taxa, root, classes = setup(args)
    write_classes(args, classes)
    for d in ("genes", "failed", "tmp"):
        os.makedirs(os.path.join(args.out, d), exist_ok=True)
    for f in glob.glob(os.path.join(args.out, "failed", "*.txt")):
        os.remove(f)
    if args.max_genes:
        alns = alns[:args.max_genes]
    todo = [a for a in alns if not os.path.exists(os.path.join(args.out, "genes", os.path.basename(a)[:-4] + ".tsv"))]
    print(f"  {len(alns)} genes, {len(alns) - len(todo)} done already, {len(todo)} to run on {args.threads} workers",
          flush=True)
    treestr = newick(root)
    cfg = {"out": args.out, "codeml": args.codeml, "order": taxa, "method": args.method}
    t0, n, nf = time.time(), 0, 0
    with ProcessPoolExecutor(max_workers=args.threads) as ex:
        futs = [ex.submit(gene_job, (os.path.basename(a)[:-4], a, treestr, cfg)) for a in todo]
        for f in as_completed(futs):
            og, st, sec = f.result()
            n += 1
            nf += st != "ok"
            if n % 25 == 0 or n == len(todo):
                el = time.time() - t0
                print(f"    {n}/{len(todo)} done, {nf} failed, {el / 60:.1f} min, ~{el / n * (len(todo) - n) / 60:.0f} min left",
                      flush=True)
    print(f"  finished: {n - nf} ok, {nf} failed (reasons in {args.out}/failed/)")
    shutil.rmtree(os.path.join(args.out, "tmp"), ignore_errors=True)
    cmd_summarize(args)


# ------------------------------------------------------------------ concat
def concat_job(job):
    name, cdir, seq, treestr, codeml, method = job
    t0 = time.time()
    try:
        mlc = run_codeml(codeml, os.path.join(cdir, name), seq, treestr, 2, method)
        lnl, npar = parse_lnl(mlc)
        txt = open(mlc).read()
        m = re.search(r"w \(dN/dS\) for branches:\s+([\d.\s]+)", txt)
        w = [float(x) for x in m.group(1).split()] if m else []
        with open(os.path.join(cdir, name, "result.json"), "w") as fh:
            json.dump({"lnL": lnl, "np": npar, "omega": w}, fh)
        return name, f"lnL {lnl:.2f}, omega {w}", time.time() - t0
    except Exception as e:
        return name, f"failed: {e}", time.time() - t0


def cmd_concat(args):
    check_codeml(args)
    alns, taxa, root, classes = setup(args)
    write_classes(args, classes)
    cdir = os.path.join(args.out, "concat")
    os.makedirs(cdir, exist_ok=True)
    if args.concat_genes and args.concat_genes < len(alns):
        alns = sorted(random.Random(args.seed).sample(alns, args.concat_genes))
    seq = os.path.join(cdir, "concat.phy")
    gl = os.path.join(cdir, "genes.txt")
    now = [os.path.basename(a)[:-4] for a in alns]
    stale = os.path.exists(gl) and open(gl).read().split() != now
    if stale:
        print(f"  gene set changed since the last concat ({len(open(gl).read().split())} -> {len(now)} genes): "
              f"all models are refitted", flush=True)
    cat = {t: [] for t in taxa}
    for a in alns:
        s = read_fasta(a)
        for t in taxa:
            cat[t].append(s[t])
    write_phylip(seq, {t: "".join(v) for t, v in cat.items()}, taxa)
    L = len("".join(cat[taxa[0]])) // 3
    with open(os.path.join(cdir, "genes.txt"), "w") as fh:
        fh.write("\n".join(os.path.basename(a)[:-4] for a in alns) + "\n")
    print(f"  concatenated {len(alns)} genes, {L:,} codons -> {seq}", flush=True)
    models = [m for m in MODELS if args.models in ("all", None) or m in args.models.split(",")]
    jobs = []
    for m in models:
        if os.path.exists(os.path.join(cdir, m, "result.json")) and not (args.force or stale):
            print(f"  {m}: done already")
            continue
        lab = lambda tips, m=m: MODELS[m][classes[frozenset(tips)]]
        jobs.append((m, cdir, seq, newick(root, lab), args.codeml, args.method))
    with ProcessPoolExecutor(max_workers=min(len(jobs) or 1, args.threads)) as ex:
        for f in as_completed([ex.submit(concat_job, j) for j in jobs]):
            name, st, sec = f.result()
            print(f"  {name}: {st} ({sec / 60:.0f} min)", flush=True)
    concat_lrt(args)


def concat_lrt(args):
    from scipy.stats import chi2
    cdir = os.path.join(args.out, "concat")
    res = {}
    for m in MODELS:
        p = os.path.join(cdir, m, "result.json")
        if os.path.exists(p):
            res[m] = json.load(open(p))
    if not res:
        return []
    lines = []
    out = os.path.join(args.out, "concat_lrt.tsv")
    with open(out, "w") as fh:
        fh.write("model\tlnL\tnp\tomegas\n")
        for m, r in res.items():
            om = ", ".join(f"{n} {w:.4f}" for n, w in zip(OMEGA_NAMES[m], r["omega"]))
            fh.write(f"{m}\t{r['lnL']:.3f}\t{r['np']}\t{om}\n")
            lines.append(f"concat {m:9s} lnL {r['lnL']:.2f}  {om}")
        fh.write("\nH1\tH0\t2dlnL\tdf\tp\ttest\n")
        for h1, h0, what in LRTS:
            if h1 in res and h0 in res:
                d = 2 * (res[h1]["lnL"] - res[h0]["lnL"])
                df = res[h1]["np"] - res[h0]["np"]
                p = chi2.sf(max(d, 0), df) if df > 0 else float("nan")
                fh.write(f"{h1}\t{h0}\t{d:.3f}\t{df}\t{p:.3g}\t{what}\n")
                lines.append(f"LRT {h1} vs {h0}: 2dlnL {d:.2f}, df {df}, p {p:.3g}  ({what})")
    print("\n".join("  " + l for l in lines) + f"\n  -> {out}")
    return lines


# ------------------------------------------------------------------ summarize
def load_genes(args):
    genes = {}
    for f in sorted(glob.glob(os.path.join(args.out, "genes", "*.tsv"))):
        rows = []
        with open(f) as fh:
            next(fh)
            for line in fh:
                c = line.rstrip("\n").split("\t")
                rows.append((frozenset(c[1].split(",")), float(c[6]), float(c[7]), float(c[2]), float(c[3])))
        genes[os.path.basename(f)[:-4]] = rows
    return genes


def core_mono_genes(args, taxa):
    """Genes whose own gene tree (01_codon_alignments.py, rooted on Pyrus) contains the core as a clade."""
    core = sorted(t for t in taxa if is_core(t))
    keep, n = set(), 0
    for f in glob.glob(os.path.join(args.base, args.genetrees, "*.nodes.json")):
        n += 1
        nodes = json.load(open(f))
        if any(sorted(v) == core for v in nodes.values()):
            keep.add(os.path.basename(f)[:-len(".nodes.json")])
    return keep, n


def pooled(genes, ogs, classes, keys):
    """-> array [gene, key, 4] of (NdN, SdS, N, S) summed over the branches of key;
    key = class name or branch frozenset. omega = (sum NdN / sum N) / (sum SdS / sum S)."""
    import numpy as np
    idx = {k: i for i, k in enumerate(keys)}
    X = np.zeros((len(ogs), len(keys), 4))
    for g, og in enumerate(ogs):
        for ts, nd, sd, N, S in genes[og]:
            for k in (classes.get(ts), ts):
                if k in idx:
                    X[g, idx[k]] += (nd, sd, N, S)
    return X


def ratio_ci(X, num, den, nboot, rng):
    """omega(num)/omega(den) style quantities from summed counts; num/den = lists of key indices."""
    import numpy as np

    def w(S, ks):
        s = S[..., ks, :].sum(axis=-2)
        return (s[..., 0] / s[..., 2]) / (s[..., 1] / s[..., 3])
    tot = X.sum(axis=0)
    est = w(tot, num) if den is None else w(tot, num) / w(tot, den)
    G = X.shape[0]
    bs = np.empty(nboot)
    for b in range(nboot):
        S = X[rng.integers(0, G, G)].sum(axis=0)
        bs[b] = w(S, num) if den is None else w(S, num) / w(S, den)
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    return est, lo, hi


def summarize_set(args, genes, ogs, classes, tag, rng, lines, rows_out):
    import numpy as np
    keys = CLASSES
    X = pooled(genes, ogs, classes, keys)
    ci = {k: ratio_ci(X, [i], None, args.boot, rng) for i, k in enumerate(keys)}
    ki = {k: i for i, k in enumerate(keys)}
    comps = [
        ("core_internal / outside_internal", [ki["core_stem"], ki["core_int"]], [ki["outside_int"]]),
        ("core_stem / outside_internal", [ki["core_stem"]], [ki["outside_int"]]),
        ("core_stem / core_int", [ki["core_stem"]], [ki["core_int"]]),
        ("core_term / outside_term", [ki["core_term"]], [ki["outside_term"]]),
        ("core_all / outside_all", [ki["core_stem"], ki["core_int"], ki["core_term"]],
         [ki["outside_int"], ki["outside_term"]]),
    ]
    tot = X.sum(axis=0)
    lines.append(f"[{tag}] {len(ogs)} genes")
    for k in keys:
        e, lo, hi = ci[k]
        lines.append(f"  {k:13s} omega {e:.4f} [{lo:.4f}, {hi:.4f}]   N*dN {tot[ki[k], 0]:9.1f}  S*dS {tot[ki[k], 1]:9.1f}")
        rows_out.append([tag, k, len(ogs), f"{tot[ki[k], 0]:.2f}", f"{tot[ki[k], 1]:.2f}", f"{e:.5f}", f"{lo:.5f}", f"{hi:.5f}"])
    for name, a, b in comps:
        e, lo, hi = ratio_ci(X, a, b, args.boot, rng)
        lines.append(f"  ratio {name:33s} {e:.3f} [{lo:.3f}, {hi:.3f}]")
        rows_out.append([tag, "ratio " + name, len(ogs), "", "", f"{e:.5f}", f"{lo:.5f}", f"{hi:.5f}"])
    return X, ci


def cmd_summarize(args):
    import numpy as np
    alns, taxa, root, classes = setup(args)
    write_classes(args, classes)
    genes = load_genes(args)
    if not genes:
        sys.exit("no per-gene results yet (run `run`)")
    rng = np.random.default_rng(args.seed)
    ogs = sorted(genes)
    lines, rows = [], []
    _, ci_all = summarize_set(args, genes, ogs, classes, "all genes", rng, lines, rows)
    mono, ntrees = core_mono_genes(args, taxa)
    sub = [o for o in ogs if o in mono]
    if ntrees and len(sub) >= 50:
        summarize_set(args, genes, sub, classes, f"core monophyletic in gene tree ({len(sub)}/{ntrees})",
                      rng, lines, rows)
    elif ntrees:
        lines.append(f"[core-monophyletic subset] only {len(sub)} genes - skipped")
    with open(os.path.join(args.out, "classes_pooled.tsv"), "w") as fh:
        fh.write("gene_set\tclass\tn_genes\tNdN\tSdS\tomega\tci_low\tci_high\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    # per branch
    bkeys = sorted(classes, key=lambda ts: (CLASSES.index(classes[ts]), len(ts), sorted(ts)))
    Xb = pooled(genes, ogs, classes, bkeys)
    tot = Xb.sum(axis=0)
    brows = []
    for i, ts in enumerate(bkeys):
        e, lo, hi = ratio_ci(Xb, [i], None, args.boot, rng)
        lab = branch_name(ts, taxa)
        brows.append((lab, classes[ts], tot[i, 0], tot[i, 1], e, lo, hi))
    with open(os.path.join(args.out, "branches_pooled.tsv"), "w") as fh:
        fh.write("branch\tclass\tNdN\tSdS\tomega\tci_low\tci_high\n")
        for r in brows:
            fh.write(f"{r[0]}\t{r[1]}\t{r[2]:.2f}\t{r[3]:.2f}\t{r[4]:.5f}\t{r[5]:.5f}\t{r[6]:.5f}\n")
    nfail = len(glob.glob(os.path.join(args.out, "failed", "*.txt")))
    lines.insert(0, f"per-gene free-ratio results: {len(genes)} genes (failed {nfail})")
    lines += concat_lrt(args) or ["(no concat results yet)"]
    with open(os.path.join(args.out, "summary.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join("  " + l for l in lines))
    print(f"  -> {args.out}/classes_pooled.tsv, branches_pooled.tsv, summary.txt")
    plot(args, ci_all, brows)


def branch_name(ts, taxa):
    core = frozenset(t for t in taxa if is_core(t))
    eps = sorted(t.replace("Malus_", "") for t in ts)
    if OUTGROUP in ts:
        return "Pyrus + Malus stem"
    if ts == core:
        return "core stem"
    if len(ts) == 1:
        return "M. " + eps[0]
    if len(ts) > 4:
        others = sorted(t.replace("Malus_", "") for t in ts - core)
        if ts > core:
            return "core + " + ("+".join(others) if len(others) <= 2 else f"{len(others)} outside spp")
        return f"{len(ts)} spp: " + "+".join(e[:4] for e in eps)
    return "+".join(eps)


def plot(args, ci, brows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    col = {"bg": "#8b949e", "outside_int": "#b85c00", "outside_term": "#f0a050",
           "core_stem": "#123f8c", "core_int": "#2a6fdb", "core_term": "#8db4f0"}
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, max(4, 0.22 * len(brows) + 1.2)),
                                 gridspec_kw={"width_ratios": [1, 1.6]})
    ks = [k for k in CLASSES if k != "bg"]
    for y, k in enumerate(reversed(ks)):
        e, lo, hi = ci[k]
        a1.plot([lo, hi], [y, y], color=col[k], lw=2.5, solid_capstyle="round")
        a1.plot(e, y, "o", ms=9, color=col[k], mec="white", mew=1.5, zorder=3)
    a1.set_yticks(range(len(ks)))
    a1.set_yticklabels(list(reversed(ks)), fontsize=9)
    a1.set_xlabel("pooled dN/dS (95% gene-bootstrap CI)", fontsize=9)
    a1.set_title("Branch classes", loc="left", fontsize=10)
    show = [r for r in brows if r[1] != "bg"]
    for y, r in enumerate(reversed(show)):
        a2.plot([r[5], r[6]], [y, y], color=col[r[1]], lw=1.5)
        a2.plot(r[4], y, "o", ms=5, color=col[r[1]], zorder=3)
    a2.set_yticks(range(len(show)))
    a2.set_yticklabels([r[0] for r in reversed(show)], fontsize=7)
    a2.set_xlabel("pooled dN/dS per branch (95% CI)", fontsize=9)
    a2.set_title("Single branches (core unresolved: read as classes)", loc="left", fontsize=10)
    for ax in (a1, a2):
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.grid(axis="x", color="#d0d7de", lw=0.5)
        ax.set_axisbelow(True)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(args.out, f"branch_dnds.{ext}"), dpi=150)
    plt.close(fig)
    print(f"  -> {args.out}/branch_dnds.pdf (+ .png)")


# ------------------------------------------------------------------ heterogeneity
def gene_table(genes, ogs, classes):
    """Per gene: pooled class array X [g, class, 4] + covariates (codons, dS rate, omega)."""
    import numpy as np
    X = pooled(genes, ogs, classes, CLASSES)
    N = np.array([genes[o][0][3] for o in ogs])
    S = np.array([genes[o][0][4] for o in ogs])
    codons = (N + S) / 3
    tot = X.sum(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        ds_rate = tot[:, 1] / S                                   # summed dS over the tree
        w_gene = (tot[:, 0] / tot[:, 2]) / (tot[:, 1] / tot[:, 3])
        bg = X[:, CLASSES.index("bg")]
        w_bg = (bg[:, 0] / bg[:, 2]) / (bg[:, 1] / bg[:, 3])      # Pyrus branch: not part of the contrast
    return X, {"codons": codons, "dS_tree": ds_rate, "omega_Pyrus_branch": w_bg, "omega_gene": w_gene}


def cmd_heterogeneity(args):
    """Is the core-internal / outside-internal shift broad across genes or carried by a few?"""
    import numpy as np
    alns, taxa, root, classes = setup(args)
    genes = load_genes(args)
    if not genes:
        sys.exit("no per-gene results (run `run`)")
    ogs = sorted(genes)
    X, cov = gene_table(genes, ogs, classes)
    ki = {k: i for i, k in enumerate(CLASSES)}
    num, den = [ki["core_stem"], ki["core_int"]], [ki["outside_int"]]
    rng = np.random.default_rng(args.seed)
    rows, lines = [], []

    def add(group, label, mask):
        mask = np.asarray(mask, bool)
        if mask.sum() < args.het_min:
            lines.append(f"  {group:22s} {label:28s} n {int(mask.sum()):5d}  (too few genes)")
            return
        e, lo, hi = ratio_ci(X[mask], num, den, args.boot, rng)
        rows.append((group, label, int(mask.sum()), e, lo, hi))
        lines.append(f"  {group:22s} {label:28s} n {int(mask.sum()):5d}  {e:.3f} [{lo:.3f}, {hi:.3f}]")

    allm = np.ones(len(ogs), bool)
    add("all", "all genes", allm)
    # quantile bins of gene properties
    for name, v in cov.items():
        ok = np.isfinite(v)
        edges = np.quantile(v[ok], np.linspace(0, 1, args.het_bins + 1))
        b = np.clip(np.searchsorted(edges, v, side="right") - 1, 0, args.het_bins - 1)
        for k in range(args.het_bins):
            add(f"bin: {name}", f"Q{k + 1} ({edges[k]:.3g}-{edges[k + 1]:.3g})", ok & (b == k))
    # influence: drop the genes that push the ratio down the most (leave-one-out), and the biggest genes
    sub = X[:, num + den, :]
    T = X.sum(axis=0)

    def r_of(S):
        c = S[..., num, :].sum(axis=-2)
        o = S[..., den, :].sum(axis=-2)
        return ((c[..., 0] / c[..., 2]) / (c[..., 1] / c[..., 3])) / ((o[..., 0] / o[..., 2]) / (o[..., 1] / o[..., 3]))
    r_all = r_of(T)
    with np.errstate(divide="ignore", invalid="ignore"):
        loo = r_of(T[None] - X)
    infl = loo - r_all                                # > 0: the gene pulls the ratio down
    size = sub[:, :, :2].sum(axis=(1, 2))             # expected substitutions on the compared branches
    for frac in (0.01, 0.05, 0.10):
        k = max(1, int(round(frac * len(ogs))))
        add("drop top genes", f"by influence (top {frac:.0%})", ~np.isin(np.arange(len(ogs)), np.argsort(-infl)[:k]))
        add("drop top genes", f"by substitutions (top {frac:.0%})", ~np.isin(np.arange(len(ogs)), np.argsort(-size)[:k]))
    # core-monophyletic subset vs the rest
    mono, ntrees = core_mono_genes(args, taxa)
    if ntrees:
        m = np.array([o in mono for o in ogs])
        add("gene tree", "core monophyletic", m)
        add("gene tree", "core NOT monophyletic", ~m)
        lines.append("  gene properties (median), core monophyletic vs not:")
        for name, v in cov.items():
            lines.append(f"    {name:20s} {np.nanmedian(v[m]):.4g} vs {np.nanmedian(v[~m]):.4g}")
    # per-gene direction (noisy; calibrate with 03_branch_dnds_simulation.py null simulation)
    c = X[:, num, :].sum(axis=1)
    o = X[:, den, :].sum(axis=1)
    okd = (c[:, 1] > 0) & (o[:, 1] > 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        wc = (c[:, 0] / c[:, 2]) / (c[:, 1] / c[:, 3])
        wo = (o[:, 0] / o[:, 2]) / (o[:, 1] / o[:, 3])
    lower, higher = int(np.sum(okd & (wc < wo))), int(np.sum(okd & (wc > wo)))
    from scipy.stats import binomtest
    p = binomtest(lower, lower + higher).pvalue if lower + higher else float("nan")
    lines.append(f"  per-gene direction (genes with dS > 0 on both): core lower in {lower}, higher in {higher} "
                 f"({lower / max(1, lower + higher):.1%}; sign test p {p:.3g}) - noisy, compare with 03_branch_dnds_simulation.py null")
    lines.append(f"  influence: the most influential single gene moves the ratio by {infl.max():+.4f}; "
                 f"top 1% together carry {np.sort(size)[::-1][:max(1, len(ogs) // 100)].sum() / size.sum():.1%} of the substitutions")
    out = os.path.join(args.out, "heterogeneity.tsv")
    with open(out, "w") as fh:
        fh.write("group\tset\tn_genes\tratio_core_internal_over_outside_internal\tci_low\tci_high\n")
        for r in rows:
            fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.5f}\t{r[4]:.5f}\t{r[5]:.5f}\n")
        fh.write(f"# per-gene direction: core lower {lower}, higher {higher}, sign test p {p:.4g}\n")
    with open(os.path.join(args.out, "per_gene_contrast.tsv"), "w") as fh:
        fh.write("og\tcodons\tdS_tree\tomega_Pyrus_branch\tomega_gene\tomega_core_internal\tomega_outside_internal\tinfluence\n")
        for i, og in enumerate(ogs):
            fh.write(f"{og}\t{cov['codons'][i]:.0f}\t{cov['dS_tree'][i]:.5f}\t{cov['omega_Pyrus_branch'][i]:.5f}\t"
                     f"{cov['omega_gene'][i]:.5f}\t{wc[i]:.5f}\t{wo[i]:.5f}\t{infl[i]:.6f}\n")
    print("  core internal (incl. stem) / outside internal, 95% gene-bootstrap CI:")
    print("\n".join(lines))
    print(f"  -> {out}, {args.out}/per_gene_contrast.tsv")
    with open(os.path.join(args.out, "heterogeneity.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    plot_het(args, rows, r_all)


def plot_het(args, rows, r_all):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7.5, 0.26 * len(rows) + 1.4))
    groups = []
    for y, r in enumerate(reversed(rows)):
        if r[0] not in groups:
            groups.append(r[0])
        col = "#2a6fdb" if r[5] < 1 else "#8b949e"
        ax.plot([r[4], r[5]], [y, y], color=col, lw=2, solid_capstyle="round")
        ax.plot(r[3], y, "o", ms=6, color=col, mec="white", mew=1, zorder=3)
    ax.axvline(1, color="#8b949e", ls=":", lw=1)
    ax.axvline(r_all, color="#1f2328", lw=1)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([f"{r[0]}: {r[1]}  (n={r[2]})" for r in reversed(rows)], fontsize=7)
    ax.set_xlabel("dN/dS ratio, core internal (incl. stem) / outside internal (95% gene-bootstrap CI)", fontsize=8)
    ax.set_title("Is the shift broad across genes?  blue = CI below 1", loc="left", fontsize=9)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(args.out, f"heterogeneity.{ext}"), dpi=150)
    plt.close(fig)
    print(f"  -> {args.out}/heterogeneity.pdf (+ .png)")


# ------------------------------------------------------------------ background
def go_background(args):
    check_codeml(args)
    logdir = os.path.join(args.out, "logs")
    os.makedirs(logdir, exist_ok=True)
    log = os.path.join(logdir, f"{args.step}_{time.strftime('%Y%m%d_%H%M%S')}.log")
    for old in glob.glob(os.path.join(logdir, f"{args.step}.*")):
        if old.endswith((".running", ".done", ".failed")):
            os.remove(old)
    cmd = [sys.executable, "-u", os.path.abspath(__file__)] + sys.argv[1:] + ["--fg", "--log", log]
    with open(log, "w") as fh:
        p = subprocess.Popen(cmd, stdout=fh, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                             start_new_session=True, cwd=os.getcwd())
    print(f"'{args.step}' running in the background (PID {p.pid}); safe to log out. Rerun the same "
          f"command to resume.\n  follow:  tail -f {log}\n"
          f"  status:  ls {logdir}/{args.step}.*   (.running -> .done or .failed)\n  stop:    kill -- -{p.pid}")


def run_step(args, fn):
    if not args.log:
        return fn(args)
    stem = os.path.join(os.path.dirname(args.log), args.step)
    with open(stem + ".running", "w") as fh:
        fh.write(f"{os.getpid()}\t{args.log}\n")
    print(f"[{time.strftime('%F %T')}] start {args.step}: {' '.join(sys.argv)}", flush=True)
    ok = False
    try:
        fn(args)
        ok = True
    finally:
        os.remove(stem + ".running")
        with open(stem + (".done" if ok else ".failed"), "w") as fh:
            fh.write(f"{time.strftime('%F %T')}\t{args.log}\n")
        print(f"[{time.strftime('%F %T')}] {'DONE' if ok else 'FAILED'} {args.step}", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["run", "concat", "summarize", "heterogeneity"])
    ap.add_argument("--base", default=".")
    ap.add_argument("--alndir", default="possel/aln", help="codon alignments from 01_codon_alignments.py")
    ap.add_argument("--genetrees", default="possel/trees", help="24 gene trees (*.nodes.json) for the robustness subset")
    ap.add_argument("--species-tree", default="tree/concat.treefile")
    ap.add_argument("--out", default="branchdnds")
    ap.add_argument("--codeml", default=shutil.which("codeml") or "codeml")
    ap.add_argument("--method", type=int, default=1, choices=[0, 1],
                    help="codeml method: 1 = one branch at a time (faster for many branches), 0 = simultaneous")
    ap.add_argument("--threads", type=int, default=max(1, min(24, (os.cpu_count() or 4) - 3)))
    ap.add_argument("--max-genes", type=int, default=0, help="run: pilot on the first N genes")
    ap.add_argument("--concat-genes", type=int, default=0, help="concat: random subset of N genes (0 = all)")
    ap.add_argument("--models", default="all", help="concat: comma list of " + ",".join(MODELS))
    ap.add_argument("--force", action="store_true", help="concat: rerun finished models")
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--het-bins", type=int, default=4, help="heterogeneity: quantile bins per gene property")
    ap.add_argument("--het-min", type=int, default=30, help="heterogeneity: min genes per set")
    ap.add_argument("--fg", action="store_true", help="run in the foreground")
    ap.add_argument("--log", help=argparse.SUPPRESS)
    args = ap.parse_args()
    args.base = os.path.abspath(args.base)
    args.out = os.path.join(args.base, args.out)
    if not os.path.isabs(args.species_tree):
        args.species_tree = os.path.join(args.base, args.species_tree)
    os.makedirs(args.out, exist_ok=True)
    fn = {"run": cmd_run, "concat": cmd_concat, "summarize": cmd_summarize,
          "heterogeneity": cmd_heterogeneity}[args.step]
    if args.step in ("run", "concat") and not args.fg:
        go_background(args)
    else:
        run_step(args, fn)


if __name__ == "__main__":
    main()
