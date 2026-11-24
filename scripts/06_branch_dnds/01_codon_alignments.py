#!/usr/bin/env python3
"""
01_codon_alignments.py - codon alignments and gene trees of the single-copy orthogroups of the 19 reference genomes
(18 Malus + Pyrus; input of 02_branch_dnds.py), with a test for episodic positive selection (HyPhy BUSTED/aBSREL).
Only the alignments and gene trees are used in the paper.

Used for: codon alignments and gene trees for 02_branch_dnds.py (Supplementary methods: branch-specific divergence).

  run        per orthogroup: codon alignment -> gene tree -> HyPhy BUSTED[S] (gene-wide test:
             positive selection on any branch) -> aBSREL (which branches) for BUSTED candidates.
             BACKGROUND by default (log category/../possel/logs/, status run.running -> .done/.failed),
             resumable: finished orthogroups are skipped, so rerun the same command after a crash.
  summarize  tables + figure from the JSON results (fast, foreground)
  go         GO enrichment of the BUSTED hits (Fisher exact, BH), eggNOG annotation from 02_orthogroups_constraint_go.py emapper
  inspect    per-hit report: gene description, branches, private amino-acid changes of the species
             on terminal-branch hits and whether they cluster (clustered = likely annotation error)

Run from the working directory. Inputs (from 01_species_tree.py extract and 02_orthogroups_constraint_go.py orthofinder):
  tree/<species>.cds.fna        longest valid CDS per gene (gene IDs = OrthoFinder gene IDs)
  category/Orthogroups.tsv      OrthoFinder orthogroups (19 species incl. Pyrus)

Per orthogroup (single-copy in >= --min-taxa species; default all 19, Pyrus required):
  1. align     translate, MAFFT (--auto) on proteins, back-translate to codons.
               Masking: codons where a sequence differs at the amino-acid level from the majority in
               >= --mask-diff of --mask-window codons are set to gaps (misannotated exons, frame
               errors, misalignment = the main source of false positives in branch-site tests).
               Codon columns with > --max-gap gaps removed; alignments < --min-codons dropped.
  2. tree      IQ-TREE gene tree (GTR+G4) on the codon alignment, rooted on Pyrus; internal nodes
               named N1, N2, ... Each gene is tested on its OWN tree: with the near-star, partly
               hybrid core, running discordant genes on the species tree creates false positives
               (hemiplasy). --tree species uses the species tree (--species-tree) instead.
  3. BUSTED    HyPhy BUSTED with synonymous rate variation (default in HyPhy >= 2.5);
               --error-sink adds BUSTED-E's misalignment rate class (recommended, HyPhy >= 2.5.62),
               --multiple-hits Double+Triple for BUSTED-MH.
  4. aBSREL    branch-level test on all branches, only for genes with BUSTED p < --absrel-p
               (default 0.05), because aBSREL on every gene costs ~5x more time.

Branches are labelled by the tips below them (tree rooted on Pyrus): species name for terminal
branches; "core stem" = exactly the 10 core species; "clade VII stem" (coronaria, ioensis, doumeri),
"clade VI stem", "coronaria+ioensis", "fusca+komarovii"; other internal branches by tip list.
Groups as in 02_orthogroups_constraint_go.py (tree grouping; fusca outside the core).

Power: within-Malus branches are short (apple-pear dS ~0.06), so few substitutions per branch ->
expect few hits, mostly on longer branches (Pyrus, Malus stem, clade VII, core stem). A missing hit
is not evidence for absence of selection. Domestication (domestica vs sylvestris/sieversii) is too
recent for fixed differences -> needs population data, not this test.

Examples
  python3 01_codon_alignments.py run --hyphy hyphy \\
          --iqtree iqtree3 --max-genes 100     # pilot + timing
  python3 01_codon_alignments.py run --hyphy ... --iqtree ...                       # all genes
  python3 01_codon_alignments.py summarize
  python3 01_codon_alignments.py go

Outputs (possel/): aln/, trees/, busted/, absrel/ (per orthogroup), busted.tsv, absrel_branches.tsv,
branch_summary.tsv, go_enrichment.tsv, possel_branches.pdf/.png, summary.txt
"""
import argparse
import csv
import glob
import importlib.util
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed

HERE = os.path.dirname(os.path.abspath(__file__))
OUTGROUP_DEFAULT = "Pyrus_betulifolia"
NAMED_CLADES = {  # frozenset of species epithets -> label
    frozenset({"coronaria", "ioensis", "doumeri"}): "clade VII stem",
    frozenset({"coronaria", "ioensis"}): "coronaria+ioensis",
    frozenset({"honanensis", "ombrophila", "yunnanensis"}): "clade VI stem",
    frozenset({"ombrophila", "yunnanensis"}): "ombrophila+yunnanensis",
    frozenset({"fusca", "komarovii"}): "fusca+komarovii",
    frozenset({"domestica", "sylvestris"}): "domestica+sylvestris",
}


def load_16():
    p = os.path.join(HERE, "../02_gene_sets/02_orthogroups_constraint_go.py")
    if not os.path.exists(p):
        sys.exit(f"needs 02_orthogroups_constraint_go.py next to this script ({p})")
    spec = importlib.util.spec_from_file_location("cat16", p)
    m = importlib.util.module_from_spec(spec)
    sys.modules["cat16"] = m
    spec.loader.exec_module(m)
    return m


M16 = load_16()
read_fasta, read_orthogroups, bh = M16.read_fasta, M16.read_orthogroups, M16.bh
CORE_CLADES, CLADE = M16.CORE_CLADES, M16.CLADE

# ------------------------------------------------------------------ genetic code
BASES = "TCAG"
CODONS = [a + b + c for a in BASES for b in BASES for c in BASES]
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODE = dict(zip(CODONS, AA))
STOPS = {c for c in CODONS if CODE[c] == "*"}


def translate(cds):
    return "".join(CODE.get(cds[i:i + 3], "X") for i in range(0, len(cds) - 2, 3))


def write_fasta(path, seqs):
    with open(path, "w") as fh:
        for k, s in seqs.items():
            fh.write(f">{k}\n{s}\n")


# ------------------------------------------------------------------ alignment
def mask_and_trim(aln, cfg):
    """aln: {sp: codon-aligned seq}. Returns (trimmed aln, n masked codons)."""
    taxa = list(aln)
    L = len(aln[taxa[0]]) // 3
    cod = {t: [aln[t][3 * i:3 * i + 3] for i in range(L)] for t in taxa}
    aa = {t: [CODE.get(c, "-" if c == "---" else "X") for c in cod[t]] for t in taxa}
    # majority amino acid per column (gaps ignored)
    maj = []
    for i in range(L):
        cnt = Counter(aa[t][i] for t in taxa if aa[t][i] not in "-X")
        maj.append(cnt.most_common(1)[0][0] if cnt else "-")
    masked = 0
    w, kmax = cfg["mask_window"], cfg["mask_diff"]
    if w > 0 and L >= w:
        for t in taxa:
            diff = [1 if aa[t][i] not in "-X" and maj[i] != "-" and aa[t][i] != maj[i] else 0
                    for i in range(L)]
            bad = [False] * L
            s = sum(diff[:w])
            for start in range(0, L - w + 1):
                if start > 0:
                    s += diff[start + w - 1] - diff[start - 1]
                if s >= kmax:
                    for i in range(start, start + w):
                        bad[i] = True
            for i in range(L):
                if bad[i] and cod[t][i] != "---":
                    cod[t][i] = "---"
                    masked += 1
    keep = [i for i in range(L)
            if sum(cod[t][i] == "---" for t in taxa) / len(taxa) <= cfg["max_gap"]]
    return {t: "".join(cod[t][i] for i in keep) for t in taxa}, masked


def align_og(og, raw, cfg):
    """raw: {species: CDS}. Writes aln/OG.fna; returns dict or raises."""
    prot, cds = {}, {}
    for sp, s in raw.items():
        s = s.upper()
        if len(s) % 3:
            continue
        if s[-3:] in STOPS:
            s = s[:-3]
        p = translate(s)
        if "*" in p or len(p) < 50:
            continue
        prot[sp], cds[sp] = p, s
    if len(prot) < cfg["min_taxa"] or cfg["outgroup"] not in prot:
        raise RuntimeError(f"only {len(prot)} valid sequences (or no outgroup)")
    tmp = os.path.join(cfg["out"], "tmp", f"{og}.faa")
    write_fasta(tmp, prot)
    r = subprocess.run([cfg["mafft"], "--auto", "--quiet", "--thread", "1", tmp], capture_output=True, text=True)
    os.remove(tmp)
    if r.returncode != 0:
        raise RuntimeError(f"mafft failed: {r.stderr[-200:]}")
    alnp, name = {}, None
    for line in r.stdout.splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            alnp[name] = []
        elif name:
            alnp[name].append(line.strip().upper())
    codon = {}
    for sp, chunks in alnp.items():
        ap, s, i, out = "".join(chunks), cds[sp], 0, []
        for a in ap:
            if a == "-":
                out.append("---")
            else:
                out.append(s[i:i + 3])
                i += 3
        codon[sp] = "".join(out)
    trimmed, masked = mask_and_trim(codon, cfg)
    n_cod = len(next(iter(trimmed.values()))) // 3
    if n_cod < cfg["min_codons"]:
        raise RuntimeError(f"{n_cod} codons after trimming (< {cfg['min_codons']})")
    write_fasta(os.path.join(cfg["out"], "aln", f"{og}.fna"), trimmed)
    return {"n_taxa": len(trimmed), "codons": n_cod, "masked_codons": masked}


# ------------------------------------------------------------------ trees
def label_tree(tree_path, out_nwk, out_nodes, outgroup, groups):
    from Bio import Phylo
    t = Phylo.read(tree_path, "newick")
    tips = {c.name for c in t.get_terminals()}
    if outgroup in tips:
        t.root_with_outgroup(outgroup)
    k = 0
    nodes = {}
    for c in t.find_clades(order="preorder"):
        c.confidence = None
        if not c.is_terminal():
            if c == t.root:
                c.name = None
                continue
            k += 1
            c.name = f"N{k}"
        nodes[c.name] = sorted(x.name for x in c.get_terminals())
    Phylo.write(t, out_nwk, "newick", plain=False)
    # Bio.Phylo writes branch lengths as 0.00000 with format_branch_length; fine for HyPhy
    with open(out_nodes, "w") as fh:
        json.dump(nodes, fh)
    return nodes


def species_tree_for(og, aln_taxa, cfg):
    from Bio import Phylo
    t = Phylo.read(cfg["species_tree"], "newick")
    for tip in list(t.get_terminals()):
        if tip.name not in aln_taxa:
            t.prune(tip)
    p = os.path.join(cfg["out"], "trees", f"{og}.raw.nwk")
    Phylo.write(t, p, "newick")
    return p


def tree_og(og, cfg):
    aln = os.path.join(cfg["out"], "aln", f"{og}.fna")
    if cfg["tree_mode"] == "species":
        raw = species_tree_for(og, set(read_fasta(aln)), cfg)
    else:
        pre = os.path.join(cfg["out"], "trees", og)
        r = subprocess.run([cfg["iqtree"], "-s", aln, "-m", "GTR+G4", "-T", "1", "--prefix", pre,
                            "-redo", "-quiet"], capture_output=True, text=True)
        raw = pre + ".treefile"
        if r.returncode != 0 or not os.path.exists(raw):
            raise RuntimeError(f"iqtree failed: {(r.stdout + r.stderr)[-200:]}")
        for ext in (".log", ".iqtree", ".bionj", ".mldist", ".ckp.gz", ".model.gz", ".uniqueseq.phy"):
            if os.path.exists(pre + ext):
                os.remove(pre + ext)
    label_tree(raw, os.path.join(cfg["out"], "trees", f"{og}.nwk"),
               os.path.join(cfg["out"], "trees", f"{og}.nodes.json"), cfg["outgroup"], cfg["groups"])


# ------------------------------------------------------------------ HyPhy
def run_hyphy(method, og, cfg, extra):
    aln = os.path.join(cfg["out"], "aln", f"{og}.fna")
    nwk = os.path.join(cfg["out"], "trees", f"{og}.nwk")
    out = os.path.join(cfg["out"], method, f"{og}.json")
    part = out + ".part"   # HyPhy creates the file early and fills it at the end -> rename only when complete
    cmd = [cfg["hyphy"], method, "--alignment", aln, "--tree", nwk, "--output", part] + extra
    env = dict(os.environ, OMP_NUM_THREADS="1")
    r = subprocess.run(cmd, capture_output=True, text=True, env=env, cwd=os.path.join(cfg["out"], "tmp"))
    ok = False
    if r.returncode == 0 and os.path.exists(part):
        try:
            with open(part) as fh:
                json.load(fh)
            ok = True
        except json.JSONDecodeError:
            pass
    if not ok:
        raise RuntimeError(f"hyphy {method} failed: {(r.stdout + r.stderr)[-300:]}")
    os.replace(part, out)
    for leftover in glob.glob(aln + "*.json"):
        os.remove(leftover)
    return out


def busted_p(path):
    with open(path) as fh:
        d = json.load(fh)
    return float(d["test results"]["p-value"])


def process_og(og, cfg):
    """Full pipeline for one orthogroup; every stage skipped if its output exists."""
    t0 = time.time()
    res = {"og": og}
    try:
        aln = os.path.join(cfg["out"], "aln", f"{og}.fna")
        if not os.path.exists(aln):
            raw = read_fasta(os.path.join(cfg["out"], "raw", f"{og}.fna"))
            res.update(align_og(og, raw, cfg))
        if not os.path.exists(os.path.join(cfg["out"], "trees", f"{og}.nwk")):
            tree_og(og, cfg)
        bj = os.path.join(cfg["out"], "busted", f"{og}.json")
        if not os.path.exists(bj):
            run_hyphy("busted", og, cfg, cfg["busted_extra"])
        p = busted_p(bj)
        res["busted_p"] = p
        aj = os.path.join(cfg["out"], "absrel", f"{og}.json")
        if p < cfg["absrel_p"] and not os.path.exists(aj):
            run_hyphy("absrel", og, cfg, cfg["absrel_extra"])
        res["status"] = "ok"
    except Exception as e:
        res["status"] = f"failed: {e}"
        with open(os.path.join(cfg["out"], "failed", f"{og}.txt"), "w") as fh:
            fh.write(str(e) + "\n")
    res["sec"] = round(time.time() - t0, 1)
    return res


# ------------------------------------------------------------------ run
def species_all(args):
    sps = M16.species_list(args)
    if args.outgroup not in sps:
        sps.append(args.outgroup)
    return sps


def select_ogs(args, sps):
    ogs = read_orthogroups(os.path.join(args.base, args.ogfile))
    need = args.min_taxa if args.min_taxa else len(sps)
    sel = {}
    for og, d in ogs.items():
        present = [sp for sp in sps if len(d.get(sp, [])) == 1]
        if any(len(d.get(sp, [])) > 1 for sp in sps):
            continue
        if args.outgroup in present and len(present) >= need:
            sel[og] = {sp: d[sp][0] for sp in present}
    return sel, need


def cfg_from(args, sps, need):
    groups = {}
    for sp in sps:
        cl = CLADE.get(sp.replace("Malus_", ""))
        if cl:
            groups[sp] = "core" if cl in CORE_CLADES else "outside"
    return {
        "out": args.out, "mafft": args.mafft, "iqtree": args.iqtree, "hyphy": args.hyphy,
        "outgroup": args.outgroup, "groups": groups, "min_taxa": need,
        "mask_window": args.mask_window, "mask_diff": args.mask_diff, "max_gap": args.max_gap,
        "min_codons": args.min_codons, "absrel_p": args.absrel_p, "tree_mode": args.tree,
        "species_tree": args.species_tree,
        "busted_extra": (["--error-sink", "Yes"] if args.error_sink else [])
        + (["--multiple-hits", args.multiple_hits] if args.multiple_hits != "None" else []),
        "absrel_extra": ["--branches", "All"]
        + (["--multiple-hits", args.multiple_hits] if args.multiple_hits != "None" else []),
    }


def tool_check(args):
    for name, path in (("mafft", args.mafft), ("iqtree", args.iqtree), ("hyphy", args.hyphy)):
        if name == "iqtree" and args.tree == "species":
            continue
        if not (shutil.which(path) or os.path.exists(path)):
            sys.exit(f"{name} not found: {path} (pass --{name} /path/to/{name})")
    r = subprocess.run([args.hyphy, "--version"], capture_output=True, text=True)
    v = (r.stdout + r.stderr).strip().splitlines()
    print(f"  {v[0] if v else 'hyphy ?'}")
    if args.error_sink:
        m = re.search(r"(\d+)\.(\d+)\.(\d+)", v[0] if v else "")
        if m and tuple(map(int, m.groups())) < (2, 5, 62):
            sys.exit("--error-sink needs HyPhy >= 2.5.62; update HyPhy or pass --no-error-sink")
    if args.tree == "species" and not (args.species_tree and os.path.exists(args.species_tree)):
        sys.exit("--tree species needs --species-tree FILE")


def cmd_run(args):
    tool_check(args)
    sps = species_all(args)
    sel, need = select_ogs(args, sps)
    print(f"  {len(sel)} orthogroups single-copy in >= {need}/{len(sps)} species incl. {args.outgroup}")
    for d in ("raw", "aln", "trees", "busted", "absrel", "failed", "tmp"):
        os.makedirs(os.path.join(args.out, d), exist_ok=True)
    ogs = sorted(sel)
    if args.max_genes:
        ogs = ogs[:args.max_genes]
        print(f"  --max-genes {args.max_genes}: running the first {len(ogs)} orthogroups (pilot)")
    # write raw CDS per orthogroup once (workers read small files)
    todo_raw = [og for og in ogs if not os.path.exists(os.path.join(args.out, "raw", f"{og}.fna"))]
    if todo_raw:
        cds = {}
        for sp in sps:
            f = os.path.join(args.base, args.treedir, f"{sp}.cds.fna")
            if not os.path.exists(f):
                sys.exit(f"missing {f} (run 01_species_tree.py extract)")
            cds[sp] = read_fasta(f)
        for og in todo_raw:
            write_fasta(os.path.join(args.out, "raw", f"{og}.fna"),
                        {sp: cds[sp][g] for sp, g in sel[og].items() if g in cds[sp]})
        print(f"  wrote {len(todo_raw)} raw CDS files")
    for f in glob.glob(os.path.join(args.out, "failed", "*.txt")):
        os.remove(f)   # retry earlier failures
    cfg = cfg_from(args, sps, need)
    done = sum(os.path.exists(os.path.join(args.out, "busted", f"{og}.json")) for og in ogs)
    print(f"  {done}/{len(ogs)} already have BUSTED results (skipped where complete)", flush=True)
    t0, n, nfail = time.time(), 0, 0
    with ProcessPoolExecutor(max_workers=args.threads) as ex:
        futs = {ex.submit(process_og, og, cfg): og for og in ogs}
        for f in as_completed(futs):
            r = f.result()
            n += 1
            nfail += r["status"] != "ok"
            if n % 25 == 0 or n == len(ogs):
                el = time.time() - t0
                print(f"    {n}/{len(ogs)} done, {nfail} failed, {el / 60:.1f} min elapsed, "
                      f"~{el / n * (len(ogs) - n) / 60:.0f} min left", flush=True)
    print(f"  finished: {n - nfail} ok, {nfail} failed (reasons in {args.out}/failed/)")
    cmd_summarize(args)


# ------------------------------------------------------------------ summarize
def branch_label(tips, groups, outgroup, all_malus):
    eps = frozenset(t.replace("Malus_", "") for t in tips)
    core = {s for s, g in groups.items() if g == "core"}
    if len(tips) == 1:
        t = tips[0]
        kind = "terminal (outgroup)" if t == outgroup else f"terminal ({groups.get(t, '?')})"
        return t.replace("Malus_", "M. "), kind
    ts = set(tips)
    if ts == all_malus:
        return "Malus stem", "backbone"
    if ts == core:
        return "core stem", "core stem"
    if eps in NAMED_CLADES:
        return NAMED_CLADES[eps], "internal"
    if core and ts < core:
        return "core: " + "+".join(sorted(eps)), "within core"
    if core and ts > core:
        return "core + " + "+".join(sorted(e for e in eps if f"Malus_{e}" not in core)), "backbone"
    return "+".join(sorted(eps)), "internal"


def busted_detail(path):
    with open(path) as fh:
        d = json.load(fh)
    out = {"p": float(d["test results"]["p-value"]), "LRT": d["test results"].get("LRT")}
    try:
        rd = d["fits"]["Unconstrained model"]["Rate Distributions"]["Test"]
        top = rd[str(max(int(k) for k in rd))]
        out["omega_max"], out["omega_max_prop"] = top["omega"], top["proportion"]
    except (KeyError, ValueError):
        out["omega_max"] = out["omega_max_prop"] = float("nan")
    return out


def absrel_branches(path):
    with open(path) as fh:
        d = json.load(fh)
    ba = d["branch attributes"]["0"]
    rows = []
    for name, a in ba.items():
        if "Corrected P-value" not in a:
            continue
        rows.append((name, float(a["Corrected P-value"]), float(a.get("Uncorrected P-value", float("nan")))))
    return rows


def cmd_summarize(args):
    sps = species_all(args)
    cfg = cfg_from(args, sps, 0)
    groups = cfg["groups"]
    all_malus = {s for s in sps if s != args.outgroup}
    ogs = read_orthogroups(os.path.join(args.base, args.ogfile))
    ref = args.ref
    bfiles = sorted(glob.glob(os.path.join(args.out, "busted", "*.json")))
    if not bfiles:
        sys.exit("no BUSTED results yet")
    rows = []
    for f in bfiles:
        og = os.path.basename(f)[:-5]
        try:
            b = busted_detail(f)
        except (ValueError, KeyError, json.JSONDecodeError):
            continue
        aln = read_fasta(os.path.join(args.out, "aln", f"{og}.fna"))
        rows.append(dict(og=og, ref_gene=(ogs.get(og, {}).get(ref) or ["-"])[0],
                         n_taxa=len(aln), codons=len(next(iter(aln.values()))) // 3, **b))
    q = bh([r["p"] for r in rows])
    for r, qq in zip(rows, q):
        r["q"] = qq
    rows.sort(key=lambda r: r["p"])
    os.makedirs(args.out, exist_ok=True)
    with open(os.path.join(args.out, "busted.tsv"), "w") as fh:
        fh.write("og\tref_gene\tn_taxa\tcodons\tomega_max\tomega_max_prop\tLRT\tp\tq\n")
        for r in rows:
            fh.write(f"{r['og']}\t{r['ref_gene']}\t{r['n_taxa']}\t{r['codons']}\t{r['omega_max']:.3g}\t"
                     f"{r['omega_max_prop']:.3g}\t{r['LRT']}\t{r['p']:.4g}\t{r['q']:.4g}\n")
    sig = {r["og"] for r in rows if r["q"] < args.q}
    # aBSREL
    brows = []
    for f in sorted(glob.glob(os.path.join(args.out, "absrel", "*.json"))):
        og = os.path.basename(f)[:-5]
        nodes_f = os.path.join(args.out, "trees", f"{og}.nodes.json")
        nodes = json.load(open(nodes_f)) if os.path.exists(nodes_f) else {}
        try:
            br = absrel_branches(f)
        except (ValueError, KeyError, json.JSONDecodeError):
            continue
        for name, pc, pu in br:
            tips = nodes.get(name) or ([name] if name in sps else None)
            if tips is None:   # HyPhy may rename internal nodes; match case-insensitively
                hit = [v for k, v in nodes.items() if k and k.lower() == name.lower()]
                tips = hit[0] if hit else [name]
            lab, kind = branch_label(tips, groups, args.outgroup, all_malus)
            brows.append(dict(og=og, branch=name, label=lab, kind=kind, n_tips=len(tips),
                              p_holm=pc, p_raw=pu, busted_sig=og in sig))
    with open(os.path.join(args.out, "absrel_branches.tsv"), "w") as fh:
        fh.write("og\tbranch\tlabel\tkind\tn_tips\tp_holm_within_gene\tp_raw\tbusted_q_sig\n")
        for r in sorted(brows, key=lambda r: r["p_holm"]):
            fh.write(f"{r['og']}\t{r['branch']}\t{r['label']}\t{r['kind']}\t{r['n_tips']}\t"
                     f"{r['p_holm']:.4g}\t{r['p_raw']:.4g}\t{r['busted_sig']}\n")
    # branch summary: genes with BUSTED q < args.q and aBSREL Holm p < 0.05 on that branch
    cnt, tested = Counter(), Counter()
    kinds = {}
    for r in brows:
        tested[r["label"]] += 1
        kinds[r["label"]] = r["kind"]
        if r["busted_sig"] and r["p_holm"] < 0.05:
            cnt[r["label"]] += 1
    with open(os.path.join(args.out, "branch_summary.tsv"), "w") as fh:
        fh.write("label\tkind\tgenes_selected\tgenes_tested_with_absrel\n")
        for lab, n in sorted(tested.items(), key=lambda kv: (-cnt[kv[0]], kv[0])):
            fh.write(f"{lab}\t{kinds[lab]}\t{cnt[lab]}\t{n}\n")
    nfail = len(glob.glob(os.path.join(args.out, "failed", "*.txt")))
    absrel_genes = len({r['og'] for r in brows})
    lines = [f"genes with BUSTED result: {len(rows)} (failed: {nfail})",
             f"BUSTED p < 0.05: {sum(r['p'] < 0.05 for r in rows)}; "
             f"q < {args.q}: {len(sig)} (BH across genes)",
             f"aBSREL run on {absrel_genes} genes (BUSTED p < {args.absrel_p})",
             f"branch hits (BUSTED q < {args.q} and aBSREL Holm p < 0.05): {sum(cnt.values())} "
             f"in {len({r['og'] for r in brows if r['busted_sig'] and r['p_holm'] < 0.05})} genes",
             "top branches: " + ", ".join(f"{k} {v}" for k, v in cnt.most_common(8))]
    with open(os.path.join(args.out, "summary.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join("  " + l for l in lines))
    print(f"  -> {args.out}/busted.tsv, absrel_branches.tsv, branch_summary.tsv, summary.txt")
    if cnt:
        plot_branches(args, cnt, tested, kinds)


def plot_branches(args, cnt, tested, kinds):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    labs = [l for l, _ in cnt.most_common(25)]
    col = {"core stem": "#2a6fdb", "within core": "#2a6fdb", "terminal (core)": "#2a6fdb",
           "terminal (outside)": "#d9730d", "internal": "#d9730d"}
    fig, ax = plt.subplots(figsize=(7, max(2.5, 0.3 * len(labs) + 1)))
    for y, l in enumerate(reversed(labs)):
        ax.barh(y, cnt[l], color=col.get(kinds[l], "#8b949e"), height=0.7)
        ax.text(cnt[l] + 0.1, y, f"{cnt[l]} / {tested[l]}", va="center", fontsize=8, color="#1f2328")
    ax.set_yticks(range(len(labs)))
    ax.set_yticklabels(list(reversed(labs)), fontsize=8)
    ax.set_xlabel(f"genes with positive selection on the branch (BUSTED q < {args.q}, aBSREL p < 0.05)",
                  fontsize=8)
    ax.set_title("Branches with episodic positive selection  (blue: core, orange: outside, grey: other)",
                 loc="left", fontsize=9)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(args.out, f"possel_branches.{ext}"), dpi=150)
    plt.close(fig)
    print(f"  -> {args.out}/possel_branches.pdf (+ .png)")


# ------------------------------------------------------------------ GO
def cmd_go(args):
    from scipy.stats import fisher_exact
    bt = os.path.join(args.out, "busted.tsv")
    if not os.path.exists(bt):
        sys.exit("run summarize first")
    rows = list(csv.DictReader(open(bt), delimiter="\t"))
    gene_go = {}
    hdr = None
    with open(args.annotations) as fh:
        for line in fh:
            if line.startswith("#query"):
                hdr = line.lstrip("#").rstrip("\n").split("\t")
            elif hdr and not line.startswith("#"):
                r = dict(zip(hdr, line.rstrip("\n").split("\t")))
                gos = [g for g in r.get("GOs", "-").split(",") if g.startswith("GO:")]
                if gos:
                    gene_go[r["query"]] = set(gos)
    names = {}
    if args.obo and os.path.exists(args.obo):
        cur = None
        for line in open(args.obo):
            if line.startswith("id: GO:"):
                cur = line[4:].strip()
            elif line.startswith("name: ") and cur:
                names[cur] = line[6:].strip()
                cur = None
    clean = M16.clean_id
    univ = {}
    for r in rows:
        g = r["ref_gene"]
        gos = gene_go.get(g) or gene_go.get(clean(g))
        if gos:
            univ[r["og"]] = (gos, float(r["q"]) < args.q)
    n_hit = sum(h for _, h in univ.values())
    print(f"  {len(univ)}/{len(rows)} tested genes have GO terms ({args.annotations}); {n_hit} BUSTED hits among them")
    if len(univ) < 0.5 * len(rows):
        print("  NOTE: low coverage - 16 emapper annotated only its own tested set; rerun "
              "`16 emapper --emapper-all` for all domestica proteins")
    if n_hit < 3:
        print("  too few hits for an enrichment test")
        return
    term_genes = defaultdict(set)
    for og, (gos, _) in univ.items():
        for t in gos:
            term_genes[t].add(og)
    hits = {og for og, (_, h) in univ.items() if h}
    res = []
    for t, gs in term_genes.items():
        if len(gs) < args.go_min or len(gs) > 0.5 * len(univ):
            continue
        a = len(gs & hits)
        b = len(gs) - a
        c = len(hits) - a
        d = len(univ) - a - b - c
        p = fisher_exact([[a, b], [c, d]], alternative="greater")[1]
        res.append([t, names.get(t, ""), len(gs), a, a / max(1, len(gs)) / (len(hits) / len(univ)), p])
    q = bh([r[-1] for r in res]) if res else []
    res = sorted([r + [qq] for r, qq in zip(res, q)], key=lambda r: r[5])
    out = os.path.join(args.out, "go_enrichment.tsv")
    with open(out, "w") as fh:
        fh.write("go\tname\tn_genes\tn_hits\tfold\tp\tq\n")
        for r in res:
            fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]:.2f}\t{r[5]:.3g}\t{r[6]:.3g}\n")
    print(f"  {len(res)} GO terms tested (>= {args.go_min} genes); q < 0.05: {sum(r[6] < 0.05 for r in res)}")
    for r in res[:10]:
        print(f"    {r[0]}  {r[1][:45]:45s} {r[3]}/{r[2]}  x{r[4]:.1f}  p {r[5]:.2g}  q {r[6]:.2g}")
    print(f"  -> {out}\n  NOTE: longer / faster-evolving genes have more power -> enrichment can reflect gene "
          f"length or rate; check top terms against codons in busted.tsv.")


# ------------------------------------------------------------------ inspect hits
def read_emapper(path):
    out = {}
    if not path or not os.path.exists(path):
        return out
    hdr = None
    with open(path) as fh:
        for line in fh:
            if line.startswith("#query"):
                hdr = line.lstrip("#").rstrip("\n").split("\t")
            elif hdr and not line.startswith("#"):
                r = dict(zip(hdr, line.rstrip("\n").split("\t")))
                out[r["query"]] = (r.get("Preferred_name", "-"), r.get("Description", "-"))
    return out


def private_changes(aln, sp):
    """Codon positions where `sp` has an amino acid that no other taxon has, while all other
    non-gap taxa agree (a change on sp's terminal branch). Returns (positions, n_codons)."""
    taxa = [t for t in aln if t != sp]
    L = len(aln[sp]) // 3
    pos = []
    for i in range(L):
        c = aln[sp][3 * i:3 * i + 3]
        a = CODE.get(c)
        if not a or a == "*":
            continue
        others = [CODE.get(aln[t][3 * i:3 * i + 3]) for t in taxa]
        others = [o for o in others if o and o != "*"]
        if len(others) >= len(taxa) - 2 and len(set(others)) == 1 and others[0] != a:
            pos.append(i)
    return pos, L


def cmd_inspect(args):
    """Per-hit report: gene description, significant branches, and for terminal-branch hits the
    private amino-acid changes of that species and how clustered they are (clustered = suspect
    annotation/assembly error rather than selection)."""
    bt = os.path.join(args.out, "absrel_branches.tsv")
    bu = os.path.join(args.out, "busted.tsv")
    if not os.path.exists(bt) or not os.path.exists(bu):
        sys.exit("run summarize first")
    busted = {r["og"]: r for r in csv.DictReader(open(bu), delimiter="\t")}
    hits = [r for r in csv.DictReader(open(bt), delimiter="\t")
            if r["busted_q_sig"] == "True" and float(r["p_holm_within_gene"]) < 0.05]
    ann = read_emapper(args.annotations)
    if not ann:
        print(f"  (no gene descriptions: {args.annotations} not found - run 02_orthogroups_constraint_go.py emapper --emapper-all)")
    sps = species_all(args)
    out = os.path.join(args.out, "hits_inspect.tsv")
    w = args.cluster_window
    rows = []
    for og in sorted({h["og"] for h in hits}, key=lambda o: float(busted[o]["p"])):
        b = busted[og]
        name, desc = ann.get(b["ref_gene"], ann.get(M16.clean_id(b["ref_gene"]), ("-", "-")))
        aln = read_fasta(os.path.join(args.out, "aln", f"{og}.fna"))
        print(f"\n{og}  {b['ref_gene']}  {name}  {desc[:70]}\n  BUSTED q {float(b['q']):.3g}, "
              f"{b['codons']} codons, omega_max {b['omega_max']} on {float(b['omega_max_prop']) * 100:.1f}% of sites")
        for h in [h for h in hits if h["og"] == og]:
            line = dict(og=og, ref_gene=b["ref_gene"], name=name, description=desc, busted_q=b["q"],
                        codons=b["codons"], branch=h["label"], kind=h["kind"], absrel_p=h["p_holm_within_gene"],
                        private_aa=".", max_in_window=".", spread=".", flag="")
            sp = next((s for s in sps if s.replace("Malus_", "M. ") == h["label"]), None)
            if sp and sp in aln:
                pos, L = private_changes(aln, sp)
                mx = max((sum(1 for p in pos if s <= p < s + w) for s in range(0, max(1, L - w + 1))), default=0)
                spread = (pos[-1] - pos[0] + 1) / L if len(pos) > 1 else 0
                line.update(private_aa=len(pos), max_in_window=mx, spread=f"{spread:.2f}")
                if pos and mx >= 0.5 * len(pos) and len(pos) >= 4:
                    line["flag"] = "CLUSTERED - check alignment"
                print(f"  {h['label']:28s} aBSREL p {float(h['p_holm_within_gene']):.2g}: {len(pos)} private aa changes, "
                      f"max {mx} within {w} codons, span {spread:.0%} of gene  {line['flag']}")
                if pos:
                    print(f"    positions (codon): {', '.join(str(p + 1) for p in pos[:40])}{' ...' if len(pos) > 40 else ''}")
            else:
                print(f"  {h['label']:28s} aBSREL p {float(h['p_holm_within_gene']):.2g}  (internal branch)")
            rows.append(line)
    with open(out, "w") as fh:
        cols = list(rows[0]) if rows else []
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(f"\n  -> {out}\n  Alignments to view: {args.out}/aln/<og>.fna (e.g. in AliView / Jalview); "
          f"CLUSTERED = most private changes in one {w}-codon stretch -> likely exon/annotation error.")


# ------------------------------------------------------------------ background
def go_background(args):
    tool_check(args)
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
          f"command to resume after a crash.\n  follow:  tail -f {log}\n"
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
    ap.add_argument("step", choices=["run", "summarize", "go", "inspect"])
    ap.add_argument("--base", default=".")
    ap.add_argument("--table", default="species_table.tsv")
    ap.add_argument("--treedir", default="tree")
    ap.add_argument("--ogfile", default="category/Orthogroups.tsv")
    ap.add_argument("--out", default="possel")
    ap.add_argument("--outgroup", default=OUTGROUP_DEFAULT)
    ap.add_argument("--ref", default="Malus_domestica", help="species whose gene IDs are reported / used for GO")
    ap.add_argument("--threads", type=int, default=max(1, min(24, (os.cpu_count() or 4) - 3)))
    ap.add_argument("--fg", action="store_true", help="run in the foreground")
    ap.add_argument("--log", help=argparse.SUPPRESS)
    # tools
    ap.add_argument("--mafft", default="mafft")
    ap.add_argument("--iqtree", default=shutil.which("iqtree3") or shutil.which("iqtree2") or "iqtree2")
    ap.add_argument("--hyphy", default="hyphy")
    # selection of genes / alignment
    ap.add_argument("--min-taxa", type=int, default=0, help="min species single-copy (default: all)")
    ap.add_argument("--max-genes", type=int, default=0, help="pilot: only the first N orthogroups")
    ap.add_argument("--mask-window", type=int, default=15)
    ap.add_argument("--mask-diff", type=int, default=5,
                    help="mask a sequence's codons in windows with >= this many aa differences from majority")
    ap.add_argument("--max-gap", type=float, default=0.2, help="drop codon columns with more gaps than this")
    ap.add_argument("--min-codons", type=int, default=100)
    # trees / tests
    ap.add_argument("--tree", choices=["gene", "species"], default="gene")
    ap.add_argument("--species-tree", help="newick (tip names = species), for --tree species")
    ap.add_argument("--no-error-sink", dest="error_sink", action="store_false",
                    help="BUSTED without the BUSTED-E misalignment class")
    ap.add_argument("--multiple-hits", default="None", choices=["None", "Double", "Double+Triple"])
    ap.add_argument("--absrel-p", type=float, default=0.05, help="run aBSREL on genes with BUSTED p below this")
    ap.add_argument("--q", type=float, default=0.1, help="FDR threshold for calling BUSTED hits")
    # GO
    ap.add_argument("--annotations", default="category/emapper/Malus_domestica.tested.emapper.annotations")
    ap.add_argument("--obo", default="category/emapper/go-basic.obo")
    ap.add_argument("--go-min", type=int, default=5)
    ap.add_argument("--cluster-window", type=int, default=30, help="inspect: window (codons) for clustering of private changes")
    args = ap.parse_args()
    args.base = os.path.abspath(args.base)
    args.out = os.path.join(args.base, args.out)
    for k in ("annotations", "obo", "species_tree"):
        v = getattr(args, k)
        if v and not os.path.isabs(v):
            setattr(args, k, os.path.join(args.base, v))
    os.makedirs(args.out, exist_ok=True)
    fn = {"run": cmd_run, "summarize": cmd_summarize, "go": cmd_go, "inspect": cmd_inspect}[args.step]
    if args.step == "run" and not args.fg:
        go_background(args)
    else:
        run_step(args, fn)


if __name__ == "__main__":
    main()
