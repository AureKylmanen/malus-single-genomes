#!/usr/bin/env python3
"""
01_species_tree.py - species tree for the samples in species_table.tsv (include = yes)
from BUSCO single-copy genes: longest-isoform proteins -> BUSCO -> MAFFT codon alignments
-> concatenated IQ-TREE ML tree (+ gene trees, gene/site concordance, ASTRAL if available).

Used for: Methods: species tree (Fig. 1); data/species_tree.nwk.

Steps (each skips work that is already done; --force to redo):
  extract  proteins/CDS per species from FASTA + GFF in species_table.tsv, one longest valid
           CDS per gene, built with the same stitching as pin_pis.py (tree/<sp>.faa, tree/<sp>.cds.fna)
  busco    BUSCO in protein mode per species (tree/busco/<sp>/)
  align    single-copy BUSCOs present in >= --min-taxa of species; MAFFT on proteins,
           back-translated to codons; codon columns with > --max-gap gaps removed
  tree     concatenation (codon-position partitions) -> IQ-TREE (ModelFinder, 1000 UFBoot),
           per-locus trees, gCF/sCF; ASTRAL species tree if `astral` or ASTER `astral4` is on PATH
  all      everything in order

  python3 01_species_tree.py all --threads 32 --jobs 4 --lineage eudicots_odb10

Run from the working directory. Needs: busco, mafft, iqtree2 (or iqtree) on PATH; biopython,
pysam; pin_pis.py in the same folder as this script. Output in tree/:
  concat.fna, partitions.nex, concat.treefile (ML), concord.cf.tree (gCF/sCF),
  loci.treefile (gene trees), astral.tre (if ASTRAL), busco_summary.tsv, loci_summary.tsv

Root for display/PGLS: Li et al. clade VII (ioensis, doumeri) is deepest of our samples
(--outgroup, default Malus_ioensis,Malus_doumeri).
"""
import argparse
import re
import csv
import glob
import importlib.util
import os
import shutil
import subprocess
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed

import pysam
from Bio.Seq import Seq

HERE = os.path.dirname(os.path.abspath(__file__))


def load_08():
    spec = importlib.util.spec_from_file_location("pinpis08", os.path.join(HERE, "../01_pinpis/pin_pis.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def species_rows(args):
    with open(os.path.join(args.base, args.table)) as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["include"].strip().lower() == "yes"]
    if not rows:
        sys.exit("no species with include = yes in the table")
    return rows


def need(tool_names):
    for t in tool_names:
        if shutil.which(t):
            return t
    sys.exit(f"none of {tool_names} found on PATH")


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


def write_fasta(path, seqs, width=80):
    with open(path, "w") as fh:
        for k, s in seqs.items():
            fh.write(f">{k}\n")
            for i in range(0, len(s), width):
                fh.write(s[i:i + width] + "\n")


# ------------------------------------------------------------------ extract
def extract_one(row, outdir, force):
    sp = row["species"]
    faa, fna = os.path.join(outdir, f"{sp}.faa"), os.path.join(outdir, f"{sp}.cds.fna")
    if not force and os.path.exists(faa) and os.path.exists(fna):
        return sp, "exists"
    m = load_08()
    cds, gene_of = m.read_gff(row["gff"])
    genome = pysam.FastaFile(row["fasta"])
    refs = set(genome.references)
    cds = {t: s for t, s in cds.items() if s[0][0] in refs}
    reps, stats = m.representative_transcripts(genome, cds, gene_of)
    prot, nuc = {}, {}
    for g, (tid, chrom, seq, pos) in reps.items():
        core = seq[:-3] if seq[-3:] in m.STOPS else seq   # drop terminal stop
        if len(core) < 150 or any(b not in "ACGT" for b in core):
            continue
        name = re.sub(r"[^A-Za-z0-9_.-]", "_", g.replace("gene-", ""))  # BUSCO rejects "/" etc.
        prot[name] = str(Seq(core).translate())
        nuc[name] = core
    write_fasta(faa, prot)
    write_fasta(fna, nuc)
    return sp, f"{len(prot)} genes"


def cmd_extract(args):
    os.makedirs(args.out, exist_ok=True)
    rows = species_rows(args)
    with ProcessPoolExecutor(max_workers=args.jobs) as ex:
        futs = [ex.submit(extract_one, r, args.out, args.force) for r in rows]
        for f in as_completed(futs):
            sp, msg = f.result()
            print(f"  extract {sp}: {msg}")


# ------------------------------------------------------------------ busco
def busco_one(sp, args, cpu):
    out = os.path.join(args.out, "busco")
    table = glob.glob(os.path.join(out, sp, "run_*", "full_table.tsv"))
    if table and not args.force:
        return sp, "exists"
    cmd = ["busco", "-i", os.path.join(args.out, f"{sp}.faa"), "-m", "proteins", "-l", args.lineage,
           "-o", sp, "--out_path", out, "-c", str(cpu), "-f", "-q"]
    if args.busco_download:
        cmd += ["--download_path", args.busco_download]
    if args.offline:
        cmd += ["--offline"]
    log = os.path.join(out, f"{sp}.busco.log")
    with open(log, "w") as fh:
        r = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        raise RuntimeError(f"BUSCO failed for {sp}, see {log}")
    return sp, "done"


def parse_busco(path):
    single, seen = {}, set()
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 2:
                continue
            seen.add((c[0], c[1]))
            if c[1] == "Complete" and len(c) > 2:
                single[c[0]] = c[2]
    status = defaultdict(int)
    for _, st in seen:
        status[st] += 1
    return single, status


def cmd_busco(args):
    need(["busco"])
    rows = species_rows(args)
    os.makedirs(os.path.join(args.out, "busco"), exist_ok=True)
    cpu = max(1, args.threads // args.jobs)
    # download the lineage dataset ONCE before the parallel runs (parallel downloads into one
    # folder race and fail), then run every species offline against that copy
    if not args.busco_download:
        args.busco_download = os.path.join(args.out, "busco_downloads")
    lin_dir = os.path.join(args.busco_download, "lineages", args.lineage)
    if not args.offline and not os.path.isdir(lin_dir):
        print(f"  downloading {args.lineage} to {args.busco_download}")
        subprocess.run(["busco", "--download", args.lineage, "--download_path", args.busco_download], check=True)
    if not os.path.isdir(lin_dir):
        sys.exit(f"lineage dataset not found: {lin_dir}")
    args.offline = True
    failed = []
    with ProcessPoolExecutor(max_workers=args.jobs) as ex:
        futs = {ex.submit(busco_one, r["species"], args, cpu): r["species"] for r in rows}
        for f in as_completed(futs):
            try:
                sp, msg = f.result()
                print(f"  busco {sp}: {msg}")
            except Exception as e:
                failed.append(futs[f])
                print(f"  busco {futs[f]}: FAILED - {e}")
    if failed:
        sys.exit(f"BUSCO failed for: {' '.join(failed)} (logs in {args.out}/busco/<species>.busco.log); "
                 f"rerun the busco step, finished species are skipped")
    with open(os.path.join(args.out, "busco_summary.tsv"), "w") as fh:
        fh.write("species\tcomplete_single\tduplicated\tfragmented\tmissing\n")
        for r in rows:
            t = glob.glob(os.path.join(args.out, "busco", r["species"], "run_*", "full_table.tsv"))[0]
            _, st = parse_busco(t)
            fh.write(f"{r['species']}\t{st['Complete']}\t{st['Duplicated']}\t{st['Fragmented']}\t{st['Missing']}\n")
    print(f"  -> {args.out}/busco_summary.tsv")


# ------------------------------------------------------------------ align
def backtranslate(aln_prot, cds):
    out, i = [], 0
    for a in aln_prot:
        if a == "-":
            out.append("---")
        else:
            out.append(cds[i:i + 3])
            i += 3
    return "".join(out)


def trim_codon_alignment(aln, max_gap):
    taxa = list(aln)
    L = len(aln[taxa[0]])
    keep = []
    for j in range(0, L, 3):
        gaps = sum(aln[t][j:j + 3] == "---" for t in taxa)
        if gaps / len(taxa) <= max_gap:
            keep.append(j)
    return {t: "".join(aln[t][j:j + 3] for j in keep) for t in taxa}


def align_locus(busco_id, members, cds_all, outdir, max_gap, min_len):
    """members: {species: gene}. Returns (busco_id, length, n_taxa) or None."""
    prot = {sp: str(Seq(cds_all[sp][g]).translate()) for sp, g in members.items()}
    raw = os.path.join(outdir, f"{busco_id}.faa")
    write_fasta(raw, prot)
    res = subprocess.run(["mafft", "--auto", "--quiet", "--thread", "1", raw], capture_output=True, text=True)
    if res.returncode != 0:
        return None
    aln_p, name, buf = {}, None, []
    for line in res.stdout.splitlines():
        if line.startswith(">"):
            if name:
                aln_p[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip().upper())
    if name:
        aln_p[name] = "".join(buf)
    codon = {sp: backtranslate(aln_p[sp], cds_all[sp][members[sp]]) for sp in members}
    codon = trim_codon_alignment(codon, max_gap)
    L = len(next(iter(codon.values())))
    os.remove(raw)
    if L < min_len:
        return None
    write_fasta(os.path.join(outdir, f"{busco_id}.fna"), codon)
    return busco_id, L, len(codon)


def cmd_align(args):
    need(["mafft"])
    rows = species_rows(args)
    sps = [r["species"] for r in rows]
    per_sp = {}
    for sp in sps:
        t = glob.glob(os.path.join(args.out, "busco", sp, "run_*", "full_table.tsv"))
        if not t:
            sys.exit(f"no BUSCO table for {sp}; run the busco step")
        per_sp[sp], _ = parse_busco(t[0])
    ids = defaultdict(dict)
    for sp, d in per_sp.items():
        for b, g in d.items():
            ids[b][sp] = g
    min_n = max(4, int(round(args.min_taxa * len(sps))))
    loci = {b: m for b, m in ids.items() if len(m) >= min_n}
    print(f"  {len(ids)} single-copy BUSCOs in >=1 species; {len(loci)} in >= {min_n}/{len(sps)} species")
    cds_all = {sp: read_fasta(os.path.join(args.out, f"{sp}.cds.fna")) for sp in sps}
    adir = os.path.join(args.out, "loci")
    if args.force and os.path.isdir(adir):
        shutil.rmtree(adir)
    os.makedirs(adir, exist_ok=True)
    kept = []
    with ProcessPoolExecutor(max_workers=args.threads) as ex:
        futs = [ex.submit(align_locus, b, m, cds_all, adir, args.max_gap, args.min_len) for b, m in loci.items()
                if args.force or not os.path.exists(os.path.join(adir, f"{b}.fna"))]
        for f in as_completed(futs):
            r = f.result()
            if r:
                kept.append(r)
    files = sorted(glob.glob(os.path.join(adir, "*.fna")))
    with open(os.path.join(args.out, "loci_summary.tsv"), "w") as fh:
        fh.write("busco_id\taligned_bp\tn_taxa\n")
        for f in files:
            a = read_fasta(f)
            fh.write(f"{os.path.basename(f)[:-4]}\t{len(next(iter(a.values())))}\t{len(a)}\n")
    print(f"  {len(files)} codon alignments in {adir} (>= {args.min_len} bp after trimming)")


# ------------------------------------------------------------------ tree
def cmd_tree(args):
    iq = need(["iqtree2", "iqtree"])
    sps = [r["species"] for r in species_rows(args)]
    adir = os.path.join(args.out, "loci")
    files = sorted(glob.glob(os.path.join(adir, "*.fna")))
    if not files:
        sys.exit("no alignments; run the align step")
    concat = {sp: [] for sp in sps}
    parts, pos = [], 1
    for f in files:
        a = read_fasta(f)
        L = len(next(iter(a.values())))
        for sp in sps:
            concat[sp].append(a.get(sp, "-" * L))
        parts.append((os.path.basename(f)[:-4], pos, pos + L - 1))
        pos += L
    total = pos - 1
    write_fasta(os.path.join(args.out, "concat.fna"), {sp: "".join(v) for sp, v in concat.items()})
    with open(os.path.join(args.out, "partitions.nex"), "w") as fh:
        fh.write("#nexus\nbegin sets;\n")
        for k in (1, 2, 3):
            fh.write(f"  charset codon{k} = {k}-{total}\\3;\n")
        fh.write("end;\n")
    print(f"  concatenated {len(files)} loci, {total:,} bp, {len(sps)} taxa")

    og = [o for o in args.outgroup.split(",") if o in sps]
    ogarg = ["-o", ",".join(og)] if og else []
    T = str(args.threads)
    pre = os.path.join(args.out, "concat")
    if args.force or not os.path.exists(pre + ".treefile"):
        subprocess.run([iq, "-s", pre + ".fna", "-p", os.path.join(args.out, "partitions.nex"), "-m", "MFP",
                        "-B", "1000", "-T", T, "--prefix", pre, "-redo"] + ogarg, check=True)
    loc = os.path.join(args.out, "loci")
    lpre = os.path.join(args.out, "loci")
    if args.force or not os.path.exists(lpre + ".treefile"):
        subprocess.run([iq, "-S", loc, "-m", "MFP", "-T", T, "--prefix", lpre, "-redo"], check=True)
    cpre = os.path.join(args.out, "concord")
    if args.force or not os.path.exists(cpre + ".cf.tree"):
        subprocess.run([iq, "-t", pre + ".treefile", "--gcf", lpre + ".treefile", "-s", pre + ".fna",
                        "--scf", "100", "-T", T, "--prefix", cpre, "-redo"] + ogarg, check=True)
    astral = shutil.which("astral4") or shutil.which("astral")
    if astral:
        atre = os.path.join(args.out, "astral.tre")
        if args.force or not os.path.exists(atre):
            subprocess.run([astral, "-i", lpre + ".treefile", "-o", atre], check=True)
        print(f"  ASTRAL: {atre}")
    else:
        print("  ASTRAL not found (optional: conda install -c bioconda aster -> astral4)")
    print(f"  ML tree: {pre}.treefile   concordance: {cpre}.cf.tree   gene trees: {lpre}.treefile")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["extract", "busco", "align", "tree", "all"])
    ap.add_argument("--base", default=".")
    ap.add_argument("--table", default="species_table.tsv")
    ap.add_argument("--out", default="tree")
    ap.add_argument("--lineage", default="eudicots_odb10")
    ap.add_argument("--busco-download", help="BUSCO --download_path (dataset cache)")
    ap.add_argument("--offline", action="store_true", help="BUSCO --offline (dataset already downloaded)")
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--jobs", type=int, default=4, help="species processed in parallel (extract, busco)")
    ap.add_argument("--min-taxa", type=float, default=1.0, help="fraction of species a BUSCO must be single-copy in")
    ap.add_argument("--max-gap", type=float, default=0.5, help="drop codon columns with more gaps than this")
    ap.add_argument("--min-len", type=int, default=300, help="min aligned bp per locus after trimming")
    ap.add_argument("--outgroup", default="Malus_ioensis,Malus_doumeri")
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    args.base = os.path.abspath(args.base)
    args.out = os.path.join(args.base, args.out)
    steps = ["extract", "busco", "align", "tree"] if args.step == "all" else [args.step]
    for s in steps:
        print(f"== {s}")
        {"extract": cmd_extract, "busco": cmd_busco, "align": cmd_align, "tree": cmd_tree}[s](args)


if __name__ == "__main__":
    main()
