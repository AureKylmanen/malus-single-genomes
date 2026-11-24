#!/usr/bin/env python3
"""
pin_pis.py - per-individual piN/piS from heterozygous sites (0-fold vs 4-fold)

Used for: Methods: nonsynonymous and synonymous heterozygosity; Supplementary Data S2.

Based on get_info4germ2.py by T. I. Gossmann (great tit). Changes:
  - CDS stitching: full exons concatenated, only the 5'-most CDS phase applied
    (the original trimmed `phase` bases from every CDS segment, which shifts the frame)
  - representative transcript = longest valid CDS per gene; transcripts with internal
    stops or a length not divisible by 3 are not used (counts reported)
  - only biallelic heterozygous SNPs are counted (expects a one-sample VCF,
    e.g. <species>/vcf/het_only.vcf.gz from 01_het_only_vcf.sh)
  - only contigs that have records in the VCF are analysed
  - 0/4-fold sites shared by overlapping genes are dropped
  - omega = NA when piS == 0; genome-wide piN/piS = ratio of sums, with gene-bootstrap 95% CI
  - processed per chromosome to keep memory low

Usage
  # stitching QC only (no VCF needed): compares fixed vs original vs Malus-port stitching
  python3 pin_pis.py --qc --species Malus_domestica --fasta ref.fna --gff ann.gff.gz --outdir selection/

  # analysis
  python3 pin_pis.py --species Malus_domestica --fasta ref.fna --gff ann.gff.gz \
      --vcf Malus_domestica/vcf/het_only.vcf.gz --outdir selection/

Outputs (in --outdir)
  <species>.stitch_qc.tsv     (--qc)
  <species>.pinpis_genes.tsv  per-gene counts, piN, piS, omega
  <species>.pinpis_summary.tsv genome-wide summary with bootstrap CI
"""

import argparse
import gzip
import os
import sys
from collections import defaultdict

import numpy as np
import pysam
from Bio.Data import CodonTable
from Bio.Seq import Seq

GENCODE = CodonTable.unambiguous_dna_by_id[1]
FORWARD = GENCODE.forward_table
STOPS = set(GENCODE.stop_codons)
BASES = "ACGT"


# ------------------------------------------------------------------
# Degeneracy table (0 = 0-fold, 4 = 4-fold, None = other), as in get_info4germ2.py
# ------------------------------------------------------------------
def _degeneracy(codon):
    aa = FORWARD.get(codon)
    if aa is None:
        return (None, None, None)
    out = []
    for i in range(3):
        alts = set()
        for b in BASES:
            if b == codon[i]:
                continue
            m = codon[:i] + b + codon[i + 1:]
            alts.add("*" if m in STOPS else FORWARD.get(m, "X"))
        if aa in alts:
            out.append(4 if all(x == aa for x in alts) else None)
        else:
            out.append(0)
    return tuple(out)


DEG = {a + b + c: _degeneracy(a + b + c) for a in BASES for b in BASES for c in BASES}


# ------------------------------------------------------------------
# GFF
# ------------------------------------------------------------------
def open_any(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def parse_attrs(s):
    d = {}
    for item in s.strip().split(";"):
        if not item:
            continue
        if "=" in item:
            k, v = item.split("=", 1)
        elif " " in item:
            k, v = item.split(" ", 1)
            v = v.strip('"')
        else:
            k, v = item, ""
        d[k.strip()] = v
    return d


def read_gff(path):
    """Return {tid: [(chrom, start, end, strand, phase), ...]}, {tid: gene}."""
    cds = defaultdict(list)
    tx2gene = {}
    with open_any(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9:
                continue
            chrom, _, ftype, start, end, _, strand, phase, attrs = c
            a = parse_attrs(attrs)
            if ftype in ("mRNA", "transcript"):
                if "ID" in a and "Parent" in a:
                    tx2gene[a["ID"]] = a["Parent"].split(",")[0]
            elif ftype == "CDS":
                parent = a.get("Parent")
                if not parent:
                    continue
                ph = 0 if phase == "." else int(phase)
                for tid in parent.split(","):
                    cds[tid].append((chrom, int(start), int(end), strand, ph))
    # drop transcripts spanning several contigs/strands
    clean = {}
    for tid, segs in cds.items():
        if len({s[0] for s in segs}) == 1 and len({s[3] for s in segs}) == 1:
            clean[tid] = segs
    gene_of = {tid: tx2gene.get(tid, tid) for tid in clean}
    return clean, gene_of


# ------------------------------------------------------------------
# CDS stitching: fixed version + the two old versions (for --qc only)
# ------------------------------------------------------------------
def stitch_fixed(genome, segs):
    """Concatenate full CDS segments; apply only the phase of the 5'-most segment."""
    strand = segs[0][3]
    segs = sorted(segs, key=lambda x: x[1])
    seq, pos = [], []
    for ch, s, e, _, _ in segs:
        seq.append(genome.fetch(ch, s - 1, e).upper())
        pos.extend(range(s - 1, e))
    seq = "".join(seq)
    if strand == "-":
        seq = str(Seq(seq).reverse_complement())
        pos = pos[::-1]
        p = segs[-1][4]
    else:
        p = segs[0][4]
    return seq[p:], pos[p:]


def stitch_toni(genome, segs):
    """Original get_info4germ2.py: strand-aware, but trims phase from every segment."""
    strand = segs[0][3]
    segs = sorted(segs, key=lambda x: x[1], reverse=(strand == "-"))
    seq, pos = [], []
    for ch, s, e, _, ph in segs:
        frag = genome.fetch(ch, s - 1, e).upper()
        if strand == "+":
            frag = frag[ph:]
            pos.extend(range(s - 1 + ph, s - 1 + ph + len(frag)))
        else:
            frag = frag[:len(frag) - ph]
            pos.extend(range(s - 1, s - 1 + len(frag)))
        seq.append(frag)
    seq = "".join(seq)
    if strand == "-":
        seq = str(Seq(seq).reverse_complement())
        pos = pos[::-1]
    return seq, pos


def stitch_port(genome, segs):
    """Malus port (pin/pis): trims phase from the low-coordinate end on both strands."""
    strand = segs[0][3]
    segs = sorted(segs, key=lambda x: x[1], reverse=(strand == "-"))
    seq, pos = [], []
    for ch, s, e, _, ph in segs:
        frag = genome.fetch(ch, s - 1, e).upper()[ph:]
        pos.extend(range(s - 1 + ph, s - 1 + ph + len(frag)))
        seq.append(frag)
    seq = "".join(seq)
    if strand == "-":
        seq = str(Seq(seq).reverse_complement())
        pos = pos[::-1]
    return seq, pos


def cds_status(seq):
    """'ok', 'len_not_3' or 'internal_stop'."""
    if len(seq) < 6 or len(seq) % 3 != 0:
        return "len_not_3"
    for i in range(0, len(seq) - 3, 3):  # all codons except the last
        if seq[i:i + 3] in STOPS:
            return "internal_stop"
    return "ok"


# ------------------------------------------------------------------
# Representative transcripts
# ------------------------------------------------------------------
def representative_transcripts(genome, cds, gene_of, contigs=None):
    """Longest valid (fixed-stitch) CDS per gene. Returns {gene: (tid, chrom, seq, pos)}, stats."""
    best = {}
    stats = defaultdict(int)
    for tid, segs in cds.items():
        chrom = segs[0][0]
        if contigs is not None and chrom not in contigs:
            stats["tx_off_vcf_contigs"] += 1
            continue
        seq, pos = stitch_fixed(genome, segs)
        st = cds_status(seq)
        stats["tx_" + st] += 1
        if st != "ok":
            continue
        g = gene_of[tid]
        if g not in best or len(seq) > len(best[g][2]):
            best[g] = (tid, chrom, seq, pos)
    return best, stats


# ------------------------------------------------------------------
# QC mode
# ------------------------------------------------------------------
def run_qc(args, genome, cds, gene_of):
    # one transcript per gene (longest raw CDS) so all methods see the same set
    longest = {}
    for tid, segs in cds.items():
        g = gene_of[tid]
        L = sum(e - s + 1 for _, s, e, _, _ in segs)
        if g not in longest or L > longest[g][1]:
            longest[g] = (tid, L)

    methods = {"fixed": stitch_fixed, "toni_original": stitch_toni, "malus_port": stitch_port}
    counts = {m: defaultdict(int) for m in methods}
    for g, (tid, _) in longest.items():
        segs = cds[tid]
        exon_class = "single_exon" if len(segs) == 1 else "multi_exon"
        for m, f in methods.items():
            seq, _ = f(genome, segs)
            counts[m][(exon_class, cds_status(seq))] += 1

    out = os.path.join(args.outdir, f"{args.species}.stitch_qc.tsv")
    with open(out, "w") as fh:
        fh.write("method\texon_class\tn_genes\tok\tinternal_stop\tlen_not_3\tpct_bad\n")
        for m in methods:
            for ec in ("single_exon", "multi_exon"):
                ok = counts[m][(ec, "ok")]
                stop = counts[m][(ec, "internal_stop")]
                bad3 = counts[m][(ec, "len_not_3")]
                n = ok + stop + bad3
                pct = 100 * (stop + bad3) / n if n else 0
                line = f"{m}\t{ec}\t{n}\t{ok}\t{stop}\t{bad3}\t{pct:.2f}"
                fh.write(line + "\n")
                print(line)
    print(f"QC written to {out}")


# ------------------------------------------------------------------
# Analysis
# ------------------------------------------------------------------
def vcf_contigs(vcf_path):
    try:
        return set(pysam.TabixFile(vcf_path).contigs)
    except (OSError, ValueError):
        sys.exit(f"Cannot read tabix index for {vcf_path} (run: tabix -p vcf {vcf_path})")


def is_biallelic_snp(rec):
    return len(rec.ref) == 1 and rec.alts is not None and len(rec.alts) == 1 and len(rec.alts[0]) == 1


def is_het(rec, sample):
    gt = rec.samples[sample]["GT"]
    return gt is not None and None not in gt and len(gt) == 2 and gt[0] != gt[1]


def passes_filter(rec):
    keys = list(rec.filter.keys())
    return not keys or keys == ["PASS"]


def run_analysis(args, genome, cds, gene_of):
    contigs = vcf_contigs(args.vcf)
    vf = pysam.VariantFile(args.vcf)
    samples = list(vf.header.samples)
    if args.sample:
        sample = args.sample
    elif len(samples) == 1:
        sample = samples[0]
    else:
        sys.exit(f"VCF has {len(samples)} samples; give --sample (or use the one-sample het_only.vcf.gz)")

    reps, stats = representative_transcripts(genome, cds, gene_of, contigs)
    print(f"Transcripts: {dict(stats)}")
    print(f"Genes with a valid representative CDS on VCF contigs: {len(reps)}")

    by_chrom = defaultdict(list)
    for g, (tid, chrom, seq, pos) in reps.items():
        by_chrom[chrom].append((g, tid, seq, pos))

    gene_sites = defaultdict(lambda: [0, 0])  # [0fold, 4fold]
    gene_het = defaultdict(lambda: [0, 0])
    gene_info = {}
    dropped_overlap = 0
    n_het_used = 0

    for chrom in sorted(by_chrom):
        site = {}         # pos0 -> (gene, idx) ; idx 0 = 0-fold, 1 = 4-fold
        mult = defaultdict(int)
        for g, tid, seq, pos in by_chrom[chrom]:
            gene_info[g] = (tid, chrom)
            for i in range(0, len(seq) - 3, 3):  # skip terminal stop
                codon = seq[i:i + 3]
                if codon not in DEG:
                    continue  # contains N or other non-ACGT
                for j, d in enumerate(DEG[codon]):
                    if d in (0, 4):
                        p = pos[i + j]
                        mult[p] += 1
                        site[p] = (g, 0 if d == 0 else 1)
        for p, m in mult.items():
            if m > 1:
                del site[p]
                dropped_overlap += 1
        for g, idx in site.values():
            gene_sites[g][idx] += 1

        for rec in vf.fetch(chrom):
            if args.only_pass and not passes_filter(rec):
                continue
            if not is_biallelic_snp(rec) or not is_het(rec, sample):
                continue
            hit = site.get(rec.pos - 1)
            if hit is None:
                continue
            g, idx = hit
            gene_het[g][idx] += 1
            n_het_used += 1
        print(f"  {chrom}: {len(by_chrom[chrom])} genes done")

    # per-gene output
    genes = sorted(gene_sites)
    n0s = np.array([gene_sites[g][0] for g in genes], dtype=float)
    n4s = np.array([gene_sites[g][1] for g in genes], dtype=float)
    n0v = np.array([gene_het[g][0] for g in genes], dtype=float)
    n4v = np.array([gene_het[g][1] for g in genes], dtype=float)

    gfile = os.path.join(args.outdir, f"{args.species}.pinpis_genes.tsv")
    with open(gfile, "w") as fh:
        fh.write("gene\ttranscript\tchrom\t0fold_het\t0fold_sites\t4fold_het\t4fold_sites\tpiN\tpiS\tomega\n")
        for k, g in enumerate(genes):
            piN = n0v[k] / n0s[k] if n0s[k] > 0 else float("nan")
            piS = n4v[k] / n4s[k] if n4s[k] > 0 else float("nan")
            omega = piN / piS if piS > 0 else float("nan")
            fmt = lambda x: "NA" if np.isnan(x) else f"{x:.8f}"
            tid, chrom = gene_info[g]
            fh.write(f"{g}\t{tid}\t{chrom}\t{int(n0v[k])}\t{int(n0s[k])}\t{int(n4v[k])}\t{int(n4s[k])}"
                     f"\t{fmt(piN)}\t{fmt(piS)}\t{fmt(omega)}\n")

    # genome-wide ratio of sums + gene bootstrap
    def ratio(idx):
        a, b, c, d = n0v[idx].sum(), n0s[idx].sum(), n4v[idx].sum(), n4s[idx].sum()
        if b == 0 or d == 0 or c == 0:
            return float("nan")
        return (a / b) / (c / d)

    all_idx = np.arange(len(genes))
    piN = n0v.sum() / n0s.sum()
    piS = n4v.sum() / n4s.sum()
    omega = ratio(all_idx)
    rng = np.random.default_rng(args.seed)
    boots = np.array([ratio(rng.integers(0, len(genes), len(genes))) for _ in range(args.boot)])
    lo, hi = np.nanpercentile(boots, [2.5, 97.5])

    sfile = os.path.join(args.outdir, f"{args.species}.pinpis_summary.tsv")
    with open(sfile, "w") as fh:
        fh.write("species\tn_genes\t0fold_sites\t0fold_het\t4fold_sites\t4fold_het\tpiN\tpiS\t"
                 "piN_piS\tci_low\tci_high\tn_boot\tsites_dropped_overlap\thets_used\n")
        fh.write(f"{args.species}\t{len(genes)}\t{int(n0s.sum())}\t{int(n0v.sum())}\t{int(n4s.sum())}\t"
                 f"{int(n4v.sum())}\t{piN:.8f}\t{piS:.8f}\t{omega:.5f}\t{lo:.5f}\t{hi:.5f}\t{args.boot}\t"
                 f"{dropped_overlap}\t{n_het_used}\n")

    print(f"\n{args.species}: piN={piN:.6g} piS={piS:.6g} piN/piS={omega:.4f} (95% CI {lo:.4f}-{hi:.4f})")
    print(f"Written: {gfile}\n         {sfile}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--species", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--gff", required=True, help="GFF3, may be .gz; seqids must match FASTA/VCF")
    ap.add_argument("--vcf", help="one-sample VCF (bgzipped + tabix), e.g. vcf/het_only.vcf.gz")
    ap.add_argument("--sample", help="sample name if the VCF has more than one")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--qc", action="store_true", help="only run the stitching QC")
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--no-only-pass", dest="only_pass", action="store_false")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    print("Reading GFF...")
    cds, gene_of = read_gff(args.gff)
    print(f"  {len(cds)} transcripts with CDS, {len(set(gene_of.values()))} genes")
    genome = pysam.FastaFile(args.fasta)

    missing = {segs[0][0] for segs in cds.values()} - set(genome.references)
    if missing:
        print(f"WARNING: {len(missing)} GFF seqids not in FASTA (e.g. {sorted(missing)[:3]}); "
              f"their transcripts are skipped", file=sys.stderr)
        cds = {t: s for t, s in cds.items() if s[0][0] not in missing}

    if args.qc:
        run_qc(args, genome, cds, gene_of)
    else:
        if not args.vcf:
            sys.exit("--vcf is required unless --qc")
        run_analysis(args, genome, cds, gene_of)


if __name__ == "__main__":
    main()
