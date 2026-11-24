#!/usr/bin/env python3
"""allele_sharing.py - which lineages do the two haplotypes of the uniformly heterozygous core genomes come from?

Used for: Allele sharing at heterozygous sites (Supplementary Table: hybrid ancestry).

Literature: several of these taxa are recorded hybrids, mostly with M. baccata as one parent (M. x micromalus:
baccata x spectabilis or toringo; M. x floribunda: sieboldii/toringo x baccata; M. prunifolia: affinity to
M. sieversii). Our own evidence so far is indirect (uniform high heterozygosity at the level of divergence between
core lineages). This script asks directly, at the heterozygous coding sites of each genome, which other species
carry the same alleles.

Statistic (per focal genome; polarised sites)
  At a heterozygous site the two alleles are polarised with the outside-core species (ancestral = the base carried by
  >= --anc-agree of the >= --anc-min called outside-core references; the site is used only if that base is one of
  the two alleles). The other allele is DERIVED within the core. For every candidate reference P (all species except
  the focal species itself), D_P = share of polarised het sites at which P's reference base is the derived allele.
    - normal outbred genome: its het sites are mostly young within-species polymorphism -> derived alleles are rarely
      in other species' references -> D_P low for all P (ILS/shared polymorphism sets the baseline; use the
      low-heterozygosity genomes and mosaic second individuals as controls)
    - two divergent core haplotypes (hybrid of lineages A x B): derived alleles of the A haplotype are carried by
      species of lineage A, those of the B haplotype by lineage B -> D_P high for both parental lineages, and the two
      sets of sites are COMPLEMENTARY (few sites where both carry the derived allele).
  Groups (--group NAME=sp1,sp2,...; default cladeI = sylvestris,domestica and cladeII = baccata, the low-
  heterozygosity references of the two core clades of Li et al. 2025): share of polarised sites where the derived
  allele is in group 1 only / group 2 only / both / neither. A cladeI x cladeII hybrid gives many 'only' sites in
  BOTH groups; a within-clade hybrid mostly one group; a normal genome mostly 'neither'.
  Pairs: for candidate pairs (P, Q), E = share of het sites (unpolarised) where P and Q carry the two different
  alleles; the best pairs are listed.
Candidate references are single haplotype-like consensus sequences; a candidate that is itself uniformly
heterozygous (spectabilis, melliana, prunifolia, floribunda) carries one of its own haplotypes per site - interpret
those columns with care. M. sieboldii/toringo (proposed parent of floribunda/micromalus) is polyploid and not in the
16; clade I and II are represented by the species we have.

Steps (Run from the working directory)
  align   og16 orthogroups (single-copy in all include = yes species): tree/<sp>.cds.fna -> protein MAFFT -> back-
          translated codon alignment parental/aln/<og>.fna (parallel, --jobs; existing files kept).
          --reuse DIR copies alignments of identical orthogroups from another alignment folder instead (only unmasked ones!).
  sites   per focal genome (--focal LABEL=SPECIES[=VCF]; VCF default = species_table 'vcf', i.e. het_only.vcf.gz):
          CDS coordinates of each og16 gene from the species' FASTA + GFF (pin_pis.py's stitching), heterozygous biallelic
          SNPs from the VCF -> alignment column -> bases of all other species. Second individuals of a species use the
          same reference, so give their het-only VCF: --focal "spectabilis_2=Malus_spectabilis=replicates/.../het_only.vcf.gz"
          -> parental/sites/<label>.tsv.gz
  test    all sites files -> parental/parental_summary.tsv (groups), parental_D.tsv (D_P per focal x candidate),
          parental_pairs.tsv (top pairs), parental_groups.pdf/.png, parental_D.pdf/.png (separate figures)
Usage
  nohup python3 scripts/04_hybrids/allele_sharing.py align --jobs 24 > parental/align.log 2>&1 &
  python3 scripts/04_hybrids/allele_sharing.py sites --focal floribunda=Malus_floribunda melliana=Malus_melliana \\
      prunifolia=Malus_prunifolia spectabilis=Malus_spectabilis micromalus=Malus_micromalus \\
      sylvestris=Malus_sylvestris domestica=Malus_domestica baccata=Malus_baccata --jobs 8
  python3 scripts/04_hybrids/allele_sharing.py test
Needs: mafft (align), pysam + biopython, pin_pis.py next to this script.
"""
import argparse
import csv
import glob
import gzip
import importlib.util
import itertools
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CORE = {"baccata", "domestica", "floribunda", "melliana", "micromalus", "prunifolia", "spectabilis", "sylvestris",
        "halliana", "sargentii"}
COMP = str.maketrans("ACGTN", "TGCAN")


def sanitize(x):
    return re.sub(r"[^A-Za-z0-9_.-]", "_", x.replace("gene-", ""))


def load08():
    p = os.path.join(HERE, "../01_pinpis/pin_pis.py")
    if not os.path.exists(p):
        sys.exit(f"needs {p}")
    spec = importlib.util.spec_from_file_location("pinpis08", p)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def read_table(path):
    with open(path) as fh:
        return {r["species"]: r for r in csv.DictReader(fh, delimiter="\t")}


def species_list(table):
    return [s for s, r in table.items() if r["include"].strip().lower() == "yes" and s.startswith("Malus_")]


def read_fasta(path):
    seqs, name, buf = {}, None, []
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name, buf = sanitize(line[1:].split()[0]), []
            else:
                buf.append(line.upper())
    if name:
        seqs[name] = "".join(buf)
    return seqs


def og16(path, sps):
    out = {}
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        cols = {}
        for sp in sps:
            h = [i for i, x in enumerate(hdr) if x == sp or x.split(".")[0] == sp]
            if len(h) != 1:
                sys.exit(f"no unique column for {sp} in {path}")
            cols[sp] = h[0]
        for line in fh:
            c = line.rstrip("\n").split("\t")
            g = {}
            for sp, i in cols.items():
                v = [x.strip() for x in (c[i] if i < len(c) else "").split(",") if x.strip()]
                if len(v) != 1:
                    break
                g[sp] = sanitize(v[0])
            else:
                out[c[0]] = g
    return out


# ------------------------------------------------------------------ align
def translate(s):
    from Bio.Seq import Seq
    s = s[:len(s) - len(s) % 3]
    return str(Seq(s).translate()).replace("*", "X")


def align_one(job):
    og, seqs, outdir, mafft = job
    out = os.path.join(outdir, f"{og}.fna")
    if os.path.exists(out):
        return og, "exists"
    names = list(seqs)
    if mafft is None:   # test mode: identical lengths required
        if len({len(s) for s in seqs.values()}) != 1:
            return og, "lengths differ (no mafft)"
        aln = dict(seqs)
    else:
        with tempfile.TemporaryDirectory() as td:
            fa = os.path.join(td, "p.faa")
            with open(fa, "w") as fh:
                for i, n in enumerate(names):
                    fh.write(f">s{i}\n{translate(seqs[n])}\n")
            r = subprocess.run([mafft, "--auto", "--quiet", fa], capture_output=True, text=True)
            if r.returncode != 0:
                return og, "mafft failed"
            prot, cur = {}, None
            for line in r.stdout.splitlines():
                if line.startswith(">"):
                    cur = names[int(line[2:])]
                    prot[cur] = []
                else:
                    prot[cur].append(line.strip())
        aln = {}
        for n in names:
            p = "".join(prot[n])
            s, k, cod = seqs[n], 0, []
            for aa in p:
                if aa == "-":
                    cod.append("---")
                else:
                    cod.append(s[3 * k:3 * k + 3] if 3 * k + 3 <= len(s) else "NNN")
                    k += 1
            aln[n] = "".join(cod)
    with open(out + ".tmp", "w") as fh:
        for n in names:
            fh.write(f">{n}\n{aln[n]}\n")
    os.replace(out + ".tmp", out)
    return og, "ok"


def cmd_align(a):
    table = read_table(a.table)
    sps = species_list(table)
    ogs = og16(a.orthogroups, sps)
    print(f"{len(ogs):,} orthogroups single-copy in all {len(sps)} species")
    adir = os.path.join(a.out, "aln")
    os.makedirs(adir, exist_ok=True)
    if a.reuse:
        n = 0
        for og in ogs:
            src = os.path.join(a.reuse, f"{og}.fna")
            if os.path.exists(src) and not os.path.exists(os.path.join(adir, f"{og}.fna")):
                shutil.copy(src, adir)
                n += 1
        print(f"  copied {n} alignments from {a.reuse} (check they contain all {len(sps)} species)")
    cds = {sp: read_fasta(os.path.join(a.treedir, f"{sp}.cds.fna")) for sp in sps}
    mafft = None if a.no_mafft else (shutil.which("mafft") or sys.exit("mafft not found"))
    jobs, miss = [], 0
    for og, g in ogs.items():
        if all(g[sp] in cds[sp] for sp in sps):
            jobs.append((og, {sp: cds[sp][g[sp]] for sp in sps}, adir, mafft))
        else:
            miss += 1
    print(f"  {len(jobs):,} to align ({miss} with a gene missing from tree/<sp>.cds.fna)")
    stat = defaultdict(int)
    with ProcessPoolExecutor(max_workers=a.jobs) as ex:
        for i, f in enumerate(as_completed([ex.submit(align_one, j) for j in jobs])):
            stat[f.result()[1]] += 1
            if (i + 1) % 500 == 0:
                print(f"  {i + 1:,}/{len(jobs):,}", flush=True)
    print(f"  {dict(stat)} -> {adir}/")


# ------------------------------------------------------------------ sites
def read_aln(path):
    s = read_fasta(path)
    return s


def sites_one(job):
    label, sp, vcf, table_row, ogs_sp, adir, out, sps = job
    import pysam
    m08 = load08()
    cds, gene_of = m08.read_gff(table_row["gff"])
    genome = pysam.FastaFile(table_row["fasta"])
    reps, _ = m08.representative_transcripts(genome, cds, gene_of)
    by_san = {sanitize(g): v for g, v in reps.items()}
    vf = pysam.VariantFile(vcf)
    sample = list(vf.header.samples)[0]
    contigs = set(vf.header.contigs)
    others = [s for s in sps if s != sp]
    cnt = defaultdict(int)
    rows = []
    by_chrom = defaultdict(list)
    for og, gene in ogs_sp.items():
        r = by_san.get(gene)
        if r is None:
            cnt["gene_not_in_gff_reps"] += 1
            continue
        alnf = os.path.join(adir, f"{og}.fna")
        if not os.path.exists(alnf):
            cnt["no_alignment"] += 1
            continue
        by_chrom[r[1]].append((og, r, alnf))
    for chrom, items in by_chrom.items():
        if chrom not in contigs:
            cnt["chrom_not_in_vcf"] += len(items)
            continue
        posmap = {}
        info = {}
        for og, (tid, ch, seq, pos), alnf in items:
            aln = read_aln(alnf)
            row = aln.get(sp)
            if row is None:
                cnt["focal_not_in_alignment"] += 1
                continue
            if row.replace("-", "")[:len(seq)] != seq[:len(row.replace("-", ""))]:
                cnt["cds_mismatch_alignment"] += 1
                continue
            col_of, k = [], 0
            for c, b in enumerate(row):
                if b != "-":
                    col_of.append(c)
            minus = len(pos) > 1 and pos[1] < pos[0]
            info[og] = (aln, seq, minus)
            for i, p in enumerate(pos[:len(col_of)]):
                posmap[p] = (og, i, col_of[i])
            cnt["genes"] += 1
        for rec in vf.fetch(chrom):
            hit = posmap.get(rec.pos - 1)
            if hit is None:
                continue
            if len(rec.ref) != 1 or not rec.alts or len(rec.alts) != 1 or len(rec.alts[0]) != 1:
                continue
            gt = rec.samples[sample]["GT"]
            if gt is None or None in gt or gt[0] == gt[1]:
                continue
            og, i, col = hit
            aln, seq, minus = info[og]
            ref, alt = rec.ref.upper(), rec.alts[0].upper()
            if minus:
                ref, alt = ref.translate(COMP), alt.translate(COMP)
            if seq[i] != ref:
                cnt["ref_mismatch"] += 1
                continue
            cs = (i // 3) * 3
            codon = seq[cs:cs + 3]
            d = m08.DEG.get(codon, (None,) * 3)[i - cs]
            bases = [aln[o][col] if o in aln else "N" for o in others]
            rows.append([og, str(col), chrom, str(rec.pos), {0: "0", 4: "4"}.get(d, "o"), ref, alt] + bases)
            cnt["het_sites"] += 1
    with gzip.open(out, "wt") as fh:
        fh.write("\t".join(["og", "col", "chrom", "pos", "deg", "a_ref", "a_alt"] + others) + "\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    return label, dict(cnt)


def cmd_sites(a):
    table = read_table(a.table)
    sps = species_list(table)
    ogs = og16(a.orthogroups, sps)
    adir = os.path.join(a.out, "aln")
    sdir = os.path.join(a.out, "sites")
    os.makedirs(sdir, exist_ok=True)
    jobs = []
    for f in a.focal:
        parts = f.split("=")
        label, sp = parts[0], parts[1]
        if sp not in sps:
            sys.exit(f"{sp} not an include = yes species")
        vcf = parts[2] if len(parts) > 2 else table[sp]["vcf"]
        if not os.path.exists(vcf):
            sys.exit(f"no VCF {vcf}")
        out = os.path.join(sdir, f"{label}.tsv.gz")
        if os.path.exists(out) and not a.force:
            print(f"  {label}: exists")
            continue
        jobs.append((label, sp, vcf, table[sp], {og: g[sp] for og, g in ogs.items()}, adir, out, sps))
    with ProcessPoolExecutor(max_workers=a.jobs) as ex:
        for f in as_completed([ex.submit(sites_one, j) for j in jobs]):
            label, cnt = f.result()
            print(f"  {label}: {cnt}")
    print(f"-> {sdir}/")


# ------------------------------------------------------------------ test
def cmd_test(a):
    table = read_table(a.table)
    sps = species_list(table)
    outside = [s for s in sps if s.replace("Malus_", "") not in CORE]
    groups = []
    for g in a.group:
        name, members = g.split("=")
        groups.append((name, ["Malus_" + m if not m.startswith("Malus_") else m for m in members.split(",")]))
    files = sorted(glob.glob(os.path.join(a.out, "sites", "*.tsv.gz")))
    if not files:
        sys.exit("no sites files")
    summ, Drows, prow = [], [], []
    for f in files:
        label = os.path.basename(f)[:-7]
        with gzip.open(f, "rt") as fh:
            rd = csv.reader(fh, delimiter="\t")
            hdr = next(rd)
            rows = [r for r in rd if a.deg == "all" or r[4] == a.deg]
        cand = hdr[7:]
        ix = {s: 7 + k for k, s in enumerate(cand)}
        n_het = len(rows)
        pol = []
        for r in rows:
            alle = {r[5], r[6]}
            ob = [r[ix[o]] for o in outside if o in ix and r[ix[o]] in "ACGT"]
            if len(ob) < a.anc_min:
                continue
            b, n = max(((x, ob.count(x)) for x in set(ob)), key=lambda t: t[1])
            if n / len(ob) < a.anc_agree or b not in alle:
                continue
            der = (alle - {b}).pop()
            pol.append((r, der))
        npol = len(pol)
        # D per candidate
        D = {}
        for c in cand:
            k = ix[c]
            called = [(r, d) for r, d in pol if r[k] in "ACGT"]
            D[c] = (sum(r[k] == d for r, d in called) / len(called)) if called else float("nan")
        Drows.append(dict(focal=label, n_het=n_het, n_polarised=npol, **{c.replace("Malus_", ""): D[c] for c in cand}))
        # groups
        gr = dict(focal=label, n_het=n_het, n_polarised=npol)
        if len(groups) == 2:
            (n1, m1), (n2, m2) = groups
            m1 = [m for m in m1 if m in ix]
            m2 = [m for m in m2 if m in ix]
            cats = defaultdict(int)
            per_chrom = defaultdict(lambda: defaultdict(int))
            for r, d in pol:
                h1 = any(r[ix[m]] == d for m in m1)
                h2 = any(r[ix[m]] == d for m in m2)
                c = "both" if h1 and h2 else (f"{n1}_only" if h1 else (f"{n2}_only" if h2 else "neither"))
                cats[c] += 1
                per_chrom[r[2]][c] += 1
            for c in (f"{n1}_only", f"{n2}_only", "both", "neither"):
                gr[c] = cats[c] / npol if npol else float("nan")
            # consistency along the genome: per chromosome share of group-1-only among 'only' sites
            fr = [pc[f"{n1}_only"] / (pc[f"{n1}_only"] + pc[f"{n2}_only"]) for pc in per_chrom.values()
                  if pc[f"{n1}_only"] + pc[f"{n2}_only"] >= 20]
            gr[f"{n1}_share_of_only_chrom_min"] = min(fr) if fr else float("nan")
            gr[f"{n1}_share_of_only_chrom_max"] = max(fr) if fr else float("nan")
        summ.append(gr)
        # pairs (unpolarised)
        pairs = []
        cp = [c for c in cand if not a.pair_candidates or c.replace("Malus_", "") in a.pair_candidates]
        for p, q in itertools.combinations(cp, 2):
            kp, kq = ix[p], ix[q]
            ok = [r for r in rows if r[kp] in "ACGT" and r[kq] in "ACGT"]
            if not ok:
                continue
            e = sum({r[kp], r[kq]} == {r[5], r[6]} for r in ok) / len(ok)
            pairs.append((e, p.replace("Malus_", ""), q.replace("Malus_", "")))
        pairs.sort(reverse=True)
        for e, p, q in pairs[:a.top]:
            prow.append(dict(focal=label, pair=f"{p}+{q}", E=e))
    os.makedirs(a.out, exist_ok=True)

    def write(name, rows):
        keys = list(dict.fromkeys(k for r in rows for k in r))
        with open(os.path.join(a.out, name), "w") as fh:
            fh.write("\t".join(keys) + "\n")
            for r in rows:
                fh.write("\t".join(f"{r.get(k, ''):.4g}" if isinstance(r.get(k), float) else str(r.get(k, ""))
                                   for k in keys) + "\n")
    write("parental_summary.tsv", summ)
    write("parental_D.tsv", Drows)
    write("parental_pairs.tsv", prow)
    print(f"sites: {a.deg}; ancestral = >= {a.anc_agree:.0%} of >= {a.anc_min} called outside-core references")
    if len(groups) == 2:
        (n1, _), (n2, _) = groups
        print(f"\n{'focal':16s} {'het':>7s} {'polar.':>7s} {n1 + ' only':>12s} {n2 + ' only':>12s} {'both':>6s} "
              f"{'neither':>8s}  {n1}/(only) per chromosome")
        for r in summ:
            print(f"{r['focal']:16s} {r['n_het']:7d} {r['n_polarised']:7d} {r[n1 + '_only']:12.3f} {r[n2 + '_only']:12.3f} "
                  f"{r['both']:6.3f} {r['neither']:8.3f}  {r[n1 + '_share_of_only_chrom_min']:.2f}-"
                  f"{r[n1 + '_share_of_only_chrom_max']:.2f}")
    cands = sorted({k for r in Drows for k in r if k not in ("focal", "n_het", "n_polarised")})   # all candidates
    print("\nD_P = share of polarised het sites where candidate P carries the derived allele")
    print(f"{'focal':16s} " + " ".join(f"{c[:6]:>6s}" for c in cands))
    for r in Drows:
        print(f"{r['focal']:16s} " + " ".join(f"{r.get(c, float('nan')):6.3f}" if c in r else f"{'-':>6s}" for c in cands))
    print("\nbest pairs (share of het sites where the two references carry the two different alleles):")
    for lab in dict.fromkeys(p["focal"] for p in prow):
        print(f"  {lab:16s} " + "; ".join(f"{p['pair']} {p['E']:.3f}" for p in prow if p["focal"] == lab))
    plot(a, summ, Drows, groups, cands)
    print(f"-> {a.out}/parental_summary.tsv, parental_D.tsv, parental_pairs.tsv, parental_groups.pdf/.png, "
          f"parental_D.pdf/.png")


def plot(a, summ, Drows, groups, cands):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    if len(groups) == 2:
        (n1, _), (n2, _) = groups
        fig, ax = plt.subplots(figsize=(1.2 + 0.55 * len(summ), 3.2))
        bottom = np.zeros(len(summ))
        for c, col in ((f"{n1}_only", "#335d3b"), (f"{n2}_only", "#7fa37c"), ("both", "#c9b26b"),
                       ("neither", "#d8d4cc")):
            v = np.array([r[c] for r in summ])
            ax.bar(range(len(summ)), v, bottom=bottom, color=col, label=c.replace("_", " "), width=0.7)
            bottom += v
        ax.set_xticks(range(len(summ)))
        ax.set_xticklabels([r["focal"] for r in summ], rotation=60, ha="right", fontsize=7)
        ax.set_ylabel("share of polarised het sites")
        ax.legend(frameon=False, fontsize=6, loc="upper left", bbox_to_anchor=(1, 1))
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        fig.tight_layout()
        for ext in ("pdf", "png"):
            fig.savefig(os.path.join(a.out, f"parental_groups.{ext}"), dpi=300)
        plt.close(fig)
    M = np.array([[r.get(c, np.nan) for c in cands] for r in Drows], float)
    fig, ax = plt.subplots(figsize=(1.5 + 0.38 * len(cands), 1.0 + 0.32 * len(Drows)))
    im = ax.imshow(M, cmap="Greens", aspect="auto", vmin=0)
    ax.set_xticks(range(len(cands)))
    ax.set_xticklabels(cands, rotation=60, ha="right", fontsize=7)
    ax.set_yticks(range(len(Drows)))
    ax.set_yticklabels([r["focal"] for r in Drows], fontsize=7)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if np.isfinite(M[i, j]):
                ax.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=5)
    fig.colorbar(im, ax=ax, label="D (derived allele shared)", shrink=0.8)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(a.out, f"parental_D.{ext}"), dpi=300)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["align", "sites", "test"])
    ap.add_argument("--table", default="species_table.tsv")
    ap.add_argument("--orthogroups", default="category/Orthogroups.tsv")
    ap.add_argument("--treedir", default="tree")
    ap.add_argument("--out", default="parental")
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--reuse", help="copy alignments from this folder (align)")
    ap.add_argument("--no-mafft", action="store_true", help="testing only: assume equal-length CDS")
    ap.add_argument("--focal", nargs="*", default=[], help="LABEL=SPECIES[=VCF] (sites)")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--group", nargs="*", default=["cladeI=sylvestris,domestica", "cladeII=baccata"])
    ap.add_argument("--deg", choices=["all", "4", "0"], default="all", help="site class used in test")
    ap.add_argument("--anc-min", type=int, default=5)
    ap.add_argument("--anc-agree", type=float, default=0.8)
    ap.add_argument("--pair-candidates", nargs="*", default=[],
                    help="epithets allowed in pairs (default: all)")
    ap.add_argument("--top", type=int, default=5)
    a = ap.parse_args()
    {"align": cmd_align, "sites": cmd_sites, "test": cmd_test}[a.step](a)


if __name__ == "__main__":
    main()
