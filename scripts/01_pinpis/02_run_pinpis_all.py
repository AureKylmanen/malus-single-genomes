#!/usr/bin/env python3
"""
02_run_pinpis_all.py - run pin_pis.py (QC + piN/piS) and omega_null.py (per-gene null model) for every usable species
and merge the results into one cross-species table.

Used for: Supplementary Table (species); hom-ALT/het ratios.

Step 1  build the species table (auto-detected; check and edit it before running):
    python3 02_run_pinpis_all.py table
  -> species_table.tsv  (species, include, fasta, gff, vcf, annotation, gff_genes_on_vcf, note)
  FASTA = the *_genomic.fna in the species folder whose contigs contain all VCF contigs
          (i.e. the reference the reads were actually mapped to).
  GFF   = Malus_domestica: NCBI GDT2T GFF; others: gff_ncbi_coords/<sp>.<acc>.gff.gz (annotation
          renamed to the NCBI sequence IDs), else liftoff/<sp>.<acc>.liftoff.gff3_polished. The GFF accession must match the
          FASTA accession; gff_genes_on_vcf = fraction of GFF genes on VCF contigs (should be ~1).
  include = no for polyploid references, DP < 10, no annotation, or FASTA/GFF mismatch.

Step 2  run everything (skips outputs that already exist; --force to redo):
    python3 02_run_pinpis_all.py run --jobs 4
  per species, in --outdir: <sp>.stitch_qc.tsv, <sp>.pinpis_genes.tsv, <sp>.pinpis_summary.tsv,
  <sp>.pinpis_genes.null.tsv, <sp>.pinpis_genes.null_summary.tsv, <sp>.homalt.txt
  combined: pinpis_all_species.tsv

    python3 02_run_pinpis_all.py combine     # only re-merge existing outputs

Run from the working directory (or set --base). Needs pin_pis.py and omega_null.py in the
same folder as this script; bcftools on PATH for the hom-ALT count (pysam fallback, slower).
"""
import argparse
import csv
import glob
import gzip
import os
import shutil
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed

import pysam

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT_08 = os.path.join(HERE, "pin_pis.py")
SCRIPT_10 = os.path.join(HERE, "omega_null.py")

# Li et al. 2025 gene counts; asiatica reference (MA, GCA_033882615.1) is diploid
POLYPLOID = {"angustifolia", "hupehensis", "x_platycarpa", "rockii", "sieboldii",
             "sikkimensis", "toringoides", "transitoria", "xiaojinensis"}
MIN_DP = 10
TABLE_COLS = ["species", "include", "fasta", "gff", "vcf", "annotation", "gff_genes_on_vcf", "note"]


# ------------------------------------------------------------------ helpers
def acc_of(path):
    """GCA_047225605.1 / GCF_042453785.1 from a file name, or ''."""
    b = os.path.basename(path)
    for pre in ("GCA_", "GCF_"):
        i = b.find(pre)
        if i >= 0:
            return b[i:i + 15]
    return ""


def read_summary(path):
    rows = {}
    if os.path.exists(path):
        with open(path) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                rows[r["species"]] = r
    return rows


def vcf_contigs(vcf):
    try:
        return set(pysam.TabixFile(vcf).contigs)
    except (OSError, ValueError):
        return set()


def gff_gene_seqids(gff):
    op = gzip.open if gff.endswith(".gz") else open
    seqids = []
    with op(gff, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            c = line.split("\t", 3)
            if len(c) > 2 and c[2] == "gene":
                seqids.append(c[0])
    return seqids


def find_fasta(sp_dir, contigs):
    """The *.fna (uncompressed, indexed) in the species folder that contains all VCF contigs."""
    hits = []
    for f in sorted(glob.glob(os.path.join(sp_dir, "*.fna"))):
        fai = f + ".fai"
        if not os.path.exists(fai):
            continue
        with open(fai) as fh:
            refs = {l.split("\t", 1)[0] for l in fh}
        if contigs and contigs <= refs:
            hits.append(f)
    return hits


def find_gff(base, sp, fasta):
    ep = sp.replace("Malus_", "")
    acc = acc_of(fasta)
    # NCBI annotation for the same assembly in the species folder (domestica, sylvestris, ...)
    if acc:
        cand = sorted(c for c in glob.glob(os.path.join(base, sp, f"{acc}*_genomic.gff*"))
                      if not c.endswith((".tbi", ".csi", ".fai")))
        if cand:
            return cand[0], "NCBI RefSeq" if acc.startswith("GCF_") else "NCBI GenBank"
    for pat, src in ((f"gff_ncbi_coords/{ep}.*.gff.gz", "GWH (Li et al. 2025), seqids renamed"),
                     (f"liftoff/{ep}.*.liftoff.gff3_polished", "GWH (Li et al. 2025) via Liftoff"),
                     (f"liftoff/{ep}.*.liftoff.gff3", "GWH (Li et al. 2025) via Liftoff (unpolished)")):
        cand = sorted(glob.glob(os.path.join(base, pat)))
        if cand:
            same = [c for c in cand if acc and acc in os.path.basename(c)]
            return (same or cand)[0], src
    return "", ""


# ------------------------------------------------------------------ table
def cmd_table(args):
    out = os.path.join(args.base, args.table)
    if os.path.exists(out) and not args.force:
        sys.exit(f"{out} exists; edit it, or rerun with --force to rebuild")
    het = read_summary(os.path.join(args.base, "het_only_summary.tsv"))
    rows = []
    for sp_dir in sorted(glob.glob(os.path.join(args.base, "Malus_*/"))):
        sp = os.path.basename(sp_dir.rstrip("/"))
        ep = sp.replace("Malus_", "")
        vcf = os.path.join(sp_dir, "vcf", "het_only.vcf.gz")
        row = dict(species=sp, include="no", fasta="", gff="", vcf=vcf, annotation="",
                   gff_genes_on_vcf="", note="")
        notes = []
        contigs = vcf_contigs(vcf)
        if not contigs:
            row["note"] = "no het_only.vcf.gz (run 01_het_only_vcf.sh)"
            rows.append(row)
            continue
        fas = find_fasta(sp_dir, contigs)
        if len(fas) != 1:
            notes.append(f"{len(fas)} FASTA match VCF contigs")
        if fas:
            row["fasta"] = fas[0]
            gff, src = find_gff(args.base, sp, fas[0])
            row["gff"], row["annotation"] = gff, src
            if gff:
                if sp != "Malus_domestica" and acc_of(fas[0]) not in os.path.basename(gff):
                    notes.append(f"GFF accession != FASTA accession {acc_of(fas[0])}")
                seq = gff_gene_seqids(gff)
                frac = sum(s in contigs for s in seq) / len(seq) if seq else 0
                row["gff_genes_on_vcf"] = f"{frac:.3f}"
                if frac < 0.9:
                    notes.append("GFF seqids do not match VCF contigs")
            else:
                notes.append("no annotation")
        dp = int(het.get(sp, {}).get("mean_dp", 0) or 0)
        if ep in POLYPLOID:
            notes.append("polyploid reference")
        if dp < MIN_DP:
            notes.append(f"mean DP {dp}")
        ok = bool(row["fasta"] and row["gff"]) and not any(
            n.startswith(("polyploid", "mean DP", "GFF", "no ", "0 FASTA")) for n in notes)
        row["include"] = "yes" if ok else "no"
        row["note"] = "; ".join(notes)
        rows.append(row)
        print(f"{row['include']:>3}  {sp:24s} {row['annotation'] or '-':45s} {row['note']}")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=TABLE_COLS, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"\n{sum(r['include'] == 'yes' for r in rows)} of {len(rows)} species included -> {out}")
    print("Check it (and edit include/paths) before: 02_run_pinpis_all.py run")


# ------------------------------------------------------------------ run
def sh(cmd, log):
    with open(log, "a") as fh:
        fh.write("$ " + " ".join(cmd) + "\n")
        fh.flush()
        r = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        raise RuntimeError(f"failed ({r.returncode}): {' '.join(cmd[:3])} ... see {log}")


def count_homalt(concat):
    if shutil.which("bcftools"):
        p1 = subprocess.Popen(["bcftools", "view", "-H", "-i", 'GT="AA"', concat], stdout=subprocess.PIPE)
        n = sum(1 for _ in p1.stdout)
        p1.wait()
        return n
    n = 0
    vf = pysam.VariantFile(concat)
    s = list(vf.header.samples)[0]
    for rec in vf:
        gt = rec.samples[s]["GT"]
        if gt and None not in gt and len(set(gt)) == 1 and gt[0] > 0:
            n += 1
    return n


def run_species(row, outdir, force, sims, boot):
    sp = row["species"]
    log = os.path.join(outdir, f"{sp}.log")
    pre = os.path.join(outdir, sp)
    common = ["--species", sp, "--fasta", row["fasta"], "--gff", row["gff"], "--outdir", outdir]
    py = sys.executable
    done = []
    if force or not os.path.exists(pre + ".stitch_qc.tsv"):
        sh([py, SCRIPT_08, "--qc"] + common, log); done.append("qc")
    if force or not os.path.exists(pre + ".pinpis_summary.tsv"):
        sh([py, SCRIPT_08] + common + ["--vcf", row["vcf"], "--boot", str(boot)], log); done.append("08")
    if force or not os.path.exists(pre + ".pinpis_genes.null_summary.tsv"):
        sh([py, SCRIPT_10, pre + ".pinpis_genes.tsv", "--sims", str(sims)], log); done.append("null")
    ha = pre + ".homalt.txt"
    concat = os.path.join(os.path.dirname(row["vcf"]), "concat.vcf.gz")
    if (force or not os.path.exists(ha)) and os.path.exists(concat):
        with open(ha, "w") as fh:
            fh.write(f"{count_homalt(concat)}\n")
        done.append("homalt")
    return sp, done


def cmd_run(args):
    table = os.path.join(args.base, args.table)
    if not os.path.exists(table):
        sys.exit(f"no {table}; run: 02_run_pinpis_all.py table")
    outdir = os.path.join(args.base, args.outdir)
    os.makedirs(outdir, exist_ok=True)
    with open(table) as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["include"].strip().lower() == "yes"]
    if args.only:
        rows = [r for r in rows if r["species"] in args.only]
    print(f"{len(rows)} species, {args.jobs} in parallel; logs in {outdir}/<species>.log")
    failed = []
    with ProcessPoolExecutor(max_workers=args.jobs) as ex:
        futs = {ex.submit(run_species, r, outdir, args.force, args.sims, args.boot): r["species"] for r in rows}
        for f in as_completed(futs):
            sp = futs[f]
            try:
                _, done = f.result()
                print(f"  {sp}: {', '.join(done) if done else 'already done'}")
            except Exception as e:
                failed.append(sp)
                print(f"  {sp}: FAILED - {e}")
    cmd_combine(args)
    if failed:
        print(f"\nFailed: {' '.join(failed)}")


# ------------------------------------------------------------------ combine
def qc_bad_multi(path):
    if not os.path.exists(path):
        return ""
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["method"] == "fixed" and r["exon_class"] == "multi_exon":
                return r["pct_bad"]
    return ""


def ref_group(ratio):
    if ratio == "":
        return ""
    r = float(ratio)
    return "reference individual" if r < 0.05 else ("same population" if r < 1 else "divergent")


def cmd_combine(args):
    outdir = os.path.join(args.base, args.outdir)
    with open(os.path.join(args.base, args.table)) as fh:
        table = {r["species"]: r for r in csv.DictReader(fh, delimiter="\t")}
    het = read_summary(os.path.join(args.base, "het_only_summary.tsv"))
    cols = ["species", "annotation", "n_genes", "piN", "piS", "piN_piS", "ci_low", "ci_high",
            "mean_dp", "het_kept", "homalt", "homalt_het_ratio", "ref_group",
            "qc_multi_exon_pct_bad", "omega_gt1_obs", "omega_gt1_exp", "obs_over_exp", "n_genes_q05"]
    out_rows = []
    for sp in sorted(table):
        pre = os.path.join(outdir, sp)
        s = read_summary(pre + ".pinpis_summary.tsv").get(sp)
        if not s:
            continue
        n = read_summary(pre + ".pinpis_genes.null_summary.tsv").get(sp, {})
        h = het.get(sp, {})
        ha = open(pre + ".homalt.txt").read().strip() if os.path.exists(pre + ".homalt.txt") else ""
        ratio = f"{int(ha) / int(h['n_het_kept']):.3f}" if ha and h.get("n_het_kept", "0") != "0" else ""
        def frac(a, b):
            return f"{float(a) / float(b):.4f}" if a not in ("", None) and b not in ("", None) and float(b) else ""
        out_rows.append(dict(
            species=sp, annotation=table[sp]["annotation"], n_genes=s["n_genes"],
            piN=s["piN"], piS=s["piS"], piN_piS=s["piN_piS"], ci_low=s["ci_low"], ci_high=s["ci_high"],
            mean_dp=h.get("mean_dp", ""), het_kept=h.get("n_het_kept", ""), homalt=ha,
            homalt_het_ratio=ratio, ref_group=ref_group(ratio),
            qc_multi_exon_pct_bad=qc_bad_multi(pre + ".stitch_qc.tsv"),
            omega_gt1_obs=frac(n.get("obs_gt1"), n.get("obs_defined")),
            omega_gt1_exp=frac(n.get("exp_gt1"), n.get("exp_defined")),
            obs_over_exp=n.get("obs_over_exp", ""), n_genes_q05=n.get("n_q05", "")))
    out = os.path.join(outdir, "pinpis_all_species.tsv")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)
    print(f"\n{'species':24s} {'genes':>6s} {'piS':>9s} {'piN/piS':>8s} {'95% CI':>15s} {'homALT/het':>10s} {'w>1 o/e':>8s} {'q<.05':>5s} {'QC bad%':>7s}")
    for r in out_rows:
        print(f"{r['species']:24s} {r['n_genes']:>6s} {float(r['piS']):9.5f} {float(r['piN_piS']):8.3f} "
              f"{r['ci_low']:>7s}-{r['ci_high']:<7s} {r['homalt_het_ratio']:>10s} {r['obs_over_exp']:>8s} "
              f"{r['n_genes_q05']:>5s} {r['qc_multi_exon_pct_bad']:>7s}")
    print(f"-> {out}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["table", "run", "combine"])
    ap.add_argument("--base", default=".", help="malus working dir (default: current dir)")
    ap.add_argument("--table", default="species_table.tsv", help="relative to --base")
    ap.add_argument("--outdir", default="selection/v2", help="relative to --base")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--sims", type=int, default=1000)
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--only", nargs="+", help="run only these species (e.g. Malus_baccata)")
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    args.base = os.path.abspath(args.base)
    {"table": cmd_table, "run": cmd_run, "combine": cmd_combine}[args.step](args)


if __name__ == "__main__":
    main()
