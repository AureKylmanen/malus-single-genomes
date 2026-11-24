#!/usr/bin/env python3
"""gc_conservative.py - piN/piS restricted to GC-conservative changes, to test whether the core / outside-core
difference in piN/piS could come from GC-biased gene conversion (gBGC) or mutation-spectrum differences.

Used for: Supplementary Table (lineage): GC-conservative sites.

Logic. gBGC favours S (G/C) over W (A/T) alleles at W/S polymorphisms and does nothing to W<->W (A<->T) and
S<->S (C<->G) polymorphisms. If the lineage difference in piN/piS were caused by gBGC acting differently on
0-fold and 4-fold sites (they differ in GC content), it should vanish or shrink when only GC-conservative
heterozygous sites are counted.
Every 0-fold or 4-fold site has exactly one GC-conservative alternative base (A<->T at a W site, C<->G at an S
site) and two GC-changing ones, so the site counts of pin_pis.py are the right denominators up to a constant that
cancels in the ratio. Because the two GC-conservative changes are different transversions with their own
mutation rates, they are also reported separately (A<->T on W sites only, C<->G on S sites only): a
difference in W/S composition between 0-fold and 4-fold sites then cannot enter the ratio.
Classes (heterozygous sites, unpolarised; no ancestral state is needed):
  all      every het (reproduces pin_pis.py; checked against selection/v2/<sp>.pinpis_summary.tsv)
  gccons   A/T or C/G hets              / all 0- or 4-fold sites
  AT       A/T hets                     / 0- or 4-fold sites with reference base A or T
  CG       C/G hets                     / 0- or 4-fold sites with reference base C or G
  gcchg    A/C, A/G, T/C, T/G hets      / all 0- or 4-fold sites (GC-changing, affected by gBGC)
Sites, transcripts and filters are exactly those of pin_pis.py (imported), on the same het-only VCF.

Steps (Run from the working directory)
  run       per species: selection/gc/<sp>.gc_genes.tsv (per gene: 0/4-fold sites by reference base W/S,
            hets by class). Runs in the background (nohup) with --jobs species in parallel.
  summary   per species x gene set (all, og_shared, og_shared_len, busco_shared as in 03_gene_sets.py) x class:
            piN/piS with gene-bootstrap 95% CI -> selection/gc/gc_pinpis.tsv; lineage summary
            (core / outside-core means, ratio, exact permutation p on species values, as in 03_gene_sets.py; and the
            ratio of the gccons lineage effect to the all-sites effect) -> selection/gc/gc_lineage.tsv
Usage
  nohup python3 scripts/05_lineage/gc_conservative.py run --jobs 8 > selection/gc/run.log 2>&1 &
  python3 scripts/05_lineage/gc_conservative.py summary
Needs pin_pis.py and 03_gene_sets.py in the same folder; pysam, biopython, numpy.
"""
import argparse
import csv
import importlib.util
import os
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
W, S = set("AT"), set("CG")
CLASSES = ("all", "gccons", "AT", "CG", "gcchg")
# per-gene columns: sites 0-fold W, 0-fold S, 4-fold W, 4-fold S; hets per fold x (AT, CG, gcchg)
SITE_COLS = ["s0_W", "s0_S", "s4_W", "s4_S"]
HET_COLS = ["h0_AT", "h0_CG", "h0_chg", "h4_AT", "h4_CG", "h4_chg"]


def load(name, fname):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, fname))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def het_class(a, b):
    if {a, b} <= W:
        return "AT"
    if {a, b} <= S:
        return "CG"
    return "chg"


# ------------------------------------------------------------------ run
def run_species(sp, fasta, gff, vcf, outdir, only_pass=True):
    import pysam
    m08 = load("m08", "../01_pinpis/pin_pis.py")
    cds, gene_of = m08.read_gff(gff)
    genome = pysam.FastaFile(fasta)
    cds = {t: s for t, s in cds.items() if s[0][0] in set(genome.references)}
    contigs = m08.vcf_contigs(vcf)
    vf = pysam.VariantFile(vcf)
    samples = list(vf.header.samples)
    if len(samples) != 1:
        raise RuntimeError(f"{vcf}: {len(samples)} samples, expected one")
    sample = samples[0]
    reps, _ = m08.representative_transcripts(genome, cds, gene_of, contigs)
    by_chrom = defaultdict(list)
    for g, (tid, chrom, seq, pos) in reps.items():
        by_chrom[chrom].append((g, tid, seq, pos))
    sites = defaultdict(lambda: [0, 0, 0, 0])
    hets = defaultdict(lambda: [0] * 6)
    info = {}
    n_bad_ref = 0
    for chrom in sorted(by_chrom):
        site, mult = {}, defaultdict(int)
        for g, tid, seq, pos in by_chrom[chrom]:
            info[g] = (tid, chrom)
            for i in range(0, len(seq) - 3, 3):
                codon = seq[i:i + 3]
                if codon not in m08.DEG:
                    continue
                for j, d in enumerate(m08.DEG[codon]):
                    if d in (0, 4):
                        p = pos[i + j]
                        mult[p] += 1
                        site[p] = (g, 0 if d == 0 else 1)
        for p, k in mult.items():
            if k > 1:
                del site[p]
        ref_seq = genome.fetch(chrom).upper()
        for p, (g, idx) in site.items():
            b = ref_seq[p]
            col = 2 * idx + (0 if b in W else 1)
            sites[g][col] += 1
        for rec in vf.fetch(chrom):
            if only_pass and not m08.passes_filter(rec):
                continue
            if not m08.is_biallelic_snp(rec) or not m08.is_het(rec, sample):
                continue
            hit = site.get(rec.pos - 1)
            if hit is None:
                continue
            g, idx = hit
            a, b = rec.ref.upper(), rec.alts[0].upper()
            if a not in "ACGT" or b not in "ACGT":
                continue
            if a != ref_seq[rec.pos - 1]:
                n_bad_ref += 1
            k = {"AT": 0, "CG": 1, "chg": 2}[het_class(a, b)]
            hets[g][3 * idx + k] += 1
    os.makedirs(outdir, exist_ok=True)
    out = os.path.join(outdir, f"{sp}.gc_genes.tsv")
    with open(out + ".tmp", "w") as fh:
        fh.write("gene\ttranscript\tchrom\t" + "\t".join(SITE_COLS + HET_COLS) + "\n")
        for g in sorted(sites):
            tid, chrom = info[g]
            fh.write(f"{g}\t{tid}\t{chrom}\t" + "\t".join(str(x) for x in sites[g] + hets[g]) + "\n")
    os.replace(out + ".tmp", out)
    s = np.array([sites[g] for g in sites]).sum(0)
    h = np.array([hets[g] for g in sites]).sum(0)
    return sp, dict(genes=len(sites), s0=int(s[0] + s[1]), s4=int(s[2] + s[3]), h0=int(h[:3].sum()),
                    h4=int(h[3:].sum()), gc0=(s[1] / (s[0] + s[1])), gc4=(s[3] / (s[2] + s[3])), bad_ref=n_bad_ref)


def cmd_run(a):
    table = [r for r in read_tsv(a.table) if r["include"].strip().lower() == "yes" and r["species"].startswith("Malus_")]
    if a.only:
        table = [r for r in table if r["species"] in a.only or r["species"].replace("Malus_", "") in a.only]
    jobs = []
    for r in table:
        sp = r["species"]
        vcf = r.get("vcf") or a.vcf_pattern.format(sp=sp)
        out = os.path.join(a.outdir, f"{sp}.gc_genes.tsv")
        if os.path.exists(out) and not a.force:
            print(f"{sp}: done already ({out})")
            continue
        for p in (r["fasta"], r["gff"], vcf):
            if not os.path.exists(p):
                sys.exit(f"{sp}: {p} not found")
        jobs.append((sp, r["fasta"], r["gff"], vcf))
    print(f"{len(jobs)} species, {a.jobs} in parallel", flush=True)
    with ProcessPoolExecutor(max_workers=a.jobs) as ex:
        futs = {ex.submit(run_species, sp, f, g, v, a.outdir): sp for sp, f, g, v in jobs}
        for fu in as_completed(futs):
            sp = futs[fu]
            try:
                _, d = fu.result()
            except Exception as e:  # noqa: BLE001
                print(f"FAILED {sp}: {e}", flush=True)
                continue
            chk = ""
            sf = os.path.join(a.seldir, f"{sp}.pinpis_summary.tsv")
            if os.path.exists(sf):
                o = read_tsv(sf)[0]
                same = (int(o["0fold_sites"]), int(o["4fold_sites"]), int(o["0fold_het"]), int(o["4fold_het"])) == \
                       (d["s0"], d["s4"], d["h0"], d["h4"])
                chk = "matches 08" if same else (f"DIFFERS from pin_pis.py (pin_pis.py: {o['0fold_sites']} {o['4fold_sites']} "
                                                 f"{o['0fold_het']} {o['4fold_het']})")
            print(f"{sp}: {d['genes']} genes, sites 0/4-fold {d['s0']}/{d['s4']}, hets {d['h0']}/{d['h4']}, "
                  f"GC 0-fold {d['gc0']:.3f} 4-fold {d['gc4']:.3f}; {chk}"
                  + (f"; {d['bad_ref']} hets with REF != FASTA" if d["bad_ref"] else ""), flush=True)


# ------------------------------------------------------------------ summary
def class_counts(row):
    """row: SITE_COLS + HET_COLS ints -> {class: (het0, sites0, het4, sites4)}"""
    s0W, s0S, s4W, s4S, h0A, h0C, h0X, h4A, h4C, h4X = row
    s0, s4 = s0W + s0S, s4W + s4S
    return {"all": (h0A + h0C + h0X, s0, h4A + h4C + h4X, s4),
            "gccons": (h0A + h0C, s0, h4A + h4C, s4),
            "AT": (h0A, s0W, h4A, s4W),
            "CG": (h0C, s0S, h4C, s4S),
            "gcchg": (h0X, s0, h4X, s4)}


def pooled(arr, boot, rng):
    def ratio(x):
        s = x.sum(0)
        return (s[0] / s[1]) / (s[2] / s[3]) if s[1] and s[3] and s[2] else np.nan
    w = ratio(arr)
    bs = [ratio(arr[rng.integers(0, len(arr), len(arr))]) for _ in range(boot)]
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    s = arr.sum(0)
    return w, lo, hi, s


def cmd_summary(a):
    m13 = load("m13", "../02_gene_sets/03_gene_sets.py")
    sps = [r["species"] for r in read_tsv(a.table)
           if r["include"].strip().lower() == "yes" and r["species"].startswith("Malus_")]
    genes = {}
    for sp in sps:
        f = os.path.join(a.outdir, f"{sp}.gc_genes.tsv")
        if not os.path.exists(f):
            sys.exit(f"missing {f} (run first)")
        genes[sp] = {m13.sanitize(r["gene"]): [int(r[c]) for c in SITE_COLS + HET_COLS] for r in read_tsv(f)}
    # gene sets as in 03_gene_sets.py
    sets = {"all": {sp: set(genes[sp]) for sp in sps}}
    import glob
    busco = {}
    for sp in sps:
        t = glob.glob(os.path.join(a.treedir, "busco", sp, "run_*", "full_table.tsv"))
        if t:
            busco[sp] = m13.busco_single(t[0])
    if len(busco) == len(sps):
        shared = set.intersection(*(set(d) for d in busco.values()))
        sets["busco_shared"] = {sp: {busco[sp][i] for i in shared} & set(genes[sp]) for sp in sps}
    if os.path.exists(a.orthogroups):
        ogs, _ = m13.shared_orthogroups(a.orthogroups, sps, genes)
        sets["og_shared"] = {sp: {mm[sp] for mm in ogs.values()} for sp in sps}
        faas = {sp: os.path.join(a.treedir, f"{sp}.faa") for sp in sps}
        if all(os.path.exists(p) for p in faas.values()):
            L = {sp: m13.faa_lengths(p) for sp, p in faas.items()}
            keep = {}
            for og, mm in ogs.items():
                ls = [L[sp].get(mm[sp]) for sp in sps]
                if any(not v for v in ls):
                    continue
                med = float(np.median(ls))
                if max(abs(v - med) / med for v in ls) <= a.len_tol:
                    keep[og] = mm
            sets["og_shared_len"] = {sp: {mm[sp] for mm in keep.values()} for sp in sps}
    grp_args = argparse.Namespace(groups=a.groups, tree=a.tree, core=a.core, outgroup="Pyrus_betulifolia")
    group, gdesc = m13.assign_groups(grp_args, ".", sps)
    rng = np.random.default_rng(1)
    rows = []
    for gs, sel in sets.items():
        for sp in sps:
            arr = {c: [] for c in CLASSES}
            for g in sel[sp]:
                for c, v in class_counts(genes[sp][g]).items():
                    arr[c].append(v)
            for c in CLASSES:
                x = np.array(arr[c], dtype=float)
                w, lo, hi, s = pooled(x, a.boot, rng)
                rows.append(dict(species=sp, group=group[sp], gene_set=gs, cls=c, n_genes=len(x),
                                 het0=int(s[0]), sites0=int(s[1]), het4=int(s[2]), sites4=int(s[3]),
                                 piN_piS=w, ci_low=lo, ci_high=hi))
    os.makedirs(a.outdir, exist_ok=True)
    out = os.path.join(a.outdir, "gc_pinpis.tsv")
    with open(out, "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        wr.writeheader()
        for r in rows:
            wr.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})
    by = {(r["species"], r["gene_set"], r["cls"]): r for r in rows}
    print(f"groups: {gdesc}\n")
    print(f"{'gene set':14s} {'class':7s} {'core mean [range]':>24s} {'outside mean [range]':>24s} "
          f"{'ratio':>6s} {'overlap':>7s} {'p':>8s} {'log-effect / all':>16s} {'min hets':>9s}")
    lin = []
    for gs in sets:
        eff_all = None
        for c in CLASSES:
            core = [by[(sp, gs, c)]["piN_piS"] for sp in sps if group[sp] == "core"]
            outs = [by[(sp, gs, c)]["piN_piS"] for sp in sps if group[sp] == "outside core"]
            if not core or not outs or any(np.isnan(core + outs)):
                continue
            eff = float(np.mean(np.log(outs)) - np.mean(np.log(core)))   # species weighted equally
            if c == "all":
                eff_all = eff
            p = m13.perm_p(core, outs)
            ov = "yes" if max(core) >= min(outs) else "none"
            mh = min(min(by[(sp, gs, c)]["het0"], by[(sp, gs, c)]["het4"]) for sp in sps)
            rel = eff / eff_all if eff_all else float("nan")
            lin.append(dict(gene_set=gs, cls=c, core_mean=np.mean(core), core_min=min(core), core_max=max(core),
                            out_mean=np.mean(outs), out_min=min(outs), out_max=max(outs),
                            ratio_geomean=float(np.exp(eff)), overlap=ov, perm_p=p, effect_rel_all=rel,
                            min_hets=mh))
            print(f"{gs:14s} {c:7s} {np.mean(core):.3f} [{min(core):.3f}-{max(core):.3f}]     "
                  f"{np.mean(outs):.3f} [{min(outs):.3f}-{max(outs):.3f}]     {np.exp(eff):6.3f} {ov:>7s} "
                  f"{p:8.2g} {rel:16.2f} {mh:9d}")
        print()
    lp = os.path.join(a.outdir, "gc_lineage.tsv")
    with open(lp, "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(lin[0]), delimiter="\t")
        wr.writeheader()
        for r in lin:
            wr.writerow({k: (f"{v:.5g}" if isinstance(v, float) else v) for k, v in r.items()})
    print("ratio = geometric mean outside / core (species weighted equally); p = exact permutation test on "
          "species values (as 03_gene_sets.py, no phylogeny);\nlog-effect / all = lineage effect of this class relative to "
          "all hets (1 = unchanged, 0 = gone); min hets = fewest 0- or 4-fold hets of any species")
    print(f"-> {out}\n-> {lp}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["run", "summary"])
    ap.add_argument("--table", default="species_table.tsv")
    ap.add_argument("--vcf-pattern", default="{sp}/vcf/het_only.vcf.gz",
                    help="het-only VCF per species (as used by pin_pis.py), if the table has no 'vcf' column")
    ap.add_argument("--seldir", default="selection/v2", help="pin_pis.py outputs, for the consistency check")
    ap.add_argument("--outdir", default="selection/gc")
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--treedir", default="tree")
    ap.add_argument("--tree", default="tree/concat.treefile")
    ap.add_argument("--orthogroups", default="category/Orthogroups.tsv")
    ap.add_argument("--groups", default="tree")
    ap.add_argument("--core", default="Malus_domestica,Malus_baccata")
    ap.add_argument("--len-tol", type=float, default=0.2)
    ap.add_argument("--boot", type=int, default=500)
    a = ap.parse_args()
    {"run": cmd_run, "summary": cmd_summary}[a.step](a)


if __name__ == "__main__":
    main()
