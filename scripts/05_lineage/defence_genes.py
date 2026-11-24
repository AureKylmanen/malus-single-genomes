#!/usr/bin/env python3
"""defence_genes.py - piN/piS and piS of pathogen-defence genes against the genome background, in single
genomes and population samples (the plant equivalent of MHC / pathogen-defence genes).

Used for: Supplementary Note S4: defence genes.

Plant analogues of the MHC: the NLR immune receptors (NB-ARC domain; TIR-NLR and CC/other NLR) are the classic
plant genes under diversifying and balancing selection, with high diversity and often high piN/piS; LRR receptor-
like kinases (pattern-recognition receptors) are the second class. The S-RNase of the gametophytic self-
incompatibility locus is the other textbook balanced polymorphism in Malus, but S-alleles are so divergent that
reads of a non-reference allele mostly do not map: short-read heterozygosity at the S-locus is NOT reliable, so
RNase T2 genes are reported for completeness only.
What it can show for the paper: (i) whether defence genes keep high diversity (piS) and relaxed/diversifying
piN/piS in every species, including domestica (a reservoir of variation for breeding); (ii) whether the core /
outside difference is in these genes too; (iii) in the population samples, domestica vs sylvestris at these genes.

Caveat (state in any text): NLRs sit in clusters of paralogs with copy-number variation between individuals.
Reads from paralogs absent from the reference map to the copy that is there and create false heterozygous sites.
--single-copy keeps only class genes that are the sole copy of their species in their orthogroup (Orthogroups.tsv)
- the conservative version; report both.

Steps (Run from the working directory)
  hmm    hmmsearch (HMMER 3) of the Pfam models below on tree/<species>.faa (longest valid protein per gene, same
         gene IDs as the pin_pis.py per-gene tables) -> defence/<species>.domtbl, defence/classes.tsv (species, gene, class).
         Needs Pfam-A.hmm (--pfam; --download fetches it from the EBI FTP, ~300 MB gz). Domains count with the Pfam
         gathering threshold (--cut_ga).
           NLR      NB-ARC PF00931 (TNL if also TIR PF01582; RNL if RPW8 PF05659; else CNL/other = 'NLR_other')
           LRR_RLK  protein kinase (PF00069 or PF07714) + any LRR model, no NB-ARC
           RNaseT2  PF00445 (S-RNase family; unreliable from short reads, see above)
  test   per species (include = yes Malus, plus --outgroup if its per-gene table exists): class vs all other genes,
         ratio of sums; 1,000 gene bootstraps for class/background ratios of piN/piS and piS.
         Population samples (--pop LABEL=DIR, 01_dfe_sfs.py sfs output): pi0, pi4, pi0/pi4 per class from the per-gene spectra.
         -> defence/defence_species.tsv, defence_pops.tsv, defence_ratio_species.pdf/.png (class/background piN/piS
            per species), defence_pis_species.pdf/.png (class/background piS) - separate figures.
Usage
  python3 scripts/05_lineage/defence_genes.py hmm --pfam Pfam-A.hmm --cpu 24
  python3 scripts/05_lineage/defence_genes.py test --pop "sylvestris DK=popval_sylvestris_dk/population/dfe" \\
          "domestica=popval_domestica/population/dfe" "baccata=popval_baccata/population/dfe" \\
          "ioensis=popval_ioensis/population/dfe"
  ... test --single-copy --orthogroups category/Orthogroups.tsv --tag sc     (conservative version)
"""
import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
from collections import defaultdict

import numpy as np

NBARC, TIR, RPW8 = "PF00931", "PF01582", "PF05659"
KINASE = {"PF00069", "PF07714"}
LRR = {"PF00560", "PF07723", "PF07725", "PF12799", "PF13306", "PF13516", "PF13855", "PF18805", "PF18837",
       "PF23598", "PF08263"}   # PF08263 = LRRNT_2 (N-terminal LRR of plant RLKs)
RNASET2 = "PF00445"
MODELS = sorted({NBARC, TIR, RPW8, RNASET2} | KINASE | LRR)
CORE = {"baccata", "domestica", "floribunda", "melliana", "micromalus", "prunifolia", "spectabilis", "sylvestris"}
CLASSES = ["NLR", "TNL", "NLR_other", "LRR_RLK", "RNaseT2"]


def sanitize(x):
    return re.sub(r"[^A-Za-z0-9_.-]", "_", x.replace("gene-", ""))


def species_list(table, outgroup):
    with open(table) as fh:
        sps = [r["species"] for r in csv.DictReader(fh, delimiter="\t")
               if r["include"].strip().lower() == "yes" and r["species"].startswith("Malus_")]
    return sps + ([outgroup] if outgroup else [])


# ------------------------------------------------------------------ hmm
def cmd_hmm(a):
    for tool in ("hmmsearch", "hmmfetch"):
        if not shutil.which(tool):
            sys.exit(f"{tool} not found (conda install -c bioconda hmmer)")
    os.makedirs(a.out, exist_ok=True)
    pfam = a.pfam
    if a.download and not os.path.exists(pfam):
        url = "https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz"
        print(f"downloading {url}")
        subprocess.run(f"wget -q -O {pfam}.gz {url} && gunzip {pfam}.gz", shell=True, check=True)
    if not os.path.exists(pfam):
        sys.exit(f"no {pfam} (--pfam, or --download)")
    sub = os.path.join(a.out, "defence_models.hmm")
    if not os.path.exists(sub):
        if not os.path.exists(pfam + ".ssi"):
            subprocess.run(["hmmfetch", "--index", pfam], check=True, stdout=subprocess.DEVNULL)
        # Pfam names are versioned (PF00931.25): map accessions to full names first
        acc = {}
        with open(pfam) as fh:
            for line in fh:
                if line.startswith("ACC"):
                    full = line.split()[1]
                    acc[full.split(".")[0]] = full
        miss = [m for m in MODELS if m not in acc]
        if miss:
            print(f"WARNING: not in {pfam}: {miss}")
        with open(sub, "w") as out:
            for m in MODELS:
                if m in acc:
                    subprocess.run(["hmmfetch", pfam, acc[m]], check=True, stdout=out)
    rows = []
    for sp in species_list(a.table, a.outgroup):
        faa = os.path.join(a.treedir, f"{sp}.faa")
        if not os.path.exists(faa):
            print(f"  skip {sp}: no {faa}")
            continue
        dom = os.path.join(a.out, f"{sp}.domtbl")
        if not os.path.exists(dom) or a.force:
            subprocess.run(["hmmsearch", "--cut_ga", "--cpu", str(a.cpu), "--noali", "-o", os.devnull,
                            "--domtblout", dom, sub, faa], check=True)
        hits = defaultdict(set)
        with open(dom) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.split()
                hits[sanitize(f[0])].add(f[4].split(".")[0])
        n = defaultdict(int)
        for g, d in hits.items():
            for c in classify(d):
                rows.append((sp, g, c))
                n[c] += 1
        print(f"  {sp:26s} " + "  ".join(f"{c} {n[c]}" for c in CLASSES))
    with open(os.path.join(a.out, "classes.tsv"), "w") as fh:
        fh.write("species\tgene\tclass\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    print(f"-> {a.out}/classes.tsv")


def classify(d):
    out = []
    if NBARC in d:
        out.append("NLR")
        out.append("TNL" if TIR in d else "NLR_other")
    elif d & KINASE and d & LRR:
        out.append("LRR_RLK")
    if RNASET2 in d:
        out.append("RNaseT2")
    return out


# ------------------------------------------------------------------ test
def read_genes(seldir, sp):
    f = os.path.join(seldir, f"{sp}.pinpis_genes.tsv")
    if not os.path.exists(f):
        return None
    d = {}
    with open(f) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            try:
                v = (float(r["0fold_het"]), float(r["0fold_sites"]), float(r["4fold_het"]), float(r["4fold_sites"]))
            except (ValueError, KeyError):
                continue
            if v[1] > 0 and v[3] > 0:
                d[sanitize(r["gene"])] = v
    return d


def single_copy(path, sps):
    """species -> set of genes that are the only copy of that species in their orthogroup."""
    out = defaultdict(set)
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        cols = {sp: [i for i, h in enumerate(hdr) if h == sp or h.split(".")[0] == sp] for sp in sps}
        for line in fh:
            c = line.rstrip("\n").split("\t")
            for sp, ii in cols.items():
                if len(ii) != 1 or ii[0] >= len(c):
                    continue
                g = [x.strip() for x in c[ii[0]].split(",") if x.strip()]
                if len(g) == 1:
                    out[sp].add(sanitize(g[0]))
    return out


def ratios(M):
    s = M.sum(0)
    piN, piS = s[0] / s[1], s[2] / s[3]
    return piN / piS, piS


def cmd_test(a):
    cls = defaultdict(lambda: defaultdict(set))   # species -> class -> genes
    with open(os.path.join(a.out, "classes.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            cls[r["species"]][r["class"]].add(r["gene"])
    sps = species_list(a.table, a.outgroup)
    sc = single_copy(a.orthogroups, sps) if a.single_copy else None
    rng = np.random.default_rng(a.seed)
    rows = []
    for sp in sps:
        g = read_genes(a.seldir, sp)
        if g is None or sp not in cls:
            print(f"  skip {sp}: no per-gene table or no class genes")
            continue
        names = list(g)
        M = np.array([g[n] for n in names])
        for c in CLASSES:
            members = cls[sp][c] & (sc[sp] if sc is not None else set(g))
            m = np.array([n in members for n in names])
            if m.sum() < a.min_genes:
                continue
            wc, sc_ = ratios(M[m])
            wb, sb = ratios(M[~m])
            iC, iB = np.nonzero(m)[0], np.nonzero(~m)[0]
            bw, bs = [], []
            for _ in range(a.boot):
                cc = M[rng.choice(iC, len(iC))]
                bb = M[rng.choice(iB, len(iB))]
                w1, s1 = ratios(cc)
                w2, s2 = ratios(bb)
                bw.append(w1 / w2)
                bs.append(s1 / s2)
            ep = sp.replace("Malus_", "")
            rows.append(dict(species=sp, lineage="outgroup" if not sp.startswith("Malus_") else
                             ("core" if ep in CORE else "outside"), cls=c, n_genes=int(m.sum()),
                             piS_class=sc_, piNpiS_class=wc, piS_bg=sb, piNpiS_bg=wb,
                             w_ratio=wc / wb, w_lo=np.percentile(bw, 2.5), w_hi=np.percentile(bw, 97.5),
                             s_ratio=sc_ / sb, s_lo=np.percentile(bs, 2.5), s_hi=np.percentile(bs, 97.5)))
    tag = f"_{a.tag}" if a.tag else ""
    keys = list(rows[0]) if rows else []
    with open(os.path.join(a.out, f"defence_species{tag}.tsv"), "w") as fh:
        fh.write("\t".join(keys) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[k]) if isinstance(r[k], (str, int)) else f"{r[k]:.6g}" for k in keys) + "\n")
    print(f"\n{'species':26s} {'class':10s} {'n':>5s} {'piS cls':>8s} {'piS bg':>8s} {'x piS':>6s} "
          f"{'w cls':>6s} {'w bg':>6s} {'x w (95% CI)':>18s}")
    for r in rows:
        print(f"{r['species']:26s} {r['cls']:10s} {r['n_genes']:5d} {r['piS_class']:8.5f} {r['piS_bg']:8.5f} "
              f"{r['s_ratio']:6.2f} {r['piNpiS_class']:6.3f} {r['piNpiS_bg']:6.3f} "
              f"{r['w_ratio']:6.2f} ({r['w_lo']:.2f}-{r['w_hi']:.2f})")
    for c in CLASSES:
        for lin in ("core", "outside"):
            v = [r["w_ratio"] for r in rows if r["cls"] == c and r["lineage"] == lin]
            s = [r["s_ratio"] for r in rows if r["cls"] == c and r["lineage"] == lin]
            if v:
                print(f"  {c:10s} {lin:8s} n {len(v):2d}: piN/piS class/background geometric mean "
                      f"x{np.exp(np.mean(np.log(v))):.2f}; piS x{np.exp(np.mean(np.log(s))):.2f}")
    # population samples
    prow = []
    for p in a.pop:
        lab, d = p.split("=", 1)
        f = os.path.join(d, "sfs_genes.npz")
        if not os.path.exists(f):
            print(f"  skip population {lab}: no {f}")
            continue
        z = np.load(f)
        A, N = z["A"], int(z["N"])
        genes = [sanitize(str(x)) for x in z["genes"]]
        # species of the population = the class table species whose genes match best
        best = max(cls, key=lambda sp: len(set(genes) & cls[sp]["NLR"]))
        i = np.arange(N + 1)
        wgt = i * (N - i) / (N * (N - 1) / 2)
        pi_g = (A * wgt).sum(2)              # (G, 2) summed pairwise differences
        L_g = A.sum(2)
        for c in CLASSES:
            members = cls[best][c]
            if sc is not None:
                members = members & sc[best]
            m = np.array([g in members for g in genes])
            if m.sum() < a.min_genes:
                continue
            def stat(mask):
                p0, p4 = pi_g[mask, 0].sum() / L_g[mask, 0].sum(), pi_g[mask, 1].sum() / L_g[mask, 1].sum()
                return p0 / p4, p4
            wc, s4c = stat(m)
            wb, s4b = stat(~m)
            iC, iB = np.nonzero(m)[0], np.nonzero(~m)[0]
            bw = []
            for _ in range(a.boot):
                w1 = stat(rng.choice(iC, len(iC)))[0]
                w2 = stat(rng.choice(iB, len(iB)))[0]
                bw.append(w1 / w2)
            prow.append(dict(population=lab, species=best, cls=c, n_genes=int(m.sum()), pi4_class=s4c, pi4_bg=s4b,
                             w_class=wc, w_bg=wb, w_ratio=wc / wb, w_lo=np.percentile(bw, 2.5),
                             w_hi=np.percentile(bw, 97.5)))
    if prow:
        keys = list(prow[0])
        with open(os.path.join(a.out, f"defence_pops{tag}.tsv"), "w") as fh:
            fh.write("\t".join(keys) + "\n")
            for r in prow:
                fh.write("\t".join(str(r[k]) if isinstance(r[k], (str, int)) else f"{r[k]:.6g}" for k in keys) + "\n")
        print(f"\n{'population':16s} {'class':10s} {'n':>5s} {'pi4 cls':>8s} {'pi4 bg':>8s} {'w cls':>6s} {'w bg':>6s} x w (95% CI)")
        for r in prow:
            print(f"{r['population']:16s} {r['cls']:10s} {r['n_genes']:5d} {r['pi4_class']:8.5f} {r['pi4_bg']:8.5f} "
                  f"{r['w_class']:6.3f} {r['w_bg']:6.3f} {r['w_ratio']:5.2f} ({r['w_lo']:.2f}-{r['w_hi']:.2f})")
    plot(rows, a.out, tag)
    print(f"-> {a.out}/defence_species{tag}.tsv" + (f", defence_pops{tag}.tsv" if prow else "")
          + f", defence_ratio_species{tag}.pdf/.png, defence_pis_species{tag}.pdf/.png")


def plot(rows, out, tag):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    col = {"core": "#335d3b", "outside": "#c2585a", "outgroup": "#9a9a9a"}
    show = [c for c in ("NLR", "LRR_RLK") if any(r["cls"] == c for r in rows)]
    for key, lo, hi, ylab, fn in (("w_ratio", "w_lo", "w_hi", r"$\pi_N/\pi_S$ class / background", "ratio"),
                                  ("s_ratio", "s_lo", "s_hi", r"$\pi_S$ class / background", "pis")):
        fig, ax = plt.subplots(figsize=(6.0, 3.2))
        sps = list(dict.fromkeys(r["species"] for r in rows))
        sps.sort(key=lambda s: ({"core": 0, "outside": 1, "outgroup": 2}[next(r["lineage"] for r in rows
                                                                               if r["species"] == s)], s))
        for k, c in enumerate(show):
            dx = (k - (len(show) - 1) / 2) * 0.25
            for i, sp in enumerate(sps):
                r = next((r for r in rows if r["species"] == sp and r["cls"] == c), None)
                if r is None:
                    continue
                ax.errorbar(i + dx, r[key], yerr=[[r[key] - r[lo]], [r[hi] - r[key]]], fmt="o" if k == 0 else "s",
                            color=col[r["lineage"]], ms=4, capsize=1.5, lw=0.8,
                            label=c if i == 0 else None, mfc="white" if k else col[r["lineage"]])
        ax.axhline(1, color="#8c857b", lw=0.6, ls="--")
        ax.set_xticks(range(len(sps)))
        ax.set_xticklabels([s.replace("Malus_", "").replace("_", " ") for s in sps], rotation=60, ha="right", fontsize=7)
        ax.set_ylabel(ylab)
        ax.legend(frameon=False, fontsize=7)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        fig.tight_layout()
        for ext in ("pdf", "png"):
            fig.savefig(os.path.join(out, f"defence_{fn}_species{tag}.{ext}"), dpi=300)
        plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["hmm", "test"])
    ap.add_argument("--table", default="species_table.tsv")
    ap.add_argument("--treedir", default="tree")
    ap.add_argument("--seldir", default="selection/v2")
    ap.add_argument("--outgroup", default="Pyrus_betulifolia")
    ap.add_argument("--pfam", default="Pfam-A.hmm")
    ap.add_argument("--download", action="store_true")
    ap.add_argument("--cpu", type=int, default=8)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--pop", nargs="*", default=[], help="LABEL=DIR (01_dfe_sfs.py sfs output)")
    ap.add_argument("--single-copy", action="store_true", help="only class genes single-copy in their orthogroup")
    ap.add_argument("--orthogroups", default="category/Orthogroups.tsv")
    ap.add_argument("--min-genes", type=int, default=20)
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--tag", default="")
    ap.add_argument("--out", default="defence")
    a = ap.parse_args()
    {"hmm": cmd_hmm, "test": cmd_test}[a.step](a)


if __name__ == "__main__":
    main()
