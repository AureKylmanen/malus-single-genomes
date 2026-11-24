#!/usr/bin/env python3
"""
03_branch_dnds_simulation.py - calibration of 02_branch_dnds.py: can the pipeline produce a lower
core-internal than outside-internal dN/dS when there is NO difference?

Used for: Bias correction of branch dN/dS by simulation.

Simulates codon alignments with PAML evolver on the REAL tree with the REAL branch lengths (codeml
`concat one` model from 02_branch_dnds.py), real kappa and real F3x4 codon frequencies, and realistic gene-to-gene
heterogeneity: each simulated gene copies (omega, overall rate, length) from a randomly drawn real
gene (per-gene free-ratio results of 02_branch_dnds.py). Under the null (default) omega is the same on every branch
of a gene. Then the full 27 pipeline runs on the simulated genes (run -> concat -> summarize ->
heterogeneity) and the result is compared with the observed one.

What it answers
  - bias: does the short-branch core (core internal ~0.005-0.01 vs outside internal ~0.02 per codon)
    by itself shift the ratio? Expected under the null: core internal / outside internal ~ 1.
  - CI calibration: does the gene-bootstrap 95% CI cover 1?
  - concat LRT calibration under gene heterogeneity (expected p > 0.05 mostly, one dataset only).
  - per-gene sign count under the null (the 27 heterogeneity step reports it; compare).
--core-mult 0.95 instead simulates a 5% lower omega on core branches (power for the observed size);
this needs an evolver compiled with -DCodonNSbranches (--evolver-branches; see below).

Run from the working directory after 02_branch_dnds.py run + concat (uses branchdnds/genes/, branchdnds/concat/one/mlc,
possel/aln/, tree/concat.treefile). BACKGROUND by default (log <out>/logs/).
  python3 scripts/06_branch_dnds/03_branch_dnds_simulation.py --codeml codeml \\
          --evolver evolver
  # ~600 genes: about 2.5-3 h on 24 workers (+ concat); --no-concat to skip the LRT part
  # power run (optional):
  #   git clone --depth 1 https://github.com/abacus-gene/paml.git paml_src
  #   cd paml_src/src && gcc -O3 -DCodonNSbranches -o evolverNSbranches evolver.c tools.c -lm
  #   ... --core-mult 0.95 --evolver-branches paml_src/src/evolverNSbranches --out branchdnds_sim_power

Output (<out>/, default branchdnds_simnull/): possel/aln/SIM*.fna, sim_genes.tsv (parameters per
simulated gene), branchdnds/ (full 02_branch_dnds.py output on the simulated data), null_vs_observed.txt
"""
import argparse
import glob
import importlib.util
import os
import random
import re
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))


def load_27():
    p = os.path.join(HERE, "02_branch_dnds.py")
    if not os.path.exists(p):
        sys.exit(f"needs 02_branch_dnds.py next to this script ({p})")
    spec = importlib.util.spec_from_file_location("bd27", p)
    m = importlib.util.module_from_spec(spec)
    sys.argv, argv = [p], sys.argv
    spec.loader.exec_module(m)
    sys.argv = argv
    return m, p


M27, P27 = load_27()


# ------------------------------------------------------------------ real parameters
def mlc_tree_kappa(mlc):
    txt = open(mlc).read()
    part = txt.split("tree length =", 1)
    if len(part) < 2:
        sys.exit(f"no 'tree length =' in {mlc}")
    tree = next((l.strip() for l in part[1].splitlines() if l.strip().startswith("(") and ":" in l
                 and re.search(r"[A-Za-z]", l)), None)
    m = re.search(r"kappa \(ts/tv\) =\s*([\d.]+)", txt)
    if not tree or not m:
        sys.exit(f"could not parse tree / kappa from {mlc}")
    return tree, float(m.group(1))


def f3x4(alns):
    """Codon frequencies (64, stops 0) from nucleotide frequencies at the 3 codon positions."""
    cnt = [{b: 0 for b in "TCAG"} for _ in range(3)]
    for a in alns:
        for s in M27.read_fasta(a).values():
            for i in range(0, len(s) - 2, 3):
                c = s[i:i + 3]
                if all(x in "TCAG" for x in c):
                    for k in range(3):
                        cnt[k][c[k]] += 1
    fr = [{b: v / sum(c.values()) for b, v in c.items()} for c in cnt]
    B = "TCAG"
    stops = {"TAA", "TAG", "TGA"}
    f = [0.0 if a + b + c in stops else fr[0][a] * fr[1][b] * fr[2][c] for a in B for b in B for c in B]
    t = sum(f)
    return [x / t for x in f]


def real_genes(base, outdir):
    """(og, omega, total length per codon, codons) of the real genes from 02_branch_dnds.py run."""
    out = []
    for f in sorted(glob.glob(os.path.join(base, outdir, "genes", "*.tsv"))):
        nd = sd = 0.0
        N = S = None
        nb = 0
        with open(f) as fh:
            next(fh)
            for line in fh:
                c = line.rstrip("\n").split("\t")
                N, S = float(c[2]), float(c[3])
                nd += float(c[6])
                sd += float(c[7])
                nb += 1
        if not nb or sd <= 0 or nd <= 0:
            continue
        codons = (N + S) / 3
        w = (nd / N) / (sd / S)
        out.append((os.path.basename(f)[:-4], w, (nd + sd) / codons, int(round(codons))))
    if not out:
        sys.exit(f"no per-gene results in {base}/{outdir}/genes (run 02_branch_dnds.py first)")
    return out


# ------------------------------------------------------------------ tree string for evolver
def evolver_tree(tree_str, scale, omega_of=None):
    """Newick with branch lengths x scale; omega_of(tips) -> omega label (branch model) or None (M0)."""
    from io import StringIO
    from Bio import Phylo
    t = Phylo.read(StringIO(tree_str), "newick")

    def w(cl):
        tips = [x.name for x in cl.get_terminals()]
        name = cl.name if cl.is_terminal() else "(" + ",".join(w(k) for k in cl.clades) + ")"
        s = f"{name} :{(cl.branch_length or 0) * scale:.6f}"
        if omega_of is not None:
            s += f" #{omega_of(tips):.5f}"
        return s
    return "(" + ",".join(w(k) for k in t.root.clades) + ");"


def parse_mc(path):
    seqs, started = {}, False
    for line in open(path):
        if re.match(r"\s*\d+\s+\d+\s*$", line):
            if started:
                break
            started = True
            continue
        p = line.split()
        if started and len(p) >= 2:
            seqs[p[0]] = seqs.get(p[0], "") + "".join(p[1:])
    return seqs


def simulate(args, real_base):
    tree_str, kappa = mlc_tree_kappa(os.path.join(real_base, args.real_out, "concat", "one", "mlc"))
    alns = sorted(glob.glob(os.path.join(real_base, args.alndir, "*.fna")))
    taxa = sorted(M27.read_fasta(alns[0]))
    freqs = f3x4(alns)
    from io import StringIO
    from Bio import Phylo
    T_total = Phylo.read(StringIO(tree_str), "newick").total_branch_length()
    genes = real_genes(real_base, args.real_out)
    core_set = {t for t in taxa if M27.is_core(t)}
    mult_cls = set(args.mult_classes.split(","))
    print(f"  real tree length {T_total:.4f} per codon, kappa {kappa:.3f}, {len(genes)} real genes to draw from;"
          f" scenario: {'NULL (same omega on all branches)' if args.core_mult == 1 else f'core omega x {args.core_mult} on {sorted(mult_cls)}'}",
          flush=True)
    evo = args.evolver_branches if args.core_mult != 1 else args.evolver
    if not evo or not (shutil.which(evo) or os.path.exists(evo)):
        sys.exit(f"evolver not found: {evo}" + (" (--core-mult needs --evolver-branches, see header)" if args.core_mult != 1 else ""))
    adir = os.path.join(args.sim, "possel", "aln")
    os.makedirs(adir, exist_ok=True)
    os.makedirs(os.path.join(args.sim, "tree"), exist_ok=True)
    shutil.copy(os.path.join(real_base, args.species_tree), os.path.join(args.sim, "tree", "concat.treefile"))
    rng = random.Random(args.seed)
    tmp = os.path.join(args.sim, "tmp_evolver")
    os.makedirs(tmp, exist_ok=True)
    freq_txt = "\n".join(" ".join(f"{x:.8f}" for x in freqs[i:i + 4]) for i in range(0, 64, 4))
    with open(os.path.join(args.sim, "sim_genes.tsv"), "w") as fh:
        fh.write("sim_gene\tdrawn_from\tomega\tscale\tcodons\n")
        for i in range(args.genes):
            og = f"SIM{i + 1:05d}"
            if os.path.exists(os.path.join(adir, og + ".fna")):
                continue
            src, w, L, cod = genes[rng.randrange(len(genes))]
            w = min(max(w, 0.01), 3.0)
            scale = L / T_total
            cod = min(max(cod, 100), 3000)
            if args.core_mult == 1:
                tre = evolver_tree(tree_str, scale)
                body = f"{tre}\n{w:.5f}\n{kappa:.5f}\n{freq_txt}\n"
            else:
                tre = evolver_tree(tree_str, scale,
                                   lambda tips: w * (args.core_mult if M27.classify(tips, core_set) in mult_cls else 1))
                body = f"{tre}\n{kappa:.5f}\n{freq_txt}\n"
            seed = 2 * (args.seed * 100003 + i) + 1
            with open(os.path.join(tmp, "MCcodon.dat"), "w") as ctl:
                ctl.write(f"0\n{seed}\n{len(taxa)} {cod} 1\n-1\n{body}")
            for f in ("mc.txt",):
                if os.path.exists(os.path.join(tmp, f)):
                    os.remove(os.path.join(tmp, f))
            r = subprocess.run([evo, "6", "MCcodon.dat"], cwd=tmp, capture_output=True, text=True, input="\n")
            mc = os.path.join(tmp, "mc.txt")
            if not os.path.exists(mc):
                sys.exit(f"evolver failed for {og}: {(r.stdout + r.stderr)[-400:]}")
            seqs = parse_mc(mc)
            if set(seqs) != set(taxa):
                sys.exit(f"evolver output taxa mismatch for {og}: {sorted(seqs)[:3]} ...")
            with open(os.path.join(adir, og + ".fna"), "w") as fa:
                for t in taxa:
                    fa.write(f">{t}\n{seqs[t]}\n")
            fh.write(f"{og}\t{src}\t{w:.5f}\t{scale:.4f}\t{cod}\n")
            if (i + 1) % 100 == 0:
                print(f"    simulated {i + 1}/{args.genes}", flush=True)
    shutil.rmtree(tmp, ignore_errors=True)
    print(f"  {args.genes} simulated alignments in {adir}", flush=True)


# ------------------------------------------------------------------ pipeline + comparison
def run27(args, step, extra=()):
    cmd = [sys.executable, "-u", P27, step, "--fg", "--base", args.sim, "--codeml", args.codeml,
           "--threads", str(args.threads), "--boot", str(args.boot), "--seed", str(args.seed)] + list(extra)
    print(f"  27 {step} on simulated data ...", flush=True)
    r = subprocess.run(cmd)
    if r.returncode != 0:
        sys.exit(f"27 {step} failed on the simulated data")


def read_ratios(path):
    out = {}
    if os.path.exists(path):
        with open(path) as fh:
            next(fh)
            for line in fh:
                c = line.rstrip("\n").split("\t")
                if c[0] == "all genes":
                    out[c[1]] = (float(c[5]), float(c[6]), float(c[7]))
    return out


def compare(args, real_base):
    obs = read_ratios(os.path.join(real_base, args.real_out, "classes_pooled.tsv"))
    sim = read_ratios(os.path.join(args.sim, "branchdnds", "classes_pooled.tsv"))
    truth = "1 (null)" if args.core_mult == 1 else f"{args.core_mult} on {args.mult_classes}"
    lines = [f"scenario: true core/outside omega ratio = {truth}; {args.genes} simulated genes",
             f"{'quantity':42s} {'simulated':>26s} {'observed':>26s}"]
    for k in sim:
        s = sim[k]
        o = obs.get(k)
        lines.append(f"{k:42s} {s[0]:.3f} [{s[1]:.3f}, {s[2]:.3f}]   " +
                     (f"{o[0]:.3f} [{o[1]:.3f}, {o[2]:.3f}]" if o else "-"))
    key = "ratio core_internal / outside_internal"
    if key in sim and args.core_mult == 1:
        s = sim[key]
        lines.append("")
        lines.append(f"null bias of the main ratio: {s[0] - 1:+.3f}; 95% CI {'covers' if s[1] <= 1 <= s[2] else 'does NOT cover'} 1")
        if key in obs:
            lines.append(f"observed {obs[key][0]:.3f} vs null {s[0]:.3f}: observed below the null CI: {obs[key][0] < s[1]}")
    lrt = os.path.join(args.sim, "branchdnds", "concat_lrt.tsv")
    if os.path.exists(lrt):
        lines.append("")
        lines.append("concat LRTs on simulated data:")
        after = False
        for line in open(lrt):
            if line.startswith("H1"):
                after = True
                continue
            if after and line.strip():
                c = line.rstrip("\n").split("\t")
                lines.append(f"  {c[0]} vs {c[1]}: 2dlnL {c[2]}, p {c[4]}  ({c[5]})")
    het = os.path.join(args.sim, "branchdnds", "heterogeneity.txt")
    if os.path.exists(het):
        d = [l.strip() for l in open(het) if l.strip().startswith("per-gene direction")]
        if d:
            lines.append("")
            lines.append("simulated " + d[0])
    # heterogeneity table side by side: the drop-by-influence rows and the sign test only mean
    # something relative to what they give when the true ratio is 1
    def het_rows(path):
        out = {}
        if os.path.exists(path):
            for line in open(path):
                c = line.rstrip("\n").split("\t")
                if len(c) == 6 and c[0] != "group" and not line.startswith("#"):
                    key = (c[0], re.sub(r"\s*\(.*?\)$", "", c[1]) if c[0].startswith("bin") else c[1])
                    out[key] = (c[2], float(c[3]), float(c[4]), float(c[5]))
        return out
    hs = het_rows(os.path.join(args.sim, "branchdnds", "heterogeneity.tsv"))
    ho = het_rows(os.path.join(real_base, args.real_out, "heterogeneity.tsv"))
    if hs:
        lines.append("")
        lines.append("heterogeneity, core internal / outside internal (simulated vs observed):")
        for k, s in hs.items():
            o = ho.get(k)
            lines.append(f"  {k[0] + ': ' + k[1]:52s} sim {s[1]:.3f} [{s[2]:.3f}, {s[3]:.3f}]" +
                         (f"   obs {o[1]:.3f} [{o[2]:.3f}, {o[3]:.3f}]" if o else ""))
    out = os.path.join(args.sim, "null_vs_observed.txt")
    with open(out, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join("  " + l for l in lines))
    print(f"  -> {out}")


def main_run(args):
    real_base = args.base
    if not shutil.which(args.codeml) and not os.path.exists(args.codeml):
        sys.exit(f"codeml not found: {args.codeml}")
    t0 = time.time()
    simulate(args, real_base)
    run27(args, "run")                      # also writes summarize output
    if not args.no_concat:
        run27(args, "concat")
    run27(args, "summarize")
    run27(args, "heterogeneity")
    compare(args, real_base)
    print(f"  total {(time.time() - t0) / 3600:.1f} h")


# ------------------------------------------------------------------ background
def go_background(args):
    logdir = os.path.join(args.sim, "logs")
    os.makedirs(logdir, exist_ok=True)
    log = os.path.join(logdir, f"nullsim_{time.strftime('%Y%m%d_%H%M%S')}.log")
    for old in glob.glob(os.path.join(logdir, "nullsim.*")):
        if old.endswith((".running", ".done", ".failed")):
            os.remove(old)
    cmd = [sys.executable, "-u", os.path.abspath(__file__)] + sys.argv[1:] + ["--fg", "--log", log]
    with open(log, "w") as fh:
        p = subprocess.Popen(cmd, stdout=fh, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                             start_new_session=True, cwd=os.getcwd())
    print(f"null simulation running in the background (PID {p.pid}); safe to log out. Rerun the same command "
          f"to resume (finished simulated genes and codeml results are kept).\n  follow:  tail -f {log}\n"
          f"  status:  ls {logdir}/nullsim.*   (.running -> .done or .failed)\n  stop:    kill -- -{p.pid}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--base", default=".", help="real project dir (the working directory)")
    ap.add_argument("--real-out", default="branchdnds", help="02_branch_dnds.py output dir of the real run")
    ap.add_argument("--alndir", default="possel/aln")
    ap.add_argument("--species-tree", default="tree/concat.treefile")
    ap.add_argument("--out", default="branchdnds_simnull", help="simulation dir (inside --base)")
    ap.add_argument("--genes", type=int, default=600)
    ap.add_argument("--core-mult", type=float, default=1.0, help="omega multiplier on core branches (1 = null)")
    ap.add_argument("--mult-classes", default="core_stem,core_int,core_term")
    ap.add_argument("--evolver", default=shutil.which("evolver") or "evolver")
    ap.add_argument("--evolver-branches", help="evolver compiled with -DCodonNSbranches (for --core-mult)")
    ap.add_argument("--codeml", default=shutil.which("codeml") or "codeml")
    ap.add_argument("--threads", type=int, default=max(1, min(24, (os.cpu_count() or 4) - 3)))
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--no-concat", action="store_true")
    ap.add_argument("--fg", action="store_true")
    ap.add_argument("--log", help=argparse.SUPPRESS)
    args = ap.parse_args()
    args.base = os.path.abspath(args.base)
    args.sim = os.path.join(args.base, args.out)
    os.makedirs(args.sim, exist_ok=True)
    if not args.fg:
        return go_background(args)
    if not args.log:
        return main_run(args)
    stem = os.path.join(os.path.dirname(args.log), "nullsim")
    open(stem + ".running", "w").write(f"{os.getpid()}\t{args.log}\n")
    print(f"[{time.strftime('%F %T')}] start: {' '.join(sys.argv)}", flush=True)
    ok = False
    try:
        main_run(args)
        ok = True
    finally:
        os.remove(stem + ".running")
        open(stem + (".done" if ok else ".failed"), "w").write(f"{time.strftime('%F %T')}\t{args.log}\n")
        print(f"[{time.strftime('%F %T')}] {'DONE' if ok else 'FAILED'}", flush=True)


if __name__ == "__main__":
    main()
