#!/bin/bash
# roh.sh - runs of homozygosity (FROH) of the main genomes and of every tree of the population
# samples, from heterozygosity at all callable sites in 100-kb windows.
#
# Used for: runs of homozygosity (Supplementary Tables: landscapes, population genetics).
#
# Why not bcftools roh: it uses only sites with an ALT allele and ignores invariant sites. For a sample that is the
# reference individual (hom-ALT/het ~ 0) the only markers are heterozygous sites, so its HMM has no homozygous
# evidence. Window heterozygosity uses the invariant sites directly and treats every sample the same way.
#
# Method: all-sites VCF of each sample (bcftools call -c, repeats removed; <dir>/<id>_<run>.vcf.gz from
# swarmgenomics_sample.bash), target chromosomes, SNPs + invariant sites, no indels, INFO/DP in [max(5, mean/3), 2*mean] (mean on the
# longest chromosome); heterozygosity in WIN-bp windows (default 100 kb) with >= MINCALL callable sites; runs =
# consecutive windows with het < CUT per callable site (or <= 1 het); FROH = runs >= 1 Mb (and >= 500 kb) / kept.
#
# Usage (from the working directory), one argument per sample folder (globs fine):
#   nohup bash scripts/04_hybrids/roh.sh Malus_* popval_*/swarm/* > roh.log 2>&1 &
#   JOBS=6 CUTS="0.0002 0.0001" FORCE=1 bash ...;  SUMMARY_ONLY=1 bash ... (recompute runs from window files)
#   TARGET_FROM=Malus_ioensis/target_len.lst   chromosome list if a folder has none (swarmgenomics_sample.bash copies it there)
# Output roh/<group>__<id>/<id>.win100k.tsv.gz and roh/froh_windows_summary.tsv:
#   group (main, or the population folder, e.g. popval_domestica), sample, mean_dp, het_all_sites, windows_kept, per cut:
#   n_runs_ge_1Mb, FROH_ge_500kb, FROH_ge_1Mb, longest_Mb.
# For the population samples, report only the trees in each population estimate (03_population_pinpis.py role = pool).
set -euo pipefail

BASE=${BASE:-$(pwd)}
JOBS=${JOBS:-4}
FORCE=${FORCE:-0}
WIN=${WIN:-100000}
MINCALL=${MINCALL:-20000}
CUTS=${CUTS:-"0.0002 0.0001"}
SUMMARY_ONLY=${SUMMARY_ONLY:-0}
TARGET_FROM=${TARGET_FROM:-}
BCFTOOLS=${BCFTOOLS:-$(command -v bcftools || true)}
OUT="${OUT:-$BASE/roh}"
export BASE FORCE WIN MINCALL CUTS SUMMARY_ONLY BCFTOOLS TARGET_FROM OUT
[[ -n "$BCFTOOLS" && -x "$BCFTOOLS" ]] || { echo "ERROR: bcftools not found (set BCFTOOLS=)"; exit 1; }
(( $# > 0 )) || { echo "usage: $0 <tree folder> [<tree folder> ...]"; exit 1; }

runs_summary() {
    zcat "$1" | awk -v W="$WIN" -v M="$MINCALL" -v CUT="$2" '
        function close_run() { if (run > 0) { if (run >= 1e6) {n1++; s1 += run} if (run >= 5e5) s5 += run;
                                               if (run > mx) mx = run } run = 0 }
        $3 < M { next }
        { kept += W
          if ($1 != chr) { close_run(); chr = $1 }
          if ($4 < CUT * $3 || $4 <= 1) run += W; else close_run() }
        END { close_run(); printf "%d\t%.4f\t%.4f\t%.2f", n1, kept ? s5 / kept : 0, kept ? s1 / kept : 0, mx / 1e6 }'
}
export -f runs_summary

run_one() {
    local sd; sd=$(cd "$1" && pwd)
    local id; id=$(basename "$sd")
    local grp=main                                                   # species folder Malus_x/ -> main
    [[ $(basename "$(dirname "$sd")") == swarm ]] && grp=$(basename "$(dirname "$(dirname "$sd")")")   # popval_x/swarm/<id> -> popval_x
    local od="$OUT/${grp}__${id}"
    mkdir -p "$od"
    exec > >(tee -a "$od/$id.roh.log") 2>&1
    echo "== $grp $id $(date '+%F %T')"
    local wf="$od/$id.win$((WIN / 1000))k.tsv.gz" mean="NA"
    if [[ $SUMMARY_ONLY != 1 && ( ! -s "$wf" || $FORCE == 1 ) ]]; then
        local vcf
        vcf=$(ls "$sd"/"${id}"_*.vcf.gz 2>/dev/null | grep -v -e het_only -e concat -e filtered | head -1 || true)
        [[ -n "$vcf" ]] || { echo "SKIP $id: no all-sites VCF in $sd"; return 0; }
        [[ -f "$vcf.tbi" || -f "$vcf.csi" ]] || tabix -p vcf "$vcf"
        local tl="$sd/target_len.lst"
        [[ -s "$tl" ]] || tl="$TARGET_FROM"
        [[ -n "$tl" && -s "$tl" ]] || { echo "SKIP $id: no target_len.lst (set TARGET_FROM=)"; return 0; }
        local regions longest lo hi
        regions=$(cut -f1 "$tl" | awk '{print $1}' | tr -d '\r' | paste -sd,)
        longest=$("$BCFTOOLS" index -s "$vcf" | grep -Fwf <(cut -f1 "$tl" | awk '{print $1}' | tr -d '\r') | sort -k2,2nr | head -1 | cut -f1)
        mean=$("$BCFTOOLS" query -r "$longest" -f '%INFO/DP\n' "$vcf" |
               awk '$1 != "." {s += $1; n++} END {if (n) printf "%.0f", s / n; else print 0}')
        (( mean > 0 )) || { echo "SKIP $id: mean DP 0"; return 0; }
        lo=$(( mean / 3 )); (( lo < 5 )) && lo=5
        hi=$(( mean * 2 ))
        echo "mean DP $mean -> callable sites with DP $lo-$hi, ${WIN}-bp windows"
        echo "$mean" > "$od/mean_dp.txt"
        "$BCFTOOLS" view -r "$regions" -V indels -i "INFO/DP>=$lo && INFO/DP<=$hi" -Ou "$vcf" |
            "$BCFTOOLS" query -f '%CHROM\t%POS[\t%GT]\n' |
            awk -v W="$WIN" -v OFS="\t" '
                { w = int(($2 - 1) / W) * W
                  if ($1 != c || w != s) { if (c != "") print c, s, n, h; c = $1; s = w; n = 0; h = 0 }
                  if ($3 == "./." || $3 == ".") next
                  n++
                  split($3, g, /[\/|]/); if (g[1] != g[2]) h++ }
                END { if (c != "") print c, s, n, h }' | gzip > "$wf.tmp"
        mv "$wf.tmp" "$wf"
    fi
    [[ -s "$wf" ]] || { echo "SKIP $id: no window file"; return 0; }
    [[ -s "$od/mean_dp.txt" ]] && mean=$(cat "$od/mean_dp.txt")
    local het kept line
    read -r het kept < <(zcat "$wf" | awk -v M="$MINCALL" '$3 >= M {n += $3; h += $4; k++} END {printf "%.6f %d\n", n ? h / n : 0, k}')
    line="$grp\t$id\t$mean\t$het\t$kept"
    for cut in $CUTS; do line="$line\t$(runs_summary "$wf" "$cut")"; done
    echo -e "summary: $line"
    local sf="$OUT/froh_windows_summary.tsv"
    (
        flock 9
        if [[ ! -s "$sf" ]] || ! head -1 "$sf" | grep -q "cut${CUTS// /_}"; then
            hdr="group\tsample\tmean_dp\thet_all_sites\twindows_kept"
            for cut in $CUTS; do hdr="$hdr\tn_runs_ge_1Mb_cut$cut\tFROH_ge_500kb_cut$cut\tFROH_ge_1Mb_cut$cut\tlongest_Mb_cut$cut"; done
            echo -e "$hdr\t#cut${CUTS// /_}" > "$sf"
        fi
        grep -v -P "^$grp\t$id\t" "$sf" > "$sf.tmp" || true
        echo -e "$line" >> "$sf.tmp"
        mv "$sf.tmp" "$sf"
    ) 9> "$OUT/.lock"
    echo "== done $id $(date '+%F %T')"
}
export -f run_one

mkdir -p "$OUT"
dirs=()
for d in "$@"; do [[ -d "$d" ]] && dirs+=("$d"); done
echo "${#dirs[@]} tree folders, $JOBS in parallel, window $WIN, cuts $CUTS"
printf "%s\n" "${dirs[@]}" | xargs -P "$JOBS" -I{} bash -c 'run_one "$@" || echo "FAILED {}"' _ {}
echo "-> $OUT/froh_windows_summary.tsv"
