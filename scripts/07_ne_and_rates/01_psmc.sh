#!/bin/bash
# 01_psmc.sh - PSMC per species from the existing all-sites VCF (no re-mapping, no re-calling).
#
# Used for: PSMC runs behind long-term theta (02_psmc_theta.py; Supplementary Table: required Ne).
#
# Why not the SwarmGenomics diploid.fq.gz step (bcftools consensus | seqtk seq -F 'I'):
#   - bcftools consensus without -I writes ONE allele at het sites -> no IUPAC het codes ->
#     fq2psmcfa sees (almost) no heterozygous sites;
#   - seqtk -F 'I' gives every base Q40 -> nothing is masked: repeats, filtered and uncalled
#     positions all count as confident homozygous sequence -> heterozygosity / Ne biased down.
# Standard PSMC input instead (lh3/psmc README): bcftools call -c output | vcfutils.pl vcf2fq.
#   vcf2fq writes IUPAC codes at hets, lowercase (masked) bases outside -d..-D depth or near
#   indels, and 'n' for positions absent from the VCF (here: the repeat-masked sites, which
#   preprocessing removed with bedtools subtract).
#
# vcfutils.pl bug (found on M. ioensis): if the last record(s) of a chromosome are indels beyond
#   the last written base, the indel-masking substr starts past the end of the sequence and Perl
#   dies ("substr outside of string", exit 255) -> empty fastq. Use a patched copy with
#   'next if ($beg >= length($$seq));' before the substr at line ~557 (vcfutils_fixed.pl).
#   The guard only skips masking windows that lie entirely outside the sequence.
#
# Per species (Run from the working directory):
#   all-sites VCF   <sp>/<sp>_<run>.vcf.gz (bcftools call -c, all sites; same file 07 uses)
#   chromosomes     <sp>/target_len.lst only (no scaffolds, no organelles)
#   depth limits    -d max(5, mean/3)  -D 2*mean ; mean INFO/DP from the longest chromosome (as 01_het_only_vcf.sh)
#   psmc            -N25 -t15 -r5 -p "4+25*2+4+6" (lh3 defaults)
# Outputs psmc/<sp>/: <sp>.diploid.fq.gz, <sp>.psmcfa, <sp>.psmc, [<sp>.boot.psmc]
#         psmc/psmc_qc.tsv: species, mean_dp, d, D, bins_called, bins_het, het_per_kb_called
#
# Usage:
#   bash 01_psmc.sh                          # all include = yes species in species_table.tsv
#   bash 01_psmc.sh Malus_domestica ...      # listed species
#   JOBS=4 BOOT=50 bash 01_psmc.sh           # parallel species; 50 bootstrap replicates
#   FORCE=1 ...                              # redo existing outputs
# Tools: PSMC_DIR (default /path/to/psmc), else PATH; override singly with
#        PSMC, FQ2PSMCFA, SPLITFA, VCFUTILS (patched vcfutils.pl preferred), BCFTOOLS
set -euo pipefail

BASE=${BASE:-$(pwd)}
JOBS=${JOBS:-4}
BOOT=${BOOT:-0}
FORCE=${FORCE:-0}
PSMC_PAT=${PSMC_PAT:-"4+25*2+4+6"}
PSMC_N=${PSMC_N:-25}
PSMC_T=${PSMC_T:-15}
PSMC_R=${PSMC_R:-5}
PSMC_DIR=${PSMC_DIR:-/path/to/psmc}   # lh3/psmc checkout: psmc, utils/fq2psmcfa, utils/splitfa
SOFT=${SOFT:-/path/to/software}
PSMC=${PSMC:-$( [[ -x $PSMC_DIR/psmc ]] && echo "$PSMC_DIR/psmc" || command -v psmc || true)}
FQ2PSMCFA=${FQ2PSMCFA:-$( [[ -x $PSMC_DIR/utils/fq2psmcfa ]] && echo "$PSMC_DIR/utils/fq2psmcfa" || command -v fq2psmcfa || true)}
SPLITFA=${SPLITFA:-$( [[ -x $PSMC_DIR/utils/splitfa ]] && echo "$PSMC_DIR/utils/splitfa" || command -v splitfa || true)}
if [[ -z ${VCFUTILS:-} ]]; then
    for c in "$SOFT/vcfutils_fixed.pl" "$SOFT/vcfutils.pl" "$(command -v vcfutils.pl || true)"; do
        [[ -n $c && -f $c ]] && { VCFUTILS=$c; break; }
    done
fi
VCFUTILS=${VCFUTILS:-}
BCFTOOLS=${BCFTOOLS:-$(command -v bcftools || true)}
export BASE BOOT FORCE PSMC_PAT PSMC_N PSMC_T PSMC_R PSMC FQ2PSMCFA SPLITFA VCFUTILS BCFTOOLS

for t in PSMC FQ2PSMCFA BCFTOOLS; do
    [[ -n "${!t}" && -x "${!t}" ]] || { echo "ERROR: $t not found (set $t=/path/to/...)"; exit 1; }
done
[[ -n "$VCFUTILS" && -f "$VCFUTILS" ]] || { echo "ERROR: VCFUTILS not found (set VCFUTILS=/path/to/vcfutils.pl)"; exit 1; }
grep -q 'next if (\$beg >= length(\$\$seq))' "$VCFUTILS" ||
    echo "WARNING: $VCFUTILS lacks the end-of-chromosome indel guard; vcf2fq may die (see header)"
if (( BOOT > 0 )); then
    [[ -n "$SPLITFA" && -x "$SPLITFA" ]] || { echo "ERROR: SPLITFA not found (needed for BOOT)"; exit 1; }
fi
echo "vcfutils: $VCFUTILS"

run_one() {
    local sp=$1
    local sd="$BASE/$sp" od="$BASE/psmc/$sp"
    mkdir -p "$od"
    local log="$od/$sp.psmc.log"
    exec > >(tee -a "$log") 2>&1
    echo "== $sp $(date '+%F %T')"

    # all-sites VCF: <sp>_<run>.vcf.gz directly in the species folder (not het_only / concat)
    local vcf
    vcf=$(ls "$sd"/"${sp}"_*.vcf.gz 2>/dev/null | grep -v -e het_only -e concat | head -1 || true)
    [[ -n "$vcf" ]] || { echo "SKIP $sp: no all-sites VCF $sd/${sp}_<run>.vcf.gz"; return 0; }
    [[ -f "$vcf.tbi" || -f "$vcf.csi" ]] || { echo "indexing $vcf"; tabix -p vcf "$vcf"; }
    [[ -s "$sd/target_len.lst" ]] || { echo "SKIP $sp: no target_len.lst"; return 0; }
    local regions
    regions=$(cut -f1 "$sd/target_len.lst" | tr -d '\r' | paste -sd,)

    local fq="$od/$sp.diploid.fq.gz" fa="$od/$sp.psmcfa" ps="$od/$sp.psmc"

    # mean depth on the longest target chromosome (same rule as 01_het_only_vcf.sh)
    local longest mean d D
    longest=$("$BCFTOOLS" index -s "$vcf" | grep -Fwf <(cut -f1 "$sd/target_len.lst" | tr -d '\r') | sort -k2,2nr | head -1 | cut -f1)
    mean=$("$BCFTOOLS" query -r "$longest" -f '%INFO/DP\n' "$vcf" |
           awk '$1 != "." {s += $1; n++} END {if (n) printf "%.0f", s / n; else print 0}')
    (( mean > 0 )) || { echo "SKIP $sp: mean DP 0"; return 0; }
    d=$(( mean / 3 )); (( d < 5 )) && d=5
    D=$(( mean * 2 ))
    (( mean < 18 )) && echo "WARNING $sp: mean DP $mean < 18 - PSMC underestimates heterozygosity at low depth"
    echo "mean DP $mean on $longest -> vcf2fq -d $d -D $D"

    # vcf2fq uppercases (= keeps) a base only if INFO has MQ=<int> >= 10. Recent bcftools mpileup
    # does not always write INFO/MQ -> every base would be masked. If absent, add MQ=60 (i.e. no
    # mapping-quality filter beyond what mpileup applied) and say so.
    local nmq addmq=cat
    nmq=$("$BCFTOOLS" view -H -r "$longest" "$vcf" 2>/dev/null | head -5000 | grep -c -P '[\t;]MQ=\d' || true)
    if (( nmq == 0 )); then
        echo "NOTE $sp: no INFO/MQ in VCF -> adding MQ=60 (vcf2fq mapping-quality filter not applied)"
        addmq='awk -v OFS="\t" "/^#/ {print; next} {\$8 = \$8 \";MQ=60\"; print}"'
    fi
    if [[ ! -s "$fq" || $FORCE == 1 ]]; then
        set +e
        "$BCFTOOLS" view -r "$regions" "$vcf" | eval "$addmq" |
            perl "$VCFUTILS" vcf2fq -d "$d" -D "$D" | gzip > "$fq.tmp"
        local st=("${PIPESTATUS[@]}")
        set -e
        if [[ "${st[*]}" != "0 0 0 0" ]]; then
            echo "ERROR $sp: vcf2fq pipeline exit codes ${st[*]} (bcftools awk/cat perl gzip)"
            rm -f "$fq.tmp"; return 1
        fi
        if [[ -z $(zcat "$fq.tmp" | head -c1) ]]; then
            echo "ERROR $sp: vcf2fq produced an empty fastq"; rm -f "$fq.tmp"; return 1
        fi
        mv "$fq.tmp" "$fq"
    fi
    if [[ ! -s "$fa" || $FORCE == 1 ]]; then
        "$FQ2PSMCFA" -q20 "$fq" > "$fa"
    fi

    # QC: psmcfa = 100-bp bins, T = called homozygous, K = >=1 het, N = too little data
    local qc
    qc=$(awk '!/^>/ {n += gsub(/T/, "T"); k += gsub(/K/, "K")}
              END {printf "%d\t%d\t%.3f", n + k, k, (n + k) ? 10 * k / (n + k) : 0}' "$fa")
    echo "bins called / het / het-bins per kb: $qc"
    if [[ ${qc%%$'\t'*} == 0 ]]; then
        echo "ERROR $sp: no called bins in $fa - not running psmc"; return 1
    fi

    if [[ ! -s "$ps" || $FORCE == 1 ]]; then
        "$PSMC" -N"$PSMC_N" -t"$PSMC_T" -r"$PSMC_R" -p "$PSMC_PAT" -o "$ps" "$fa"
    fi

    if (( BOOT > 0 )) && [[ ! -s "$od/$sp.boot.psmc" || $FORCE == 1 ]]; then
        "$SPLITFA" "$fa" > "$od/$sp.split.psmcfa"
        for i in $(seq 1 "$BOOT"); do
            "$PSMC" -N"$PSMC_N" -t"$PSMC_T" -r"$PSMC_R" -b -p "$PSMC_PAT" \
                -o "$od/boot_$i.psmc" "$od/$sp.split.psmcfa"
        done
        cat "$od"/boot_*.psmc > "$od/$sp.boot.psmc" && rm -f "$od"/boot_*.psmc "$od/$sp.split.psmcfa"
    fi

    # one summary row per species (replace, don't append)
    local qcf="$BASE/psmc/psmc_qc.tsv"
    (
        flock 9
        [[ -s "$qcf" ]] || printf "species\tmean_dp\td\tD\tbins_called\tbins_het\thet_bins_per_kb\n" > "$qcf"
        grep -v -P "^$sp\t" "$qcf" > "$qcf.tmp" || true
        printf "%s\t%s\t%s\t%s\t%s\n" "$sp" "$mean" "$d" "$D" "$qc" >> "$qcf.tmp"
        mv "$qcf.tmp" "$qcf"
    ) 9> "$BASE/psmc/.qc.lock"
    echo "== done $sp $(date '+%F %T')"
}
export -f run_one

mkdir -p "$BASE/psmc"
if (( $# > 0 )); then
    species=("$@")
else
    mapfile -t species < <(awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) h[$i] = i; next}
                                       tolower($h["include"]) == "yes" {print $h["species"]}' "$BASE/species_table.tsv")
fi
echo "${#species[@]} species, $JOBS in parallel, BOOT=$BOOT"
printf "%s\n" "${species[@]}" | xargs -P "$JOBS" -I{} bash -c 'run_one "$@" || echo "FAILED {}"' _ {}
echo "-> $BASE/psmc/psmc_qc.tsv"
