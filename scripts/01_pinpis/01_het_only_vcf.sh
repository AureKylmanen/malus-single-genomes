#!/bin/bash
# Script: 01_het_only_vcf.sh
#
# Used for: Methods: variant calling (depth filter 5 to 2x mean depth).
#
# Purpose: per species, build a clean single-sample VCF for pin/pis:
#          concat (not merge) the filtered per-chromosome VCFs, keep only
#          heterozygous SNPs, and drop excess-depth sites (collapsed paralogs / NUPTs).
# Output:  <species>/vcf/het_only.vcf.gz (+ .tbi), summary in het_only_summary.tsv
# Run from the working directory (or set BASE=<working directory>): bash scripts/01_pinpis/01_het_only_vcf.sh
#   FORCE=1 bash 07...            redo all species
#   ONLY="Malus_a Malus_b" bash 07...   redo only these
set -euo pipefail

BASE="${BASE:-$PWD}"
MIN_DP=5
MAXDP_FACTOR=2          # max depth = factor x mean depth on the longest chromosome
SUMMARY="${BASE}/het_only_summary.tsv"

# summary is appended to, so a rerun keeps rows of species already done
[ -s "$SUMMARY" ] || echo -e "species\tmean_dp\tmax_dp\tn_sites_concat\tn_het_kept" > "$SUMMARY"

for sp_dir in "$BASE"/Malus_*/ "$BASE"/Pyrus_*/; do
    sp=$(basename "$sp_dir")
    vcf_dir="${sp_dir}vcf"

    # ONLY="Malus_a Malus_b" -> redo just these species (implies FORCE for them)
    if [ -n "${ONLY:-}" ]; then
        case " $ONLY " in *" $sp "*) FORCE_SP=1 ;; *) continue ;; esac
    else
        FORCE_SP="${FORCE:-0}"
    fi

    # only the chromosomes listed in target_len.lst (vcf/ can also hold stale files for
    # unplaced scaffolds from older runs, e.g. JBAMJ*.1 in the polyploid folders)
    files=()
    missing=0
    if [ -s "${sp_dir}target_len.lst" ]; then
        while read -r chr; do
            [ -z "$chr" ] && continue
            f="$vcf_dir/${chr}_filtered.recode.vcf.gz"
            if [ -s "$f" ]; then files+=("$f"); else missing=$((missing + 1)); fi
        done < "${sp_dir}target_len.lst"
    fi
    if [ ${#files[@]} -eq 0 ]; then
        echo "SKIP $sp: no filtered VCFs for chromosomes in target_len.lst"
        continue
    fi
    if [ "$missing" -gt 0 ]; then
        echo "SKIP $sp: $missing chromosome(s) in target_len.lst have no filtered VCF (regenerate them from the all-sites VCF)"
        continue
    fi

    if [ -s "$vcf_dir/het_only.vcf.gz.tbi" ] && [ "$FORCE_SP" != 1 ]; then
        echo "DONE $sp (het_only.vcf.gz exists; FORCE=1 to redo)"
        continue
    fi

    echo "== $sp (${#files[@]} chromosome VCFs)"
    log() { echo "   [$(date +%H:%M:%S)] $*"; }

    # 1. concat per-chromosome VCFs (same individual -> concat, not merge)
    log "concat + sort"
    bcftools concat "${files[@]}" -Ou | bcftools sort -T "$vcf_dir" -Oz -o "$vcf_dir/concat.vcf.gz"
    tabix -f -p vcf "$vcf_dir/concat.vcf.gz"

    # 2. mean depth over all sites (incl. invariant) on the longest chromosome only
    #    (target_len.lst is sorted by length; reading all 17 chromosomes of the
    #    all-sites VCF takes a long time per species)
    #    all-sites VCF was renamed from output.vcf.gz to <species>_<run>.vcf.gz
    shopt -s nullglob
    allsites=("${sp_dir}${sp}"_*.vcf.gz)
    shopt -u nullglob
    if [ ${#allsites[@]} -ne 1 ]; then
        echo "SKIP $sp: expected 1 all-sites VCF (${sp}_*.vcf.gz), found ${#allsites[@]}"
        continue
    fi
    region=$(head -n1 "${sp_dir}target_len.lst")
    # index the all-sites VCF if it has none; if it isn't bgzipped, stream it with -t instead
    if [ ! -e "${allsites[0]}.tbi" ] && [ ! -e "${allsites[0]}.csi" ]; then
        log "no index for $(basename "${allsites[0]}"), running tabix"
        tabix -p vcf "${allsites[0]}" || true
    fi
    if [ -e "${allsites[0]}.tbi" ] || [ -e "${allsites[0]}.csi" ]; then
        sel=(-r "$region")
    else
        log "could not index (not bgzipped?), streaming with -t (slower)"
        sel=(-t "$region")
    fi
    log "mean depth on $region"
    mean_dp=$(bcftools query "${sel[@]}" -f '%INFO/DP\n' "${allsites[0]}" \
        | awk '$1!="." {s+=$1; n++} END {if (n>0) printf "%.0f", s/n; else print 0}') || mean_dp=0
    if [ "$mean_dp" -eq 0 ]; then
        echo "SKIP $sp: could not get mean depth from $(basename "${allsites[0]}")"
        continue
    fi
    max_dp=$(( mean_dp * MAXDP_FACTOR ))

    # 3. heterozygous SNPs within depth bounds
    log "het-only filter (DP ${MIN_DP}-${max_dp})"
    bcftools view -v snps \
        -i "GT=\"het\" && INFO/DP>=${MIN_DP} && INFO/DP<=${max_dp}" \
        "$vcf_dir/concat.vcf.gz" -Oz -o "$vcf_dir/het_only.vcf.gz"
    tabix -f -p vcf "$vcf_dir/het_only.vcf.gz"

    n_concat=$(bcftools view -H "$vcf_dir/concat.vcf.gz" | wc -l)
    n_het=$(bcftools view -H "$vcf_dir/het_only.vcf.gz" | wc -l)
    # replace any earlier row for this species
    awk -v s="$sp" -F'\t' '$1 != s' "$SUMMARY" > "$SUMMARY.tmp" && mv "$SUMMARY.tmp" "$SUMMARY"
    echo -e "${sp}\t${mean_dp}\t${max_dp}\t${n_concat}\t${n_het}" >> "$SUMMARY"
    echo "   mean DP ${mean_dp}, max DP ${max_dp}, kept ${n_het}/${n_concat} sites"
done

echo "Done. Summary: $SUMMARY"
