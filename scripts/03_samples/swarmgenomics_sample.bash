#!/bin/bash
# Script Name: swarmgenomics_sample.bash
# Description: SwarmGenomics preprocessing + modules (plantswarm_ploidy_malus.bash, 14.11.2025),
#              adapted to process a REPLICATE individual exactly like the original samples.
#              Called by 01_second_individuals.py (--engine swarm); can also be run by hand.
# Author: Aure Kylmänen (SwarmGenomics); adapted here for further samples of a species
#
# Used for: SwarmGenomics mapping and calling of every further sample (called by 01_second_individuals.py).
#
# Same as the original (unchanged): fasterq-dump, Trimmomatic PE (SLIDINGWINDOW:4:20 MINLEN:25
#   ILLUMINACLIP:adapters:2:30:10:2:keepBothReads), bwa mem, samtools sort, bcftools mpileup -C50 |
#   bcftools call -c, repeats.bed from the soft-masked (lowercase) reference + bedtools subtract,
#   per-chromosome VCFs, vcftools --min-alleles 2 --max-alleles 2, nQuire, idxstats,
#   heterozygosity and RoH modules.
#
# CHANGED (marked "# CHANGED" below):
#   1. Output folder and threads from the environment (SG_WORKDIR, THREADS), so replicates go to
#      their own folder and never touch the original species folders.
#   2. Reference staged in <out>/ref/ (symlink + uncompressed copy); an existing bwa index next to
#      the reference is re-used (symlinked), otherwise built there. The original script ran
#      'bwa index' and 'gunzip -c' on the shared reference itself - unsafe when several jobs run.
#   3. Several runs of one individual (comma-separated) are downloaded and concatenated.
#   4. target_len.lst copied from the original species folder (TARGET_LEN_FROM) so exactly the
#      same chromosomes are used; otherwise computed as before, with the GWH header fix
#      (cut the name at any whitespace, not only at a space).
#   5. All-sites VCF renamed to <name>_<first run>.vcf.gz (the name 01_het_only_vcf.sh and 02_run_pinpis_all.py expect).
#   6. RoH: bcftools concat of the per-chromosome VCFs (one sample) instead of
#      'bcftools merge --force-samples' (which made one sample column per chromosome).
#   7. Disk clean-up (CLEANUP=1, default): raw fastq after trimming, trimmed fastq after mapping,
#      uncompressed output.vcf after bgzip, unfiltered per-chromosome .vcf at the end.
#   8. MODULES=0 skips ploidy/idxstats/heterozygosity/RoH (not needed for piN/piS).
#   9. (population samples) MAX_PAIRS=N keeps only the first N read pairs after
#      download, to cut mapping time for very deep samples (e.g. 60-145x Sun et al. sylvestris).
#      Default: unset = all reads, i.e. unchanged behaviour. Both mate files are cut at the same
#      read, so pairs stay matched (fasterq-dump --split-files writes 4 lines per read).
#   The het-only + depth filter (the "vcf het" fix: GT=het only, INFO/DP 5..2x mean) is applied
#   afterwards by 01_second_individuals.py exactly as 01_het_only_vcf.sh does for the originals.
#
# Usage:
#   SG_WORKDIR=replicates/swarm THREADS=12 \
#   TARGET_LEN_FROM=Malus_baccata/target_len.lst \
#     bash swarmgenomics_sample.bash <name> <reference.fna[.gz]> <RUN1[,RUN2,...]>
#   optional: MAX_PAIRS=65000000 (about 30x for a 650 Mb genome with 2x150 bp reads)
# ====================================

set -euo pipefail

# ============================
# USAGE & INPUTS
# ============================
if [ "$#" -ne 3 ]; then
    echo "Usage: $0 <name> <path_to_reference_genome> <SRA_run[,SRA_run...]>"
    exit 1
fi

THREADS="${THREADS:-10}"                     # CHANGED (1)
SPECIES=$1                                   # here: replicate name, e.g. Malus_baccata__SAMN53883426
GENOME_FILE=$2
RUNS=$3
IFS=',' read -r -a RUN_LIST <<< "$RUNS"      # CHANGED (3)
FIRST_RUN="${RUN_LIST[0]}"
SRA_FILE="reads"                             # name of the (concatenated) fastq files
CLEANUP="${CLEANUP:-1}"
MODULES="${MODULES:-1}"
MAX_PAIRS="${MAX_PAIRS:-}"                   # CHANGED (9)

# ============================
# PATHS & TOOL LOCATIONS
# ============================
WORKING_DIR="${SG_WORKDIR:-$PWD}"     # CHANGED (1)
TOOL_DIR="${TOOL_DIR:-/path/to/software}"   # holds trimmomatics/adapters.fa and nQuire/
SCRIPTS="${SG_KEY_SCRIPTS:-/path/to/SwarmGenomics/key_scripts}"

ADAPTERS="${ADAPTERS:-${TOOL_DIR}/trimmomatics/adapters.fa}"
NQUIRE="${NQUIRE:-/path/to/software/nQuire}"

FASTQ_DIR="${WORKING_DIR}/${SPECIES}/fastq"
VCF_DIR="${WORKING_DIR}/${SPECIES}/vcf"
RESULTS_DIR="${WORKING_DIR}/${SPECIES}/results"
REF_DIR="${WORKING_DIR}/${SPECIES}/ref"

export TMPDIR="${WORKING_DIR}/${SPECIES}/tmp"
mkdir -p "$TMPDIR" "$FASTQ_DIR" "$REF_DIR"

TARGET_LEN="${WORKING_DIR}/${SPECIES}/target_len.lst"
BAM_FILE="${WORKING_DIR}/${SPECIES}/bwa.sorted.bam"
IDXSTATS_INPUT="${WORKING_DIR}/${SPECIES}/${SPECIES}_idxstats_output.txt"
IDXSTATS_CSV="${WORKING_DIR}/${SPECIES}/idxstats_clean.csv"
HET_RESULTS="heterozygosity_results.txt"
RoH_PLOT="${WORKING_DIR}/${SPECIES}/all_roh_bar_plots.R"
Ploidy_PLOT="${WORKING_DIR}/${SPECIES}/ploidy_barplot.R"
idxstats_PLOT="${WORKING_DIR}/${SPECIES}/idxstats.R"

# ============================
# VALIDATION
# ============================
echo "Validating inputs and tool paths..."
if [ ! -f "$GENOME_FILE" ]; then
    echo "ERROR: Reference genome file not found: $GENOME_FILE"
    exit 1
fi
REQUIRED_TOOLS=("fasterq-dump" "bwa" "samtools" "bcftools" "tabix" "bgzip" "trimmomatic" "vcftools" "bedtools" "python3")
if [ "$MODULES" = 1 ]; then
    REQUIRED_TOOLS+=("Rscript")
fi
for tool in "${REQUIRED_TOOLS[@]}"; do
    if ! command -v "$tool" &>/dev/null; then
        echo "ERROR: Required tool '$tool' not found in PATH."
        exit 1
    fi
done
if [ ! -f "$ADAPTERS" ]; then
    echo "ERROR: Adapters file not found: $ADAPTERS"
    exit 1
fi
echo "All inputs and tool paths are valid."

if [ "$MODULES" = 1 ] && [ -d "$SCRIPTS" ]; then
    cp "$SCRIPTS"/* "$WORKING_DIR/$SPECIES/" 2>/dev/null || true
fi

# ============================
# REFERENCE (CHANGED 2): stage in ref/, re-use an existing bwa index
# ============================
base=$(basename "$GENOME_FILE")
ln -sf "$(readlink -f "$GENOME_FILE")" "$REF_DIR/$base"
REF_LOCAL="$REF_DIR/$base"
if [[ "$GENOME_FILE" == *.gz ]]; then
    GENOME_UNCOMPRESSED="$REF_DIR/${base%.gz}"
    [ -s "$GENOME_UNCOMPRESSED" ] || gunzip -c "$GENOME_FILE" > "$GENOME_UNCOMPRESSED"
else
    GENOME_UNCOMPRESSED="$REF_LOCAL"
fi
have_index=1
for ext in amb ann bwt pac sa; do
    [ -s "${GENOME_FILE}.${ext}" ] || have_index=0
done
if [ "$have_index" = 1 ]; then
    echo "Re-using bwa index of ${GENOME_FILE}"
    for ext in amb ann bwt pac sa; do
        ln -sf "$(readlink -f "${GENOME_FILE}.${ext}")" "${REF_LOCAL}.${ext}"
    done
elif [ ! -s "${REF_LOCAL}.bwt" ]; then
    echo "Indexing the reference (no existing bwa index found)"
    bwa index "$REF_LOCAL"
fi
[ -s "${GENOME_UNCOMPRESSED}.fai" ] || samtools faidx "$GENOME_UNCOMPRESSED"

# ============================
# PREPROCESSING PIPELINE
# ============================
echo "Starting preprocessing..."

# Step 1: SRA -> FASTQ (CHANGED 3: several runs concatenated)
echo "Downloading ${RUNS}"
for run in "${RUN_LIST[@]}"; do
    if [ ! -s "${FASTQ_DIR}/${run}_1.fastq" ]; then
        fasterq-dump --outdir "${FASTQ_DIR}" --split-files -e "$THREADS" "${run}"
    fi
done
if [ "${#RUN_LIST[@]}" -eq 1 ]; then
    mv "${FASTQ_DIR}/${FIRST_RUN}_1.fastq" "${FASTQ_DIR}/${SRA_FILE}_1.fastq"
    mv "${FASTQ_DIR}/${FIRST_RUN}_2.fastq" "${FASTQ_DIR}/${SRA_FILE}_2.fastq"
else
    for m in 1 2; do
        cat $(for run in "${RUN_LIST[@]}"; do echo "${FASTQ_DIR}/${run}_${m}.fastq"; done) \
            > "${FASTQ_DIR}/${SRA_FILE}_${m}.fastq"
        for run in "${RUN_LIST[@]}"; do rm -f "${FASTQ_DIR}/${run}_${m}.fastq"; done
    done
fi
rm -f "${FASTQ_DIR}"/*.fastq.unpaired "${FASTQ_DIR}"/*_[!12].fastq 2>/dev/null || true

# CHANGED (9): optional downsampling to the first MAX_PAIRS read pairs
if [ -n "$MAX_PAIRS" ] && [ "$MAX_PAIRS" -gt 0 ]; then
    n1=$(( $(wc -l < "${FASTQ_DIR}/${SRA_FILE}_1.fastq") / 4 ))
    if [ "$n1" -gt "$MAX_PAIRS" ]; then
        echo "Downsampling: keeping the first ${MAX_PAIRS} of ${n1} read pairs (MAX_PAIRS)"
        for m in 1 2; do
            head -n $(( MAX_PAIRS * 4 )) "${FASTQ_DIR}/${SRA_FILE}_${m}.fastq" > "${FASTQ_DIR}/${SRA_FILE}_${m}.sub.fastq"
            mv "${FASTQ_DIR}/${SRA_FILE}_${m}.sub.fastq" "${FASTQ_DIR}/${SRA_FILE}_${m}.fastq"
        done
    else
        echo "Downsampling: ${n1} read pairs <= MAX_PAIRS ${MAX_PAIRS}, all kept"
    fi
fi

# Step 3: Trimmomatic (unchanged parameters)
TOTAL_MEM_GB=$(free -g | awk '/^Mem:/{print $2}')
JAVA_HEAP=$((TOTAL_MEM_GB / 2))
export _JAVA_OPTIONS="-Xmx${JAVA_HEAP}G"
echo "Trimming adapters and low quality bases"
trimmomatic PE -threads $THREADS \
    ${FASTQ_DIR}/${SRA_FILE}_1.fastq ${FASTQ_DIR}/${SRA_FILE}_2.fastq \
    ${FASTQ_DIR}/${SRA_FILE}_1_paired.fastq.gz ${FASTQ_DIR}/${SRA_FILE}_1_unpaired.fastq.gz \
    ${FASTQ_DIR}/${SRA_FILE}_2_paired.fastq.gz ${FASTQ_DIR}/${SRA_FILE}_2_unpaired.fastq.gz \
    SLIDINGWINDOW:4:20 MINLEN:25 ILLUMINACLIP:${ADAPTERS}:2:30:10:2:keepBothReads
if [ "$CLEANUP" = 1 ]; then                                   # CHANGED (7)
    rm -f ${FASTQ_DIR}/${SRA_FILE}_1.fastq ${FASTQ_DIR}/${SRA_FILE}_2.fastq
fi

# Step 6: bwa mem (unchanged)
echo "Aligning"
bwa mem -t $THREADS "$REF_LOCAL" \
    ${FASTQ_DIR}/${SRA_FILE}_1_paired.fastq.gz \
    ${FASTQ_DIR}/${SRA_FILE}_2_paired.fastq.gz \
    > ${WORKING_DIR}/${SPECIES}/${SRA_FILE}.sam

# Step 7-8: sort, index (unchanged)
samtools sort -@ $THREADS ${WORKING_DIR}/${SPECIES}/${SRA_FILE}.sam -o ${BAM_FILE}
rm ${WORKING_DIR}/${SPECIES}/${SRA_FILE}.sam
samtools index ${BAM_FILE}
if [ "$CLEANUP" = 1 ]; then                                   # CHANGED (7)
    rm -f ${FASTQ_DIR}/*.fastq.gz
fi

# Step 10: variant calling (unchanged)
bcftools mpileup -C50 -f "$GENOME_UNCOMPRESSED" ${BAM_FILE} | \
bcftools call -c -o ${WORKING_DIR}/${SPECIES}/output.vcf

# Step 11: repeats bed (unchanged)
perl -lne 'if(/^(>.*)/){ $head=$1 } else { $fa{$head} .= $_ } END{ foreach $s (sort(keys(%fa))){ print "$s\n$fa{$s}\n" }}' \
    "$GENOME_UNCOMPRESSED" | \
perl -lne 'if(/^>(\S+)/){ $n=$1} else { while(/([a-z]+)/g){ printf("%s\t%d\t%d\n",$n,pos($_)-length($1),pos($_)) } }' \
    > ${WORKING_DIR}/${SPECIES}/repeats.bed

# Step 12: remove repeats (unchanged)
bedtools subtract -header -a ${WORKING_DIR}/${SPECIES}/output.vcf -b ${WORKING_DIR}/${SPECIES}/repeats.bed > ${WORKING_DIR}/${SPECIES}/output_no_repeats.vcf
mv ${WORKING_DIR}/${SPECIES}/output_no_repeats.vcf ${WORKING_DIR}/${SPECIES}/output.vcf

# Step 13: chromosomes (CHANGED 4)
if [ -n "${TARGET_LEN_FROM:-}" ] && [ -s "${TARGET_LEN_FROM}" ]; then
    echo "Using chromosome list of the original sample: ${TARGET_LEN_FROM}"
    cp "${TARGET_LEN_FROM}" "$TARGET_LEN"
else
    awk '
        /^>/ { if (NR>1) seqs[name]=len; name=substr($0,2); sub(/[[:space:]].*/,"",name); len=0; next }
        { len+=length($0) }
        END { seqs[name]=len; for(s in seqs) print s, seqs[s] }
    ' "$GENOME_UNCOMPRESSED" | sort -k2,2nr | awk -v max_scaffolds=17 'NR<=max_scaffolds {print $1}' > "$TARGET_LEN"
fi

bcftools view ${WORKING_DIR}/${SPECIES}/output.vcf -Oz -o ${WORKING_DIR}/${SPECIES}/output.vcf.gz
tabix -p vcf ${WORKING_DIR}/${SPECIES}/output.vcf.gz
if [ "$CLEANUP" = 1 ]; then                                   # CHANGED (7)
    rm -f ${WORKING_DIR}/${SPECIES}/output.vcf
fi

# Step 14: per-chromosome VCFs (unchanged)
mkdir -p $VCF_DIR
cd $VCF_DIR
while read chr; do
    [ -z "$chr" ] && continue
    tabix -h "${WORKING_DIR}/${SPECIES}/output.vcf.gz" "$chr" > "${chr}.vcf"
done < "$TARGET_LEN"

# Step 15: vcftools filter (unchanged; the het-only/depth filter follows in 01_second_individuals.py = 01_het_only_vcf.sh)
for file in *.vcf; do
    vcftools --vcf $file --minDP 5 --min-alleles 2 --max-alleles 2 --recode --recode-INFO-all --out ${file%.vcf}_filtered
done

# Step 16: compress + index (unchanged)
for file in *_filtered.recode.vcf; do
    bgzip -@ $THREADS $file
    bcftools index ${file}.gz
done

cd $WORKING_DIR/$SPECIES

# CHANGED (5): name expected by 01_het_only_vcf.sh and 02_run_pinpis_all.py
mv output.vcf.gz "${SPECIES}_${FIRST_RUN}.vcf.gz"
mv output.vcf.gz.tbi "${SPECIES}_${FIRST_RUN}.vcf.gz.tbi"

echo "Preprocessing completed."

if [ "$MODULES" = 1 ]; then
    mkdir -p "$RESULTS_DIR"

    # Ploidy (unchanged)
    echo "Starting nQuire for ploidy estimation"
    $NQUIRE/nQuire create -b "${BAM_FILE}" -o "${SPECIES}" -x
    $NQUIRE/nQuire histo "${SPECIES}.bin" > "histo.txt"
    $NQUIRE/nQuire denoise "${SPECIES}.bin" -o "${SPECIES}_denoised"
    $NQUIRE/nQuire lrdmodel -t ${THREADS} "${SPECIES}_denoised.bin" > "${SPECIES}_ploidy_results.txt"
    Rscript "${Ploidy_PLOT}" || echo "ploidy plot failed, continuing"
    cp ${SPECIES}_ploidy_results.txt "${RESULTS_DIR}/"

    # idxstats (unchanged)
    samtools idxstats "${BAM_FILE}" > "${IDXSTATS_INPUT}"
    READ_LENGTH="$(samtools view "${BAM_FILE}" | head -n 1000 | \
        awk '{if($10 != "*") print length($10)}' | sort | uniq -c | sort -nr | head -n1 | awk '{print $2}' || true)"
    awk 'BEGIN {OFS=","; print "chrom,length,mapped,unmapped"} {print $1,$2,$3,$4}' "${IDXSTATS_INPUT}" > "${IDXSTATS_CSV}"
    Rscript "${idxstats_PLOT}" "${IDXSTATS_CSV}" "${READ_LENGTH}" || echo "idxstats plot failed, continuing"
    cp -- *.png "${RESULTS_DIR}/" 2>/dev/null || true
    cp "${IDXSTATS_CSV}" "${IDXSTATS_INPUT}" "${RESULTS_DIR}/" 2>/dev/null || true

    # Heterozygosity (unchanged SwarmGenomics module)
    rm -f "${HET_RESULTS}"
    echo -e "Chromosome\tHeterozygosity\tLength" >> "${HET_RESULTS}"
    shopt -s nullglob
    for vcf_file in "${VCF_DIR}"/*.vcf; do
        chrom=$(basename "$vcf_file" .vcf)
        scaffold_length=$(grep -m 1 "^##contig=<ID=${chrom}," "$vcf_file" | grep -oP "length=\K\d+" || true)
        [ -z "$scaffold_length" ] && continue
        heterozygosity=$(bcftools query -f '[%GT\n]' "$vcf_file" | \
            awk 'BEGIN {het=0; hom=0}
                 {if ($0 == "0/1" || $0 == "1/0") het+=1; else if ($0 == "0/0" || $0 == "1/1") hom+=1}
                 END {if (het+hom > 0) printf "%.6f\n", het/(het+hom); else print 0}')
        echo -e "$chrom\t$heterozygosity\t$scaffold_length" >> "${HET_RESULTS}"
    done
    shopt -u nullglob
    Rscript "${WORKING_DIR}/${SPECIES}/plot_heterozygosity.R" || echo "het plot failed, continuing"
    cp "${HET_RESULTS}" "${RESULTS_DIR}/" 2>/dev/null || true

    # RoH (CHANGED 6: concat, one sample)
    files=()
    while read chr; do
        [ -z "$chr" ] && continue
        files+=("${VCF_DIR}/${chr}_filtered.recode.vcf.gz")
    done < "$TARGET_LEN"
    bcftools concat -O z -o "${VCF_DIR}/concat_roh.vcf.gz" "${files[@]}"
    bcftools roh -G30 --AF-dflt 0.4 "${VCF_DIR}/concat_roh.vcf.gz" > "${VCF_DIR}/roh_results.txt"
    awk '/^# RG/ {print; in_block=1} in_block && /^RG/' "${VCF_DIR}/roh_results.txt" > "${VCF_DIR}/RG.txt"
    (cd "${VCF_DIR}" && Rscript "${RoH_PLOT}") || echo "RoH plot failed, continuing"
    cp "${VCF_DIR}/roh_results.txt" "${VCF_DIR}/RG.txt" "${RESULTS_DIR}/" 2>/dev/null || true
fi

if [ "$CLEANUP" = 1 ]; then                                   # CHANGED (7)
    rm -f "${VCF_DIR}"/*.vcf "${VCF_DIR}"/*.log
    rm -rf "$TMPDIR" "$FASTQ_DIR"
fi
echo "SWARMGENOMICS_REPLICATE_DONE ${SPECIES}"
