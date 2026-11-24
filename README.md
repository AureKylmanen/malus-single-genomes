# malus-single-genomes

Analysis scripts for

> Kylmänen A, Demir B, Gossmann TI. *Hybrid ancestry and lineage differences in nonsynonymous diversity across
> apple species.* (in preparation)

The repository contains the custom code behind the results: πN/πS from single genomes, the sample checks, the
hybrid-ancestry tests, the comparative models, their robustness checks and the population-genetic analyses. Steps
that only run standard software with the settings given in the Methods are not scripted here: read mapping and
genotyping of the main samples (SwarmGenomics; Kylmänen et al. 2026, *Molecular Ecology Resources*), ploidy
(nQuire), topology tests (IQ-TREE, ASTRAL) and the figures.

## Scripts

Scripts are grouped by analysis in numbered folders, in the order the analysis runs. Within a folder, numbered
scripts are run in that order because each needs the output of the one before; scripts without a number are
independent of each other and can run in any order once the earlier folders are done. `pin_pis.py`,
`omega_null.py` and `swarmgenomics_sample.bash` are called by other scripts and are not run directly.

Each script starts with a header that says what it does, what it reads and writes, and a `Used for:` line naming
the part of the manuscript it produces; `python3 <script> --help` prints it with the options.

```
scripts/
  01_pinpis/            πN/πS per genome
    01_het_only_vcf.sh              heterozygous SNPs, depth 5 to twice the mean depth
    02_run_pinpis_all.py            species_table.tsv; pin_pis.py and omega_null.py for every species; hom-ALT/het ratio
    pin_pis.py                      0-fold/4-fold sites and heterozygous sites per gene; πN, πS, πN/πS, gene bootstrap
    omega_null.py                   genes with πN/πS > 1 expected if all genes shared the genome-wide ratio (Note S3)
  02_gene_sets/         orthology and shared gene sets
    01_species_tree.py              longest valid CDS per gene, BUSCO, codon alignments, IQ-TREE species tree
    02_orthogroups_constraint_go.py OrthoFinder; later also divergence dN/dS to Pyrus, constraint classes and GO terms
    03_gene_sets.py                 πN/πS on shared orthogroups, length-matched orthogroups and shared BUSCO genes
    04_random_gene_splits.py        same-gene tables with Pyrus; slopes with πS and πN/πS from different gene halves
  03_samples/           second individuals and population samples
    01_second_individuals.py        finds, maps, calls and compares second individuals; also maps population trees
    02_allele_balance.py            screen for heterozygous calls with skewed allele fractions
    03_population_pinpis.py         population πN, πS, πN/πS; heterozygosity of each tree; kinship
    04_species_means.py             species values as means over independent individuals
    swarmgenomics_sample.bash       SwarmGenomics steps for one sample (called by 01_second_individuals.py)
  04_hybrids/           hybrid ancestry and inbreeding
    het_landscape.py                heterozygosity in 1-Mb windows; two-class mixture and hidden Markov model
    allele_sharing.py               derived alleles shared with the references of the two core clades
    f1_test.py                      single-genome F1 test of Weyna et al. (2022)
    constraint_hybrids.py           πN/πS by constraint class in uniformly heterozygous genomes
    roh.sh                          runs of homozygosity from heterozygosity at all callable sites
  05_lineage/           πN/πS against πS and the lineage difference
    pgls.py                         phylogenetic GLS of πN/πS on lineage and πS
    pgls_depth.py                   the same with sequencing depth as covariate
    pgls_drop_lineage.sh            the same without each outside-core lineage in turn
    pnps_vs_ps.py                   slope of πN/πS on πS against the expectation under a shared gamma DFE
    scaling.py                      slopes of πN on πS among species, individuals and population trees
    gc_conservative.py              πN/πS on GC-conservative heterozygous sites
    shift_detection.R               shifts in mean πN/πS on every branch, parametric bootstrap
    defence_genes.py                NLR and LRR-RLK genes against the genome background
  06_branch_dnds/       divergence on the species tree
    01_codon_alignments.py          codon alignments and gene trees of single-copy orthogroups
    02_branch_dnds.py               branch dN/dS by branch class (codeml free-ratio model)
    03_branch_dnds_simulation.py    bias of the pipeline, from genes simulated with a constant ω
  07_ne_and_rates/      long-term Ne and synonymous rates
    01_psmc.sh                      PSMC from the all-sites VCFs
    02_psmc_theta.py                long-term θ, time-weighted harmonic mean of the PSMC curve
    03_pairwise_divergence.py       4-fold divergence between reference assemblies
    04_relative_rates.py            relative rate of synonymous substitution, clade VII as reference
  08_dfe_popgen/        DFE and population genetics of the population samples
    01_dfe_sfs.py                   site frequency spectra and gamma DFE (fastDFE)
    02_dfe_compare.py               shared DFE shape between two populations; observed and predicted πN/πS ratio
    03_tajima_d.py                  Tajima's D at 4-fold and 0-fold sites (from the spectra of 01)
    04_ld_decay.py                  decay of linkage disequilibrium, ρ/θ
```

Dependencies between folders: `02_gene_sets/03_gene_sets.py` needs the per-gene tables of `01_pinpis`;
`04_hybrids/constraint_hybrids.py`, `05_lineage/defence_genes.py` and `06_branch_dnds` need the orthogroups of
`02_gene_sets/02_orthogroups_constraint_go.py`; `08_dfe_popgen` needs the population samples of `03_samples`.

`data/species_tree.nwk` is the species tree used in all comparative analyses; `data/population_runs.tsv` lists the
trees of the four population samples.

## Setup

```bash
conda env create -f environment.yml
conda activate malus-single-genomes
Rscript -e 'install.packages("PhylogeneticEM", repos = "https://cloud.r-project.org")'   # 05_lineage/shift_detection.R
```

SwarmGenomics and nQuire are installed separately. All scripts run from one working directory that holds one
SwarmGenomics folder per species (`Malus_sylvestris/`, ...) and a link to the scripts:

```bash
cd /path/to/working_dir
ln -s /path/to/malus-single-genomes/scripts scripts
```

The central input is `species_table.tsv`, one row per species (`species`, `include`, `fasta`, `gff`); the annotation
must use the sequence names of the assembly the reads were mapped to. Assemblies, annotations and runs of every
sample are listed in Supplementary Data S1.

## Order of the analysis

```bash
# πN/πS per genome
python3 scripts/01_pinpis/02_run_pinpis_all.py table      # first: writes species_table.tsv - check by hand
bash    scripts/01_pinpis/01_het_only_vcf.sh
python3 scripts/01_pinpis/02_run_pinpis_all.py run --jobs 4      # pin_pis.py + omega_null.py per species
python3 scripts/02_gene_sets/01_species_tree.py all --threads 32 --jobs 4 --lineage eudicots_odb10
python3 scripts/02_gene_sets/02_orthogroups_constraint_go.py orthofinder   # -> category/Orthogroups.tsv
python3 scripts/02_gene_sets/03_gene_sets.py                             # -> selection/v2/sets/pinpis_<set>.tsv
python3 scripts/02_gene_sets/04_random_gene_splits.py table --orthogroups category/Orthogroups.tsv --out selection/v2/split
python3 scripts/02_gene_sets/04_random_gene_splits.py split --set og16 --reps 500 --tree data/species_tree.nwk --out selection/v2/split
python3 scripts/02_gene_sets/02_orthogroups_constraint_go.py divergence --ref Malus_domestica --outgroup Pyrus_betulifolia   # constraint classes, used in 04 and 05

# second individuals and population samples
python3 scripts/03_samples/01_second_individuals.py discover           # -> replicates/candidates.tsv; set 'use'
python3 scripts/03_samples/01_second_individuals.py run --jobs 2 --threads 24
python3 scripts/03_samples/01_second_individuals.py compare
python3 scripts/03_samples/01_second_individuals.py add --repdir popval_ioensis --species Malus_ioensis --force-use \
    --accessions $(awk -F'\t' '$1 == "ioensis" {print $3}' data/population_runs.tsv)   # likewise the others
python3 scripts/03_samples/01_second_individuals.py run --repdir popval_ioensis --jobs 3 --threads 24
python3 scripts/03_samples/02_allele_balance.py --extra "popval_*/swarm/*/*.vcf.gz"
python3 scripts/03_samples/03_population_pinpis.py sheet --species Malus_ioensis --repdirs popval_ioensis
python3 scripts/03_samples/03_population_pinpis.py run   --species Malus_ioensis
python3 scripts/03_samples/04_species_means.py

# hybrid ancestry and runs of homozygosity
python3 scripts/04_hybrids/het_landscape.py
python3 scripts/04_hybrids/allele_sharing.py align --jobs 24
python3 scripts/04_hybrids/allele_sharing.py sites --focal floribunda=Malus_floribunda ... --jobs 8
python3 scripts/04_hybrids/allele_sharing.py test
python3 scripts/04_hybrids/f1_test.py --genome "main=selection/v2/*.pinpis_genes.tsv" --out popgen/f1_test
bash    scripts/04_hybrids/roh.sh Malus_* popval_*/swarm/*
python3 scripts/04_hybrids/constraint_hybrids.py run

# πN/πS, πS and lineage
python3 scripts/05_lineage/pgls.py --data selection/v2/sets/pinpis_og_shared.tsv --tree data/species_tree.nwk
python3 scripts/05_lineage/pnps_vs_ps.py --traits selection/v2/split/pinpis_og17.tsv --tree data/species_tree.nwk
python3 scripts/05_lineage/scaling.py --with-pop
python3 scripts/05_lineage/gc_conservative.py run --jobs 8 ; python3 scripts/05_lineage/gc_conservative.py summary
Rscript scripts/05_lineage/shift_detection.R
python3 scripts/05_lineage/pgls_depth.py
bash    scripts/05_lineage/pgls_drop_lineage.sh
python3 scripts/02_gene_sets/02_orthogroups_constraint_go.py test --constraint category/divergence_Malus_domestica_Pyrus_betulifolia.tsv --tag constraint
python3 scripts/02_gene_sets/02_orthogroups_constraint_go.py emapper            # then: test --go <emapper annotations> --obo go-basic.obo --tag go
python3 scripts/05_lineage/defence_genes.py hmm --pfam Pfam-A.hmm --cpu 24 # then: defence_genes.py test ...
python3 scripts/06_branch_dnds/01_codon_alignments.py run --hyphy hyphy --iqtree iqtree3
python3 scripts/06_branch_dnds/02_branch_dnds.py run --codeml codeml              # then: concat, summarize
python3 scripts/06_branch_dnds/03_branch_dnds_simulation.py --codeml codeml

# long-term Ne and synonymous rates
bash    scripts/07_ne_and_rates/01_psmc.sh
python3 scripts/07_ne_and_rates/02_psmc_theta.py
python3 scripts/07_ne_and_rates/03_pairwise_divergence.py
python3 scripts/07_ne_and_rates/04_relative_rates.py

# DFE and population genetics (per population; pairs for 02_dfe_compare.py)
python3 scripts/08_dfe_popgen/01_dfe_sfs.py sfs --species Malus_ioensis ... ; python3 scripts/08_dfe_popgen/01_dfe_sfs.py dfe ...
python3 scripts/08_dfe_popgen/02_dfe_compare.py --core <dfe dir> --outside <dfe dir> --out <pair dir>
python3 scripts/08_dfe_popgen/03_tajima_d.py ...
python3 scripts/08_dfe_popgen/04_ld_decay.py ...
```

`...` stands for options described in each script's header. The trees in each population estimate (diploid by
nQuire, unrelated by kinship, passing the allele-balance screen) are set in
`popval_<population>/population/samples.tsv` before `03_population_pinpis.py run`; the decisions are in
Supplementary Data S1. PRJNA1252109 was not in ENA at the time of analysis; `01_second_individuals.py add --ena-tsv`
takes a run table in ENA format instead of an ENA lookup.

## Citation and licence

Please cite the paper above and SwarmGenomics. MIT licence (`LICENSE`).
