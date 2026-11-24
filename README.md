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

All scripts are in `scripts/`. Each starts with a header that says what it does, what it reads and writes, and a
`Used for:` line naming the part of the manuscript it produces; `python3 scripts/<script> --help` prints it with
the options.

| Step | Script | Does |
|---|---|---|
| **πN/πS per genome** | `het_only_vcf.sh` | heterozygous SNPs from the SwarmGenomics VCFs, depth 5 to twice the mean depth |
| | `pin_pis.py` | 0-fold and 4-fold sites and heterozygous sites per gene; πN, πS, πN/πS with gene-bootstrap CIs |
| | `run_pinpis_all.py` | builds `species_table.tsv`, runs `pin_pis.py` for every species, hom-ALT/het ratio |
| | `species_tree.py` | longest valid CDS per gene, BUSCO, codon alignments and IQ-TREE species tree |
| | `orthogroups_constraint_go.py` | OrthoFinder orthogroups; divergence dN/dS to *Pyrus*; lineage difference by constraint class and GO term |
| | `gene_sets.py` | πN/πS on shared orthogroups, length-matched orthogroups and shared BUSCO genes |
| **Samples** | `second_individuals.py` | finds, processes and compares second individuals; also processes the population trees |
| | `swarmgenomics_sample.bash` | SwarmGenomics steps for one further sample (called by `second_individuals.py`) |
| | `allele_balance.py` | screen of every library for heterozygous calls with skewed allele fractions |
| | `population_pinpis.py` | population πN, πS and πN/πS, heterozygosity of each tree on the same sites, kinship |
| | `species_means.py` | species values as means over independent individuals |
| **Hybrid ancestry** | `het_landscape.py` | heterozygosity in 1-Mb windows; two-class mixture and hidden Markov model |
| | `allele_sharing.py` | derived alleles at heterozygous sites shared with the references of the two core clades |
| | `f1_test.py` | single-genome F1 test of Weyna et al. (2022) |
| | `constraint_hybrids.py` | πN/πS by constraint class in uniformly heterozygous genomes against other genomes |
| | `roh.sh` | runs of homozygosity from heterozygosity at all callable sites |
| **πN/πS, πS and lineage** | `pgls.py` | phylogenetic GLS of πN/πS on lineage and πS |
| | `pgls_depth.py` | the same with sequencing depth as covariate |
| | `pgls_drop_lineage.sh` | the same without each outside-core lineage in turn |
| | `pnps_vs_ps.py` | slope of πN/πS on πS against the expectation under a shared gamma DFE |
| | `random_gene_splits.py` | the same slopes with πS and πN/πS from different random halves of the genes |
| | `scaling.py` | slopes of πN on πS among species, individuals of a species and population trees |
| | `gc_conservative.py` | πN/πS on GC-conservative heterozygous sites |
| | `shift_detection.R` | shifts in mean πN/πS on every branch of the tree, with a parametric bootstrap |
| | `defence_genes.py` | NLR and LRR-RLK genes against the genome background |
| | `codon_alignments.py` | codon alignments and gene trees of single-copy orthogroups (input of `branch_dnds.py`) |
| | `branch_dnds.py` | branch dN/dS by branch class (codeml free-ratio model) |
| | `branch_dnds_simulation.py` | bias of the branch dN/dS pipeline, from genes simulated with a constant ω |
| **Long-term N<sub>e</sub> and rates** | `psmc.sh` | PSMC from the all-sites VCFs |
| | `psmc_theta.py` | long-term θ as the time-weighted harmonic mean of the PSMC curve |
| | `pairwise_divergence.py` | 4-fold divergence between reference assemblies |
| | `relative_rates.py` | relative rate of synonymous substitution, with clade VII as reference |
| **DFE and population genetics** | `dfe_sfs.py` | site frequency spectra and gamma DFE (fastDFE) of a population sample |
| | `dfe_compare.py` | test of a shared DFE shape between two populations; observed and predicted πN/πS ratio |
| | `tajima_d.py` | Tajima's D at 4-fold and 0-fold sites |
| | `ld_decay.py` | decay of linkage disequilibrium and ρ/θ |

`data/species_tree.nwk` is the species tree used in all comparative analyses; `data/population_runs.tsv` lists the
trees of the four population samples.

## Setup

```bash
conda env create -f environment.yml
conda activate malus-single-genomes
Rscript -e 'install.packages("PhylogeneticEM", repos = "https://cloud.r-project.org")'   # shift_detection.R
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
python3 scripts/run_pinpis_all.py table                  # species_table.tsv - check by hand
bash    scripts/het_only_vcf.sh
python3 scripts/run_pinpis_all.py run --jobs 4
python3 scripts/species_tree.py all --threads 32 --jobs 4 --lineage eudicots_odb10
python3 scripts/orthogroups_constraint_go.py orthofinder   # -> category/Orthogroups.tsv
python3 scripts/gene_sets.py                             # -> selection/v2/sets/pinpis_<set>.tsv

# second individuals and population samples
python3 scripts/second_individuals.py discover           # -> replicates/candidates.tsv; set 'use'
python3 scripts/second_individuals.py run --jobs 2 --threads 24
python3 scripts/second_individuals.py compare
python3 scripts/second_individuals.py add --repdir popval_ioensis --species Malus_ioensis --force-use \
    --accessions $(awk -F'\t' '$1 == "ioensis" {print $3}' data/population_runs.tsv)   # likewise the others
python3 scripts/second_individuals.py run --repdir popval_ioensis --jobs 3 --threads 24
python3 scripts/allele_balance.py --extra "popval_*/swarm/*/*.vcf.gz"
python3 scripts/population_pinpis.py sheet --species Malus_ioensis --repdirs popval_ioensis
python3 scripts/population_pinpis.py run   --species Malus_ioensis
python3 scripts/species_means.py

# hybrid ancestry and runs of homozygosity
python3 scripts/het_landscape.py
python3 scripts/allele_sharing.py align --jobs 24
python3 scripts/allele_sharing.py sites --focal floribunda=Malus_floribunda ... --jobs 8
python3 scripts/allele_sharing.py test
python3 scripts/f1_test.py --genome "main=selection/v2/*.pinpis_genes.tsv" --out popgen/f1_test
bash    scripts/roh.sh Malus_* popval_*/swarm/*
python3 scripts/orthogroups_constraint_go.py divergence --ref Malus_domestica --outgroup Pyrus_betulifolia
python3 scripts/constraint_hybrids.py run

# πN/πS, πS and lineage
python3 scripts/pgls.py --data selection/v2/sets/pinpis_og_shared.tsv --tree data/species_tree.nwk
python3 scripts/pnps_vs_ps.py --traits selection/v2/split/pinpis_og17.tsv --tree data/species_tree.nwk
python3 scripts/random_gene_splits.py table --orthogroups category/Orthogroups.tsv --out selection/v2/split
python3 scripts/random_gene_splits.py split --set og16 --reps 500 --tree data/species_tree.nwk --out selection/v2/split
python3 scripts/scaling.py --with-pop
python3 scripts/gc_conservative.py run --jobs 8 ; python3 scripts/gc_conservative.py summary
Rscript scripts/shift_detection.R
python3 scripts/pgls_depth.py
bash    scripts/pgls_drop_lineage.sh
python3 scripts/orthogroups_constraint_go.py test --constraint category/divergence_Malus_domestica_Pyrus_betulifolia.tsv --tag constraint
python3 scripts/orthogroups_constraint_go.py emapper            # then: test --go <emapper annotations> --obo go-basic.obo --tag go
python3 scripts/defence_genes.py hmm --pfam Pfam-A.hmm --cpu 24 # then: defence_genes.py test ...
python3 scripts/codon_alignments.py run --hyphy hyphy --iqtree iqtree3
python3 scripts/branch_dnds.py run --codeml codeml              # then: concat, summarize
python3 scripts/branch_dnds_simulation.py --codeml codeml

# long-term Ne and synonymous rates
bash    scripts/psmc.sh
python3 scripts/psmc_theta.py
python3 scripts/pairwise_divergence.py
python3 scripts/relative_rates.py

# DFE and population genetics (per population; pairs for dfe_compare.py)
python3 scripts/dfe_sfs.py sfs --species Malus_ioensis ... ; python3 scripts/dfe_sfs.py dfe ...
python3 scripts/dfe_compare.py --core <dfe dir> --outside <dfe dir> --out <pair dir>
python3 scripts/tajima_d.py ...
python3 scripts/ld_decay.py ...
```

`...` stands for options described in each script's header. The trees in each population estimate (diploid by
nQuire, unrelated by kinship, passing the allele-balance screen) are set in
`popval_<population>/population/samples.tsv` before `population_pinpis.py run`; the decisions are in
Supplementary Data S1. PRJNA1252109 was not in ENA at the time of analysis; `second_individuals.py add --ena-tsv`
takes a run table in ENA format instead of an ENA lookup.

## Citation and licence

Please cite the paper above and SwarmGenomics. MIT licence (`LICENSE`).
