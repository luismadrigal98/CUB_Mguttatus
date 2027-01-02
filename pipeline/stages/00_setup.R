##' @title CUB in Mimulus guttatus — Paper-replication pipeline (CUB-only scope)
##'
##' @author Luis Javier Madrigal-Roca & John K. Kelly
##' @date   2026-08-14
##' ____________________________________________________________________________
##'
##' This script contains ONLY the code required to reproduce the figures,
##' tables, and quantitative claims in the codon-usage-bias manuscript
##' resubmitted to New Phytologist (successor to NPH-MS-2026-57041).
##'
##' %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##' SCOPE CHANGE, 2026-08-14
##' %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
##' 
##' Built from `main.R` (preserved at `archive/main_full_analysis_2026-08-14.R`)
##' after the editor approved refocusing the paper on codon usage bias alone.
##' Two changes of substance:
##'
##'   1. WITHIN-GENE POSITIONAL ANALYSES REMOVED — π by distance from gene
##'      start, the first-300 bp decomposition, and the translational-ramp
##'      models moved verbatim to `paper2_linked_selection.R`.  Referee 1 did
##'      not dispute the pattern; the objection was that with no direct measure
##'      of recombination rate, background-selection amelioration cannot be
##'      separated from GC-biased gene conversion or from mutagenic
##'      recombination.  That needs polymorphism-vs-divergence, which needs the
##'      JUNG1 outgroup and the within-gene recombination map — both pending.
##'      The π-versus-expression / π-versus-selection result STAYS: it is the
##'      McVean & Charlesworth expectation and never used position.
##'
##'   2. PREFERRED CODONS NO LONGER COME FROM AnaCoDa — Section 8.2 now calls
##'      `detect_preferred_codons()` (src/detect_preferred_codons.R), which
##'      estimates the optimal codon from the expression-regime contrast in this
##'      study's own data.  AnaCoDa is archived upstream and its trajectory
##'      figure drew a referee objection.  ROC-SEMPPR is retained only as a
##'      supplementary cross-check (18/19 families agree) and for the S_ROC load
##'      axis.  Note S_Wright is unaffected: it is inverted from observed Q at
##'      4-fold sites and needs only the preferred base identity, so the drift
##'      barrier, the selection group and the GO enrichment carry over intact.
##'
##' Section headers below map onto the paper's Results subsections; each lists
##' the figures, tables, and cited values it produces.  Exploratory analyses,
##' alternative parameterizations, diagnostics and model-selection runs live in
##' `full_analysis.R` (verbatim copy of the historical pipeline).
##'
##' Pipeline order is preserved.  Inter-section dependencies (e.g.
##' Pi_mean_4fold pre-load in Section 5.5, preferred_codons from Section 8 used
##' by Sections 9, 11, 12, 14, 16) are unchanged.
##'
##' ____________________________________________________________________________

## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
## SETUP — Working directory, libraries, helper functions, reference tables
##   Loads all source files in ./src and the comparative-plant codon table.
## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

## *****************************************************************************
## 1) Set work directory ----
## _____________________________________________________________________________

setwd(".")

## *****************************************************************************
## 2) Load required libraries and set up environment ----
## _____________________________________________________________________________

# Source the set_environment function first
source("./src/set_environment.R")

## Packages the pipeline calls, attached in the order the former list used, so
## that any name two of them export resolves to the same function as before.
## Trimmed 2026-11-26 from 54 entries: the code reached from these stages never
## calls GenomicFeatures, rtracklayer, txdbmaker, Rsamtools, cubar, kohonen,
## ggseqlogo, caret, nnet, VGAM, DescTools, ape, mclust, coda, admisc, abind,
## factoextra, ggnewscale, broom, furrr, rcompanion, FSA, nortest, betareg or
## tidyverse (checked against every unqualified call in the reached src/
## functions and the stage files). Of those, only VGAM and lubridate (through
## tidyverse) masked names that are called (AIC, predict, residuals, summary,
## coef; intersect, setdiff), and their versions dispatch to the stats/base
## methods for the objects used here.
required_libraries <- c('data.table', 'Biostrings', 'assertthat', 'stringi',
                        'foreach', 'doParallel', 'doFuture', 'ggplot2', 'grid',
                        'gridExtra', 'FactoMineR', 'dplyr', 'tidyr',
                        'ggpointdensity', 'mgcv', 'viridis', 'purrr', 'scales',
                        'corrr', 'patchwork', 'gprofiler2', 'reshape2', 'gsl',
                        'matrixStats', 'ggpubr', 'boot', 'gratia',
                        'marginaleffects')
## Called only as pkg::fun, so they must be installed but need not be attached.
namespace_only <- c('dunn.test', 'parallelly', 'future', 'future.apply',
                    'RColorBrewer', 'tidyselect', 'tibble')
missing_ns <- namespace_only[!vapply(namespace_only, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_ns)) stop("Required packages not installed: ", paste(missing_ns, collapse = ", "))
rm(missing_ns)

## The src/ files the stages use (everything reachable from them; 2026-11-26).
## Sourcing all 76 files, as before, also loaded four functions defined twice
## (calculate_cdc_all, get_codon_supply_map, calc_gamma_wrapper,
## create_size_bin), resolved silently by file order; the copies kept here are
## the ones that won under that order.
pipeline_src_files <- c(
  "analyze_nonlinearity.R", "calculate_cai.R", "calculate_enc.R",
  "calculate_gc_content.R", "calculate_overall_PSPM.R", "calculate_rf.R",
  "calculate_rscu.R", "check_aa_trna_supply.R", "check_canonical_start.R",
  "check_cds.R", "codon_deviation_coefficient_analysis.R", "codon_quant.R",
  "codons_counter.R", "cohens_d_calc.R", "CUB_g_test.R", "cub_summary.R",
  "derivation_gamma_from_polymorphism.R", "detect_preferred_codons.R",
  "divergence_controls.R", "enhanced_biplot.R", "expression_profiles.R", "GAM_wrappers.R",
  "gene_name_extractor.R", "integrate_intronic_polymorphism.R",
  "intronic_controls.R", "median_cl_boot.R", "merge_2_and_4_to_6_fold.R",
  "neutrality_analysis.R", "partition_polymorphism_by_preference.R", "PSPM.R",
  "preferred_frequency.R", "preferred_from_introns.R", "recombination_expression_control.R",
  "selection_vs_mutation.R", "sfs_by_preference_class.R", "sfs_joint_model.R",
  "sfs_kind_of_change.R", "splitInPartsAux.R",
  "theme_custom.R", "tRNA_codon_correlation.R", "trna_supply_validation.R",
  "visualize_codon_usage.R", "wright_msd_framework.R")

## Cores: the allocation, not the node. parallel::detectCores() returns every
## core of a cluster node whatever SLURM granted, which oversubscribed shared
## nodes; parallelly::availableCores() honours SLURM_CPUS_PER_TASK.
pipeline_n_cores <- max(1L, parallelly::availableCores(omit = 1L))

set_environment(required_pckgs = required_libraries, personal_seed = 1998, 
                parallel_backend = T, n_cores = pipeline_n_cores,
                src_files = pipeline_src_files)

## Every input the stages read, checked before anything runs: in strict mode a
## missing file stops the run here, in seconds, instead of at the stage that
## needs it, hours in. (file, what makes it, stage)
pipeline_inputs <- read.table(header = TRUE, sep = "|", strip.white = TRUE, stringsAsFactors = FALSE, text = "
file | made_by | stage
data/plant_preferred_codons.txt | literature table | 00, 09
data/Mguttatusvar_IM767_887_v2.1.cds_primaryTranscriptOnlyClean.fa | Phytozome CDS | 01
data/compiled_expression_IM767.txt | expression compilation | 01
data/expression_libraries.tsv | make_expression_input_tables.R | 01
data/expression_transcript_length.tsv | make_expression_input_tables.R | 01
data/all_chromosomes.bygene.pi.txt | calculate_pi.py | 03
data/CAI_Reference_Set_Mguttatus.txt | reference genes | 04
data/Mguttatusvar_IM767_887_v2.0_tRNA_filtered.txt | tRNAscan | 05, 10
data/sfs_introns_G.csv | Bash_scripts/run_sfs_introns.sh | 06
data/sfs_introns_C.csv | Bash_scripts/run_sfs_introns.sh | 06
data/pi_operational.csv | two-allele pi | 06
data/Mguttatusvar_IM767_887_v2.1.annotation_info.txt | Phytozome | 07, 15
data/Lovell_et_al_2025_IM767_recombination_map_Appendix_S6.csv | Lovell et al. 2025 | 11
data/all_chromosomes.codon_frequencies.txt | 187-line codon counts | 12-16
data/intron_2_allele.csv | run_intronic_twostate.sh (all-sites VCF) | 06, 13-15
data/intron_sfs_by_gene.csv | run_intronic_twostate.sh | 13
data/Mguttatusvar_IM767_887_v2.1.gene.gff3 | Phytozome | 13
data/Mguttatusvar_IM767_887_v2.0.fa | Phytozome | 13, 19
data/all_chromosomes.pi_per_gene_feature.txt | calculate_pi_by_feature.py | 13
data/divergence/fourfold_sites.tsv.gz | run_divergence_by_gene.sh | 14-15
data/divergence/intron_divergence_by_gene.tsv | run_divergence_by_gene.sh | 14
data/divergence/zerofold_divergence_by_gene.tsv | run_divergence_by_gene.sh | 14
data/divergence/zerofold_sites.tsv.gz | run_divergence_by_gene.sh | 14
data/divergence/summary_by_chrom.tsv | run_divergence_by_gene.sh | 14
data/intron_2_allele_JUNG1.csv | run_intronic_twostate.sh with OUTGROUPS | 14-15
data/intron_2_allele_KONZA.csv | run_intronic_twostate.sh with OUTGROUPS | 14-15
data/intron_polarized_sfs.csv | run_intronic_twostate.sh with OUTGROUPS (2026-11-26+) | 15, 18
data/context/intron_polarized_sfs.csv | submit_kind_of_change.sh (2026-12-24+) | 19
data/all_chromosomes.pi_by_compartment.txt | calculate_pi_by_feature.py | 17
")
pipeline_inputs$present <- file.exists(pipeline_inputs$file)
for (i in seq_len(nrow(pipeline_inputs)))
  cat(sprintf("[inputs] %-7s %-66s stage %s\n", if (pipeline_inputs$present[i]) "ok" else "MISSING",
              pipeline_inputs$file[i], pipeline_inputs$stage[i]))
cub_require(all(pipeline_inputs$present),
            paste0("missing inputs: ", paste(sprintf("%s (%s)", pipeline_inputs$file[!pipeline_inputs$present],
                                                     pipeline_inputs$made_by[!pipeline_inputs$present]),
                                             collapse = "; ")))

# 1.1) Definition of globals ----
# Look-up table

genetic_code_dna_long <- c(
  "TTT"="Phe", "TTC"="Phe", "TTA"="Leu_2", "TTG"="Leu_2",
  "TCT"="Ser_4", "TCC"="Ser_4", "TCA"="Ser_4", "TCG"="Ser_4",
  "TAT"="Tyr", "TAC"="Tyr", "TAA"="STOP", "TAG"="STOP",
  "TGT"="Cys", "TGC"="Cys", "TGA"="STOP", "TGG"="Trp",
  "CTT"="Leu_4", "CTC"="Leu_4", "CTA"="Leu_4", "CTG"="Leu_4",
  "CCT"="Pro", "CCC"="Pro", "CCA"="Pro", "CCG"="Pro",
  "CAT"="His", "CAC"="His", "CAA"="Gln", "CAG"="Gln",
  "CGT"="Arg_4", "CGC"="Arg_4", "CGA"="Arg_4", "CGG"="Arg_4",
  "ATT"="Ile", "ATC"="Ile", "ATA"="Ile", "ATG"="Met",
  "ACT"="Thr", "ACC"="Thr", "ACA"="Thr", "ACG"="Thr",
  "AAT"="Asn", "AAC"="Asn", "AAA"="Lys", "AAG"="Lys",
  "AGT"="Ser_2", "AGC"="Ser_2", "AGA"="Arg_2", "AGG"="Arg_2",
  "GTT"="Val", "GTC"="Val", "GTA"="Val", "GTG"="Val",
  "GCT"="Ala", "GCC"="Ala", "GCA"="Ala", "GCG"="Ala",
  "GAT"="Asp", "GAC"="Asp", "GAA"="Glu", "GAG"="Glu",
  "GGT"="Gly", "GGC"="Gly", "GGA"="Gly", "GGG"="Gly"
)

# Define amino acid chemistry groups
aa_chemistry <- list(
  "Nonpolar_Aliphatic" = c("Ala", "Gly", "Ile", "Leu_2", "Leu_4", "Met", 
                           "Pro", "Val"),
  "Aromatic" = c("Phe", "Trp", "Tyr"),
  "Polar_Uncharged" = c("Asn", "Cys", "Gln", "Ser_2", "Ser_4", "Thr"),
  "Positively_Charged" = c("Arg_2", "Arg_4", "His", "Lys"),
  "Negatively_Charged" = c("Asp", "Glu")
)

aa_chemistry_df <- as.data.frame(stack(aa_chemistry))
colnames(aa_chemistry_df) <- c('AA', 'class')

# Preferred codons in three additional model plants

model_plants_PC <- read.table(file = "data/plant_preferred_codons.txt", 
                              header = T, sep = ',')

