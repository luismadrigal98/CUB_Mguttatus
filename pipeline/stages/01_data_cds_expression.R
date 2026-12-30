## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
## DATA — Coding sequences (CDS) and multi-tissue gene expression
##   Builds `trans` (DNAStringSet of primary-transcript CDS), `codon_usage`,
##   and the multi-tissue expression matrix `exp_complete` (Mean_Log10_Exp,
##   Max_Log10_Exp, Exp_breadth), with the expression windows of stages 11-15.
##   All downstream sections depend on these objects.
## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

## *****************************************************************************
# 3) Load the data ----
## _____________________________________________________________________________

# 3.1) Analysis from transcript ----

trans <- Biostrings::readDNAStringSet(filepath = "./data/Mguttatusvar_IM767_887_v2.1.cds_primaryTranscriptOnlyClean.fa", 
                                      format = 'fasta')

trans <- trans[check_canonical_start(trans)] |> check_cds()

codon_usage <- codon_quant(trans, codons = names(genetic_code_dna_long), 
                           parallel = T)

# Loading expression data (multi-source) ----
#
# CPM per library (Salmon on the IM62 v3 transcripts, names translated to IM767),
# the library table (line, tissue, platform) and the transcript lengths; the last two
# come from miscellanea_code/make_expression_input_tables.R, which also checks the
# matrix against the Salmon files. The matrix itself stays in CPM: AnaCoDa reads it.

expression_cpm <- read.table(file = "./data/compiled_expression_IM767.txt", 
                             header = TRUE, sep = '\t', check.names = FALSE) |>
  dplyr::distinct(Remapped_Gene, .keep_all = TRUE)
expression_libraries <- read.delim("./data/expression_libraries.tsv")
expression_length <- read.delim("./data/expression_transcript_length.tsv")

numeric_data <- as.matrix(expression_cpm[, -1])
rownames(numeric_data) <- expression_cpm$Remapped_Gene

# Mean_Log10_Exp: mean over the 8 tissues; Max_Log10_Exp: highest tissue mean (both
# log10(FPKM + 1), 19 Illumina libraries); Exp_breadth: tissues above 1 CPM (0 to 8).
# See src/expression_profiles.R for why.

expression_summary <- summarize_expression(
  numeric_data, expression_libraries,
  stats::setNames(expression_length$length_nt, expression_length$Gene_name))
exp_complete <- dplyr::left_join(dplyr::rename(expression_cpm, Gene_name = Remapped_Gene),
                                 expression_summary, by = "Gene_name")
N_TISSUES <- ncol(attr(expression_summary, "tissue_log10_fpkm"))

# Geometric mean, back on the FPKM scale
exp_complete$Geom_Mean_FPKM <- 10^(exp_complete$Mean_Log10_Exp) - 1

# Check the result
head(exp_complete[, c("Gene_name", "Mean_Log10_Exp", "Max_Log10_Exp", 
                      "Geom_Mean_FPKM", "Exp_breadth")])
cat(sprintf("[expression] %d %s libraries of %d, %d tissues; %d genes, %d expressed in every tissue, %d in none\n",
            sum(expression_libraries$platform == "Illumina"), "Illumina", nrow(expression_libraries), N_TISSUES,
            nrow(exp_complete), sum(exp_complete$Exp_breadth == N_TISSUES), sum(exp_complete$Exp_breadth == 0)))

# Expression windows of stages 11-15, in 0.2-wide categories of Mean_Log10_Exp ----
#
# Moved from the CPM scale (1.2 | 1.4-2.0 | 1.8-2.2 | 2.2 | 2.4) on 2026-12-30 by the
# share of genes above each limit, before any curve was drawn on the new scale
# (22,357 genes: elite 316 -> 307, crossover 726 -> 623, bulk 68.8% -> 69.3%).
# Defined here, next to the measure, so that both come from the same run: a stage
# resumed from a checkpoint of the CPM runs stops instead of mixing the two scales.
#   BULK_MAX   last category of the drift-dominated bulk
#   TROUGH     falling C content before the crossover
#   DIP        the stretch whose diversity deficit the Results quote; shares its top
#              category with the post-crossover region
#   CROSSOVER  first category where preferred/unpreferred polymorphism is ahead
#   ELITE_MIN  first category above the crossover

PARTITION_BULK_MAX  <- 1.0
PARTITION_TROUGH    <- c(1.2, 1.8)
PARTITION_DIP       <- c(1.6, 2.0)
PARTITION_CROSSOVER <- 2.0
PARTITION_ELITE_MIN <- 2.2
{
  cat01 <- round(round(exp_complete$Mean_Log10_Exp / 0.2) * 0.2, 1)
  cat(sprintf("[expression] windows: bulk <= %.1f (%d genes), crossover >= %.1f (%d genes), elite >= %.1f (%d genes)\n",
              PARTITION_BULK_MAX, sum(cat01 <= PARTITION_BULK_MAX), PARTITION_CROSSOVER, sum(cat01 >= PARTITION_CROSSOVER),
              PARTITION_ELITE_MIN, sum(cat01 >= PARTITION_ELITE_MIN)))
  rm(cat01)
}

# Saving the data for future usage

write.csv(exp_complete, file = "./results/Expression_Profiles_Summary.csv", 
          row.names = FALSE)

# --- Memory cleanup: expression intermediates ---
rm(numeric_data, expression_cpm, expression_libraries, expression_length, expression_summary)
gc()

