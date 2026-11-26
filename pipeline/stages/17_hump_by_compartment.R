## NOTE (2026-11-26): this test compares GC-segregating with AT-only 4-fold sites, each
## minus the introns, over 14 chromosomes. Those site classes differ in neutral diversity
## whatever selection does (their mutational input differs), so a positive difference
## does not isolate selection. Stage 15 (b), diversity_hump_check(), is the corrected test:
## with gene-specific mutation bias the effect of selection on 4-fold diversity cannot be
## separated from the yardstick used. Kept so the old numbers can be reproduced.

## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
## RESULTS 9 — Diversity hump: GC-segregating sites carry excess heterozygosity
##   Produces:
##     Excess heterozygosity at GC-segregating 4-fold sites
##                vs matched intronic controls (`Hump_Hypothesis_Confirmation.pdf`)
##     Cited values:  Paired t-test t₁₃ = 39.76, P < 2.9 × 10⁻¹⁵
##                     Mean Δπ ≈ 0.0107 (≈1% extra heterozygosity at GC sites)
## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

## *****************************************************************************
## 14) Diversity across different genomic compartment ----
## _____________________________________________________________________________

pi_compartment <- read.table(file = "./data/all_chromosomes.pi_by_compartment.txt",
                             header = T)

cat(sprintf("\n=== Section 14: Diversity across genomic compartments | pi_compartment N = %d rows (compartments x nucleotide categories; not gene-keyed) ===\n",
            nrow(pi_compartment)))

# HUMP EFFECT TEST ----
# 1. Aggregate Data by "Selection Potential"
# We group C, G, and CG as "GC_Segregating" (Where selection acts)
# We keep AT as "AT_Only" (Where selection is absent/invisible)
# IMPORTANT: exclude Nuc_Category == "all" to avoid double-counting
# (the "all" row is the total that already contains C+G+AT+CG)

hump_test_data <- pi_compartment |>
  dplyr::filter(Compartment %in% c("nonfirst_exon_4fold", "intron"),
                Nuc_Category != "all") |>
  dplyr::mutate(Site_Type = ifelse(Nuc_Category == "AT", "AT_Only", "GC_Segregating")) |>
  dplyr::group_by(Compartment, Site_Type) |>
  summarise(
    Total_Pi = sum(Pi_sum),
    Total_Sites = sum(Sites),
    Weighted_Pi = Total_Pi / Total_Sites,
    .groups = "drop"
  )

print(hump_test_data)

ggplot(hump_test_data, aes(x = Compartment, y = Weighted_Pi, fill = Site_Type)) +
  geom_col(position = "dodge") +
  labs(y = "Weighted Nucleotide Diversity (Pi)",
       x = "Genomic Compartment") +
  scale_fill_manual(values = c("AT_Only" = "gray70", "GC_Segregating" = "firebrick")) +
  theme_custom()

ggsave("./results/diversity_hump_test_by_compartment.pdf", width = 7, height = 5)

# 2) Formal testing

# Build per-chromosome data for proper mean ± CI visualization
hump_per_chrom <- pi_compartment |>
  dplyr::filter(Compartment %in% c("nonfirst_exon_4fold", "intron"),
                Nuc_Category != "all") |>
  dplyr::mutate(Site_Type = ifelse(Nuc_Category == "AT", "AT_Only", "GC_Segregating")) |>
  dplyr::group_by(Chromosome, Compartment, Site_Type) |>
  dplyr::summarize(
    Pi_weighted = sum(Pi_sum) / sum(Sites),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    Compartment_label = factor(
      ifelse(Compartment == "intron", "Intron", "Exon (4-fold)"),
      levels = c("Intron", "Exon (4-fold)")
    )
  )

# Summary: mean ± 95% CI across chromosomes
hump_summary <- hump_per_chrom |>
  dplyr::group_by(Compartment_label, Site_Type) |>
  dplyr::summarize(
    Mean_Pi = mean(Pi_weighted),
    SD_Pi = sd(Pi_weighted),
    n = dplyr::n(),
    SE_Pi = SD_Pi / sqrt(n),
    CI_lo = Mean_Pi - qt(0.975, n - 1) * SE_Pi,
    CI_hi = Mean_Pi + qt(0.975, n - 1) * SE_Pi,
    .groups = "drop"
  )

# Plot: Mean ± 95% CI with individual chromosome points and connecting lines
p_hump <- ggplot(hump_summary,
                 aes(x = Compartment_label, y = Mean_Pi,
                     color = Site_Type, group = Site_Type)) +
  # Connecting lines between compartments
  geom_line(linewidth = 1.2) +
  # 95% CI error bars
  geom_errorbar(aes(ymin = CI_lo, ymax = CI_hi),
                width = 0.08, linewidth = 0.8) +
  # Mean points (larger, filled)
  geom_point(size = 4) +
  # Individual chromosome values (smaller, semi-transparent)
  geom_point(data = hump_per_chrom,
             aes(x = Compartment_label, y = Pi_weighted,
                 color = Site_Type, group = Site_Type),
             position = position_dodge(width = 0.15),
             size = 1.5, alpha = 0.4, shape = 16) +
  # Formatting
  scale_color_manual(
    values = c("AT_Only" = "#999999", "GC_Segregating" = "#C0392B"),
    labels = c("AT_Only" = "AT-only sites",
               "GC_Segregating" = "GC-segregating sites (C + G + CG)")
  ) +
  labs(
    y = expression("Per-site Nucleotide Diversity (" * pi * ")"),
    x = NULL,
    color = NULL
  ) +
  theme_custom() +
  theme(axis.text.x = element_text(size = 12, face = "bold"),
        legend.position = "top",
        legend.text = element_text(size = 10))

ggsave("./results/Hump_Hypothesis_Confirmation.pdf", p_hump, width = 8, height = 6)

# Statistical test

# 1. Prepare Data with Aggregation step
# IMPORTANT: exclude Nuc_Category == "all" before grouping to avoid
# contaminating GC_Segregating with the total row (which already includes AT)
paired_test_data <- pi_compartment |>
  dplyr::filter(Compartment %in% c("nonfirst_exon_4fold", "intron"),
                Nuc_Category != "all") |>
  
  # Create the new categories (now "all" is excluded, so only C/G/CG -> GC_Segregating)
  dplyr::mutate(Site_Type = ifelse(Nuc_Category == "AT", "AT_Only", "GC_Segregating")) |>
  
  # Aggregate the multiple GC rows (C, G, CG) into one value per Chromosome
  dplyr::group_by(Chromosome, Compartment, Site_Type) |>
  dplyr::summarise(
    # Recalculate weighted mean: Sum of Pi / Sum of Sites
    Pi_mean = sum(Pi_sum) / sum(Sites), 
    .groups = "drop"
  ) |>
  
  # Now pivot (guaranteed to be unique now)
  tidyr::pivot_wider(names_from = Compartment, values_from = Pi_mean) |>
  
  # Calculate the boost
  dplyr::mutate(Diversity_Boost = nonfirst_exon_4fold - intron) |>
  stats::na.omit()

# 2. Run the Paired T-test
# Compare if the boost in GC sites is larger than the boost in AT sites
boost_comparison <- paired_test_data |>
  dplyr::select(Chromosome, Site_Type, Diversity_Boost) |>
  tidyr::pivot_wider(names_from = Site_Type, values_from = Diversity_Boost)

t_test_result <- stats::t.test(boost_comparison$GC_Segregating, 
                               boost_comparison$AT_Only, 
                               paired = TRUE, 
                               alternative = "greater")

print("=== Paired Test: Does Selection Boost GC Diversity More than AT? ===")
print(t_test_result)

# Memory cleanup: Section 14 plot objects and raw data ---
# Keeping: t_test_result, boost_comparison, hump_test_data
rm(pi_compartment, hump_per_chrom, hump_summary, p_hump,
   paired_test_data)
gc()
