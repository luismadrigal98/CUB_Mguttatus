## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
## RESULTS 3 — Codon Adaptation Index (CAI) discriminates highly expressed genes
##   Produces:
##     supporting data — CAI by expression group
## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

## 7) Calculate Codon Adaptation Index (CAI) ----
## _____________________________________________________________________________

# Define reference set: Genes which are constitutively highly expressed
# Example: Elongation factors
reference_genes <- read.table(file = 'data/CAI_Reference_Set_Mguttatus.txt')[, 1]

message(sprintf("Using %d highly expressed genes as reference set with relevant functional annotations\n", 
            length(reference_genes)))

# Calculate CAI for all genes
cai_results <- calculate_cai(
  codon_counts = codon_usage,
  reference_genes = reference_genes,
  genetic_code = genetic_code_dna_long
)

# Extract CAI values and merge with expression data
cai_values <- cai_results$cai_values
w_table <- cai_results$w_table

# Merge CAI with expression and integrated data
n_pre_cai_join <- nrow(integrated_data)
integrated_data <- integrated_data |>
  left_join(cai_values, by = "Gene_name")
cat(sprintf("integrated_data: %d -> %d genes after left_join(cai_values) (CAI NA: %d)\n",
            n_pre_cai_join, nrow(integrated_data),
            sum(is.na(integrated_data$CAI))))
rm(n_pre_cai_join)

# CAI by Expression_Group: summary, Kruskal-Wallis test, Cohen's d, boxplot ----
cai_by_group <- integrated_data |>
  dplyr::group_by(Expression_Group) |>
  dplyr::summarise(
    n = dplyr::n(),
    mean_CAI = mean(CAI, na.rm = TRUE),
    median_CAI = median(CAI, na.rm = TRUE),
    sd_CAI = sd(CAI, na.rm = TRUE),
    mean_ENC = mean(ENC, na.rm = TRUE),
    .groups = "drop"
  )
print(cai_by_group)

kw_test <- kruskal.test(CAI ~ Expression_Group, data = integrated_data)
print(kw_test)

top_cai <- integrated_data |> dplyr::filter(Expression_Group == "Top 5%") |> pull(CAI)
middle_cai <- integrated_data |> dplyr::filter(Expression_Group == "Middle 90%") |> pull(CAI)
bottom_cai <- integrated_data |> dplyr::filter(Expression_Group == "Bottom 5%") |> pull(CAI)

if (length(top_cai) > 0 && length(middle_cai) > 0) {
  cat(sprintf("CAI Top 5%% vs Middle 90%%: d = %.3f\n", cohens_d_calc(top_cai, middle_cai)))
}
if (length(top_cai) > 0 && length(bottom_cai) > 0) {
  cat(sprintf("CAI Top 5%% vs Bottom 5%%: d = %.3f\n", cohens_d_calc(top_cai, bottom_cai)))
}
if (length(middle_cai) > 0 && length(bottom_cai) > 0) {
  cat(sprintf("CAI Middle 90%% vs Bottom 5%%: d = %.3f\n", cohens_d_calc(middle_cai, bottom_cai)))
}

p_cai_boxplot <- ggplot(integrated_data,
                        aes(x = Expression_Group, y = CAI, fill = Expression_Group)) +
  geom_violin(alpha = 0.3) +
  geom_boxplot(outlier.alpha = 0.3) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 3, fill = "white") +
  scale_fill_manual(values = c("Top 5%" = "#E41A1C",
                               "Bottom 5%" = "#377EB8",
                               "Middle 90%" = "#999999")) +
  labs(y = "CAI (Codon Adaptation Index)",
       x = "Expression Group") +
  theme_custom() +
  theme(legend.position = "none")
ggsave("./results/CAI_by_expression_group.pdf", p_cai_boxplot, width = 8, height = 6)

plot_data_cai <- integrated_data |>
  dplyr::mutate(Exp_Group = factor(Expression_Group,
                                   levels = c("Bottom 5%", "Middle 90%", "Top 5%"))) |>
  dplyr::filter(!is.na(Exp_Group))

p_cai_median <- ggplot(plot_data_cai, aes(x = Exp_Group, y = CAI)) +
  stat_summary(fun.data = median_cl_boot,
               geom = "errorbar", width = 0.15, linewidth = 0.8, color = "black") +
  stat_summary(fun = median, geom = "point", size = 4, aes(color = Exp_Group)) +
  scale_color_manual(values = c("Bottom 5%" = "#377EB8",
                                "Middle 90%" = "#999999",
                                "Top 5%" = "#E41A1C")) +
  labs(y = "CAI (Codon Adaptation Index)", x = NULL) +
  theme_custom() +
  theme(legend.position = "none",
        axis.text.x = element_text(size = 11, face = "bold", color = "black"),
        panel.grid.major.x = element_blank())
ggsave("./results/CAI_by_expression_group_Median_CI.pdf", p_cai_median,
       width = 4, height = 3.5)

# Memory cleanup: Section 7 CAI intermediates ---
# Keeping: cai_results, w_table, cai_by_group, kw_test
rm(p_cai_boxplot, p_cai_median, plot_data_cai,
   top_cai, middle_cai, bottom_cai, reference_genes)
gc()

