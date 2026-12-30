# 12.2) Tracking frequency of preferred allele as a function of expression ----

cat(sprintf("\n=== Section 12.2: Preferred-allele frequency vs expression | integrated_data N = %d ===\n",
            nrow(integrated_data)))

# Per-gene preferred-codon frequency from the lines' codon counts, with this
# study's preferred codons (Section 8.2). Until 2026-11-26 this read
# data/all_chromosomes.codon_frequencies_preferred.txt (Feb 2026), built with
# AnaCoDa's codons (Val GTG; Arg AGG and Ser AGC applied to the four-fold CGN and
# TCN codons) and counting missing genotypes as non-preferred. See
# src/preferred_frequency.R; Supplementary Figure 3 is drawn from this column.
preferred_data <- preferred_frequency_by_gene(
  "data/all_chromosomes.codon_frequencies.txt", preferred_detection$preferred,
  genetic_code_dna_long, min_called = 50L)
cat(sprintf("[12.2] preferred-codon frequency: %d genes, median %d sites per gene; families: %s\n",
            nrow(preferred_data), as.integer(stats::median(preferred_data$n_sites)),
            paste(attr(preferred_data, "families")[, paste0(Family, "=", Preferred_Codon)], collapse = " ")))

# The old per-gene value, for the record of what changed.
old_pref_file <- "data/all_chromosomes.codon_frequencies_preferred.txt"
if (file.exists(old_pref_file)) {
  old_pref <- data.table::fread(old_pref_file, select = c("Gene", "Preferred_Freq"), showProgress = FALSE)[
    , .(Mean_preferred_freq_old = mean(Preferred_Freq)), by = Gene][, Gene_name := paste0("MgIM767.", Gene)]
  pref_cmp <- merge(data.table::as.data.table(preferred_data), old_pref[, .(Gene_name, Mean_preferred_freq_old)],
                    by = "Gene_name")
  data.table::fwrite(pref_cmp, "./results/preferred_frequency_new_vs_AnaCoDa_file.csv")
  cat(sprintf("[12.2] new vs the AnaCoDa-era file: %d genes, Spearman rho = %.3f, mean %.3f vs %.3f\n",
              nrow(pref_cmp), stats::cor(pref_cmp$Mean_preferred_freq, pref_cmp$Mean_preferred_freq_old,
                                         method = "spearman"),
              mean(pref_cmp$Mean_preferred_freq), mean(pref_cmp$Mean_preferred_freq_old)))
  rm(old_pref, pref_cmp)
}
rm(old_pref_file)

integrated_data <- integrated_data |>
  left_join(preferred_data |> dplyr::select(Gene_name, Mean_preferred_freq), by = "Gene_name") |>
  na.exclude()

# Memory cleanup: preferred frequency data (now joined into integrated_data) ---
rm(preferred_data)

# GAM wrappers

predictors_p <- c("Max_Log10_Exp", "Exp_breadth", "Total_Codons")

preferred_nonlinearity_results <- analyze_nonlinearity_suite(
  resp = "Mean_preferred_freq",
  predictors = predictors_p,
  data = integrated_data |> dplyr::filter(Exp_breadth > 0,                                           Pi_mean_4fold > 0),
  family = betar(link = "logit")
)

preferred_models <- fit_codon_gam_suite(
  data = integrated_data |> dplyr::filter(Exp_breadth > 0,                                           Pi_mean_4fold > 0),
  model_list = alist(
    Null        = ~ 1,
    Additive    = ~ s(Max_Log10_Exp) + s(Exp_breadth, k = N_TISSUES) + s(Total_Codons),
    Interaction = ~ te(Max_Log10_Exp, Exp_breadth) + s(Total_Codons),
    Complex     = ~ te(Max_Log10_Exp, Exp_breadth, Total_Codons)
  ),
  response_var = "Mean_preferred_freq",
  family = betar(link = "logit") 
)

preferred_selection <- get_model_selection_stats(preferred_models)
preferred_selection_winner <- preferred_selection |> 
  dplyr::filter(AIC == min(AIC))

run_posteriori_gam_analysis(model = preferred_models[["Complex"]], 
                            data = integrated_data |> 
                              dplyr::filter(Exp_breadth > 0,                                           Pi_mean_4fold > 0),
                            focal_pred = "Max_Log10_Exp", 
                            interact_pred = "Exp_breadth",
                            interact_levels = c(1, N_TISSUES / 2, N_TISSUES),
                            third_pred = NULL,
                            response_name = "Mean_preferred_freq",
                            prefix = "Preferred")

summary(preferred_models[["Complex"]])

# Assessing significance of expression over the detrended residuals

confounder_model_gam <- gam(Mean_preferred_freq ~ s(CDS_length_nt),
                            data = integrated_data,
                            family = betar(link = "logit"))

integrated_data$Mean_preferred_freq_detrended <- residuals(confounder_model_gam, 
                                           type = "response")

cat("\n=== Kruskal-Wallis Test: Frequency of preferred codons across Groups ===\n")

kw_preferred_freq <- kruskal.test(Mean_preferred_freq_detrended ~ Expression_Group, 
                                  data = integrated_data)

# Plotting and assessing significance using Dunn

print(kw_preferred_freq)
if (kw_preferred_freq$p.value < 0.05) {
  cat("\nSignificant difference detected! Performing post-hoc pairwise comparisons...\n")
  cat("\n=== Dunn's Test: Pairwise Comparisons with FDR Correction ===\n")
  
  # Perform Dunn's test with FDR correction
  dunn_result_detrended <- dunn.test::dunn.test(
    x = integrated_data$Mean_preferred_freq_detrended,
    g = integrated_data$Expression_Group,
    method = "bh",
    kw = TRUE,
    label = TRUE,
    wrap = FALSE,
    table = TRUE,
    list = FALSE,
    altp = TRUE
  )
} else {
  cat("\nNo significant difference among groups (p >= 0.05)\n")
  cat("Post-hoc tests not necessary.\n")
}

# Extract groups for effect size calculations
top5_preferred <- integrated_data |>
  dplyr::filter(Expression_Group == "Top 5%") |>
  dplyr::pull(Mean_preferred_freq_detrended)

middle_preferred <- integrated_data |>
  dplyr::filter(Expression_Group == "Middle 90%") |>
  dplyr::pull(Mean_preferred_freq_detrended)

bottom5_preferred <- integrated_data |>
  dplyr::filter(Expression_Group == "Bottom 5%") |>
  dplyr::pull(Mean_preferred_freq_detrended)

# Calculate effect sizes
if (length(top5_preferred) > 0 && length(middle_preferred) > 0) {
  d_top_middle_preferred <- cohens_d_calc(top5_preferred, middle_preferred)
  cat(sprintf("Top 5%% vs Middle 90%%: d = %.3f\n", d_top_middle_preferred))
}

if (length(top5_preferred) > 0 && length(bottom5_preferred) > 0) {
  d_top_bottom_preferred <- cohens_d_calc(top5_preferred, bottom5_preferred)
  cat(sprintf("Top 5%% vs Bottom 5%%: d = %.3f\n", d_top_bottom_preferred))
}

if (length(middle_preferred) > 0 && length(bottom5_preferred) > 0) {
  d_middle_bottom_preferred <- cohens_d_calc(middle_preferred, bottom5_preferred)
  cat(sprintf("Middle 90%% vs Bottom 5%%: d = %.3f\n", d_middle_bottom_preferred))
}

# Median and CI

plot_data_pref <- integrated_data |>
  dplyr::mutate(Exp_Group = factor(Expression_Group, 
                                   levels = c("Bottom 5%", "Middle 90%", "Top 5%"))) |>
  dplyr::filter(!is.na(Exp_Group))

p_preferred_median <- ggplot(plot_data_pref, aes(x = Exp_Group, y = Mean_preferred_freq_detrended)) +
  
  # A. Median and 95% Bootstrap CI
  stat_summary(fun.data = median_cl_boot, 
               geom = "errorbar", width = 0.15, size = 0.8, color = "black") +
  stat_summary(fun = median, geom = "point", size = 4, aes(color = Exp_Group)) +
  
  # B. Formatting
  scale_color_manual(values = c("Bottom 5%" = "#377EB8", 
                                "Middle 90%" = "#999999", 
                                "Top 5%" = "#E41A1C")) +
  
  labs(y = "Median Frequency of Preferred Codons (length corrected)",
       x = NULL) + # Remove X label as groups are self-explanatory
  
  theme_custom() +
  theme(legend.position = "none",
        axis.text.x = element_text(size = 11, face = "bold", color = "black"),
        panel.grid.major.x = element_blank())

# Save
ggsave("./results/Frequency_preferred_by_expression_group_Median_CI.pdf", 
       p_preferred_median, width = 5, height = 6)

# Execute for 16% model
p_surface_pref <- plot_selection_surface(
  model = preferred_models[["Complex"]], 
  data = integrated_data |> dplyr::filter(Exp_breadth > 0,                                           Pi_mean_4fold > 0),
  response_name = "Mean_preferred_freq"
)

# 12.3) Contour plot: preferred codon frequency ~ expression x gene length ----
# Shows joint effect of expression and gene length on the frequency of
# ROC-preferred codons across ALL amino acid families (not only 4-fold).
# Mean_preferred_freq is the per-gene average across all codon positions.
# Also produces separate contour surfaces for C-ending and G-ending
# preferred codons, which reduces noise from mixing two distinct nucleotide
# biases that selection must act against.

cat(sprintf("\n=== Section 12.3: Contour, preferred codon freq ~ Expression x Length | integrated_data N = %d (with Mean_preferred_freq: %d) ===\n",
            nrow(integrated_data),
            sum(!is.na(integrated_data$Mean_preferred_freq))))

# --- 12.4a: Overall (all preferred codons pooled) ---

contour_data <- integrated_data |>
  dplyr::filter(!is.na(Mean_preferred_freq),
                !is.na(Max_Log10_Exp),
                Total_Codons > 0) |>
  dplyr::mutate(log10_length = log10(Total_Codons))
cat(sprintf("contour_data: integrated_data %d -> %d genes after NA filter on (Mean_preferred_freq, Max_Log10_Exp, Total_Codons > 0)\n",
            nrow(integrated_data), nrow(contour_data)))

contour_gam <- mgcv::gam(
  Mean_preferred_freq ~ te(Max_Log10_Exp, Exp_breadth, log10_length, k = c(10, 10)),
  data = contour_data,
  family = betar(link = "logit")
)
cat("GAM surface R-sq(adj) [all preferred]: ", summary(contour_gam)$r.sq, "\n")

pred_grid_pref_broad <- expand.grid(
  Max_Log10_Exp = seq(min(contour_data$Max_Log10_Exp, na.rm = TRUE),
                      max(contour_data$Max_Log10_Exp, na.rm = TRUE),
                      length.out = 200),
  log10_length  = seq(min(contour_data$log10_length, na.rm = TRUE),
                      max(contour_data$log10_length, na.rm = TRUE),
                      length.out = 200),
  Exp_breadth = N_TISSUES) # Holding breadth constant (expressed in every tissue)

pred_grid_pref_narrow <- expand.grid(
  Max_Log10_Exp = seq(min(contour_data$Max_Log10_Exp, na.rm = TRUE),
                      max(contour_data$Max_Log10_Exp, na.rm = TRUE),
                      length.out = 200),
  log10_length  = seq(min(contour_data$log10_length, na.rm = TRUE),
                      max(contour_data$log10_length, na.rm = TRUE),
                      length.out = 200),
  Exp_breadth = 1) # Holding breadth constant (expressed in one tissue)

# Shared (x, y) grid for plotting; the two predictions only differ in Exp_breadth
pred_grid_pref <- pred_grid_pref_broad[, c("Max_Log10_Exp", "log10_length")]
pred_grid_pref$Predicted_broad  <- predict(contour_gam, newdata = pred_grid_pref_broad,
                                           type = "response")
pred_grid_pref$Predicted_narrow <- predict(contour_gam, newdata = pred_grid_pref_narrow,
                                           type = "response")

# Broad
p_pref_contour <- ggplot(pred_grid_pref,
                         aes(x = Max_Log10_Exp, y = log10_length)) +
  geom_raster(aes(fill = Predicted_broad), interpolate = TRUE) +
  geom_contour(aes(z = Predicted_broad), colour = "grey30",
               linewidth = 0.4, bins = 12) +
  scale_fill_gradientn(
    colours = c("#08306B", "#2171B5", "#6BAED6", "#C6DBEF",
                "#FEE8C8", "#FDBB84", "#E34A33"),
    name = "Freq.\npreferred"
  ) +
  labs(
    x = expression(log[10](Max~Expression~FPKM)),
    y = expression(log[10](Gene~Length~"(codons)"))
  ) +
  theme_custom() +
  theme(legend.position = "right",
        panel.grid = element_blank())

ggsave("./results/Preferred_freq_contour_exp_x_length_broad.pdf",
       p_pref_contour, width = 9, height = 7)
cat("Saved: ./results/Preferred_freq_contour_exp_x_length_broad.pdf\n")

# Narrow

p_pref_contour <- ggplot(pred_grid_pref,
                         aes(x = Max_Log10_Exp, y = log10_length)) +
  geom_raster(aes(fill = Predicted_narrow), interpolate = TRUE) +
  geom_contour(aes(z = Predicted_narrow), colour = "grey30",
               linewidth = 0.4, bins = 12) +
  scale_fill_gradientn(
    colours = c("#08306B", "#2171B5", "#6BAED6", "#C6DBEF",
                "#FEE8C8", "#FDBB84", "#E34A33"),
    name = "Freq.\npreferred"
  ) +
  labs(
    x = expression(log[10](Max~Expression~FPKM)),
    y = expression(log[10](Gene~Length~"(codons)"))
  ) +
  theme_custom() +
  theme(legend.position = "right",
        panel.grid = element_blank())

ggsave("./results/Preferred_freq_contour_exp_x_length_narrow.pdf",
       p_pref_contour, width = 9, height = 7)
cat("Saved: ./results/Preferred_freq_contour_exp_x_length_narrow.pdf\n")

