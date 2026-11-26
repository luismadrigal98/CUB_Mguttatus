## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
## RESULTS 8 — Selection on codon usage elevates synonymous diversity
##   The McVean & Charlesworth expectation: where selection on codon usage is
##   effective it opposes mutation pressure at 4-fold sites, holding variants at
##   intermediate frequency and RAISING synonymous diversity rather than
##   depressing it.  This result never depended on position within genes.
##   Produces:
##     Synonymous & non-synonymous π vs expression rank
##                (`pi_4fold_by_expression_rank.pdf`)
##     Preferred codon frequency vs expression group
##                (`Frequency_preferred_by_expression_group_Median_CI.pdf`)
##     Preferred-codon-frequency landscape vs expression × gene length
##                (`Preferred_freq_contour_exp_x_length_broad.pdf`,
##                 `Preferred_freq_contour_exp_x_length_narrow.pdf`)
##
##   MOVED OUT: intron vs exon π by distance from gene
##   start) and the first-300 bp decomposition are within-gene positional
##   analyses and now live in paper2_linked_selection.R.
## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

## 12) Polymorphism data integration ----
## _____________________________________________________________________________
# By-gene polymorphism (Pi_mean_4fold etc.) was preloaded in Section 5.5 because
# Section 6 GAMs and Section 8.3.4 msd_data depend on those columns.

# Memory cleanup: polymorphism raw data (now joined into integrated_data) ---
rm(pi_data)

# Expression regions used throughout Section 12 (12.1b-bis, 12.1c, 12.1e-h).
# Defined here, before their first use: they used to sit in 12.1c, after
# 12.1b-bis had already read them, which only worked in an interactive session
# that still held them and failed on the first clean run (2026-11-14).
# The crossover sits at 2.2, so the elite region starts at the first category
# above it; the bulk is every category at or below the last one where the
# unpreferred/unpreferred class is still ahead.
PARTITION_BULK_MAX  <- 1.2
PARTITION_ELITE_MIN <- 2.4
PARTITION_CROSSOVER <- 2.2

# 12.1) Expression-ranked 4-fold π analysis (Kelly replication) ----
# Bin genes into groups of ~1000 ranked by Mean_Log10_Exp, calculate
# weighted mean 4-fold nucleotide diversity within each bin.

cat(sprintf("\n=== Section 12.1: Expression-ranked 4-fold pi | integrated_data N = %d (with Mean_Log10_Exp: %d, with Pi_sum_4fold: %d) ===\n",
            nrow(integrated_data),
            sum(!is.na(integrated_data$Mean_Log10_Exp)),
            sum(!is.na(integrated_data$Pi_sum_4fold))))

bin_size <- 1000

# Check if mutation-type columns are available (requires extended calculate_pi.py)
mutation_types <- c("AC", "AG", "AT", "CG", "CT", "GT")
has_mutation_types <- all(paste0("Pi_sum_4fold_", mutation_types) %in% 
                            names(integrated_data))

# Rank genes by Mean_Log10_Exp and create bins
pi_by_expression <- integrated_data |>
  dplyr::filter(!(Gene_name %in% selection_gene_set)) |>
  dplyr::arrange(Mean_Log10_Exp) |>
  dplyr::mutate(
    Rank = dplyr::row_number(),
    Exp_Bin = ceiling(Rank / bin_size)
  ) |>
  dplyr::group_by(Exp_Bin) |>
  dplyr::summarize(
    n_genes = n(),
    mean_expression = mean(Mean_Log10_Exp, na.rm = TRUE),
    # Weighted mean π at 4-fold sites: total π_sum / total sites
    total_pi_sum_4fold = sum(Pi_sum_4fold, na.rm = TRUE),
    total_sites_4fold = sum(Sites_4fold, na.rm = TRUE),
    weighted_pi_4fold = total_pi_sum_4fold / total_sites_4fold,
    # Also compute individual-gene SD for error bars
    sd_pi_4fold = sd(Pi_mean_4fold, na.rm = TRUE),
    se_pi_4fold = sd_pi_4fold / sqrt(n()),
    .groups = "drop"
  )

# Selection group lives in the bin immediately after the last expression bin,
# so the index stays correct under any upstream filter changes.
sel_bin_id <- max(pi_by_expression$Exp_Bin) + 1L

sel_cat <- integrated_data |>
  dplyr::filter(Gene_name %in% selection_gene_set) |>
  dplyr::summarize(
    Exp_Bin = sel_bin_id,
    n_genes = n(),
    mean_expression = mean(Mean_Log10_Exp, na.rm = TRUE),
    # Weighted mean π at 4-fold sites: total π_sum / total sites
    total_pi_sum_4fold = sum(Pi_sum_4fold, na.rm = TRUE),
    total_sites_4fold = sum(Sites_4fold, na.rm = TRUE),
    weighted_pi_4fold = total_pi_sum_4fold / total_sites_4fold,
    # Also compute individual-gene SD for error bars
    sd_pi_4fold = sd(Pi_mean_4fold, na.rm = TRUE),
    se_pi_4fold = sd_pi_4fold / sqrt(n()),
    .groups = "drop"
  )

pi_by_expression <- pi_by_expression |>
  rbind(sel_cat) # Final bin holds the S_Wright selection group

cat("\n=== 4-fold π by Expression Rank (groups of ~1000 genes) ===\n")
print(pi_by_expression)

# Plot: replicating advisor's graph (interval plot with individual SDs)
p_pi_by_expression <- ggplot(pi_by_expression, 
                             aes(x = Exp_Bin, y = weighted_pi_4fold)) +
  geom_point(size = 3, color = "#377EB8") +
  geom_errorbar(aes(ymin = weighted_pi_4fold - se_pi_4fold,
                    ymax = weighted_pi_4fold + se_pi_4fold),
                width = 0.3, color = "#377EB8") +
  labs(
    x = "Expression rank bin (~1000 genes each, by Mean_Log10_Exp)",
    y = expression(paste("nuc_diversity (4 fold)"))
  ) +
  scale_x_continuous(breaks = seq_len(max(pi_by_expression$Exp_Bin))) +
  theme_custom()

ggsave("./results/pi_4fold_by_expression_rank.pdf", 
       p_pi_by_expression, width = 10, height = 6)

cat("✓ Saved: ./results/pi_4fold_by_expression_rank.pdf\n")

# 12.1b) Diversity at synonymous and non-synonymous sites ----
#
# Produces two related views:
#   (a) non-synonymous and synonymous diversity across the expression range;
#   (b) synonymous diversity against the Wright selection coefficient.
#
# Together with the preferred-codon frequency panel (§12.2) these are the paper's central population-genetic result. Non-synonymous π falls
# monotonically with expression as purifying selection strengthens; 4-fold π
# tracks it down over most of the range and then turns UP among the most highly
# expressed genes — the McVean & Charlesworth (1999) expectation, where
# codon-usage selection opposing mutation at 4-fold sites holds variants at
# intermediate frequency and raises diversity rather than depleting it. View (b)
# shows the same effect directly against S_Wright, with the drift barrier marked.
#
# PROVENANCE: (a) ported from full_analysis.R Section 12.4, which had never been
# in main.R, so the paper-replication pipeline did not in fact reproduce it.
# (b) is new here: bin_sw carried the data but was never plotted. The companion
# intron/exon-by-distance panel is within-gene positional and now lives in
# paper2_linked_selection.R.
#
# Deliberately not named after figure numbers: panel lettering and figure order
# will change during the restructure, and filenames that encode them go stale.
#
# Binning follows the published figure: fixed 0.2-wide categories of log10
# expression, NOT equal-count rank bins. Fixed-width bins keep the x-axis on the
# expression scale, which is what makes the upturn legible at the top end.
#
# Expression variable is Mean_Log10_Exp. Project convention: use the mean when
# expression breadth is NOT in the model, the max only alongside breadth.
#
# AGGREGATION: pi is GENE-AVERAGED (mean of per-gene pi), not site-weighted
# (sum of Pi_sum over sum of Sites). This is a real choice, not a detail.
# Site-weighting answers "what is the average diversity per site in this bin",
# which is dominated by long genes; gene-averaging answers "what does the
# average gene in this bin look like". Highly expressed genes are short, so
# site-weighting systematically down-weights precisely the elite genes that
# carry the selection signal -- and it flattens the upturn at the top of the
# expression range (pi_4fold at category 2.0: 0.0241 site-weighted vs 0.0280
# gene-averaged; at 2.4: 0.0312 vs 0.0359). Both are written to the output CSV.

cat(sprintf("\n=== Section 12.1b: synonymous vs non-synonymous diversity | integrated_data N = %d ===\n",
            nrow(integrated_data)))

bgs_data <- integrated_data |>
  dplyr::filter(Sites_0fold >= 10, Pi_mean_0fold >= 0, !is.na(Mean_Log10_Exp))
cat(sprintf("  filter (Sites_0fold >= 10, Pi_mean_0fold >= 0, expression present): %d -> %d genes\n",
            nrow(integrated_data), nrow(bgs_data)))

cor_0fold <- cor.test(bgs_data$Mean_Log10_Exp, bgs_data$Pi_mean_0fold,
                      method = "spearman", exact = FALSE)
cor_4fold <- cor.test(bgs_data$Mean_Log10_Exp, bgs_data$Pi_mean_4fold,
                      method = "spearman", exact = FALSE)
cat(sprintf("  Spearman rho (pi_0fold ~ expression): %+.4f (p = %.2e)\n",
            cor_0fold$estimate, cor_0fold$p.value))
cat(sprintf("  Spearman rho (pi_4fold ~ expression): %+.4f (p = %.2e)\n",
            cor_4fold$estimate, cor_4fold$p.value))

exp_bin_width <- 0.2
pi_by_expcat <- bgs_data |>
  dplyr::mutate(Exp_cat = round(Mean_Log10_Exp / exp_bin_width) * exp_bin_width) |>
  dplyr::group_by(Exp_cat) |>
  dplyr::summarize(
    n_genes  = dplyr::n(),
    sites_4  = sum(Sites_4fold, na.rm = TRUE),
    sites_0  = sum(Sites_0fold, na.rm = TRUE),
    # Gene-averaged: each gene counts once, regardless of length.
    pi_4fold = mean(Pi_mean_4fold, na.rm = TRUE),
    pi_0fold = mean(Pi_mean_0fold, na.rm = TRUE),
    se_4fold = sd(Pi_mean_4fold, na.rm = TRUE) / sqrt(dplyr::n()),
    se_0fold = sd(Pi_mean_0fold, na.rm = TRUE) / sqrt(dplyr::n()),
    # Site-weighted alternative, retained for comparison (see note above).
    pi_4fold_siteweighted = sum(Pi_sum_4fold, na.rm = TRUE) / sum(Sites_4fold, na.rm = TRUE),
    pi_0fold_siteweighted = sum(Pi_sum_0fold, na.rm = TRUE) / sum(Sites_0fold, na.rm = TRUE),
    .groups  = "drop"
  ) |>
  dplyr::mutate(Pi_ratio_0_4 = pi_0fold / pi_4fold) |>
  # >= 100 genes per category. At 30 a 33-gene bin at log10 expression 2.6
  # survives and inverts the non-synonymous decline on pure noise; 100 drops it
  # and reproduces the published bin set (0.0 to 2.4).
  dplyr::filter(n_genes >= 100)

write.csv(pi_by_expcat, "./results/pi_by_expression_category.csv", row.names = FALSE)
cat(sprintf("  %d expression categories retained (>= 100 genes each; range %.1f to %.1f)\n",
            nrow(pi_by_expcat), min(pi_by_expcat$Exp_cat), max(pi_by_expcat$Exp_cat)))

# --- (a) dual axis, because the two site classes differ by ~an order of
# magnitude (4-fold ~0.030-0.045, non-synonymous ~0.002-0.010). On a shared axis
# the non-synonymous trend collapses onto the floor and the comparison is lost.
r4 <- range(c(pi_by_expcat$pi_4fold - pi_by_expcat$se_4fold,
              pi_by_expcat$pi_4fold + pi_by_expcat$se_4fold), na.rm = TRUE)
r0 <- range(c(pi_by_expcat$pi_0fold - pi_by_expcat$se_0fold,
              pi_by_expcat$pi_0fold + pi_by_expcat$se_0fold), na.rm = TRUE)
to_primary   <- function(y) (y - r0[1]) / diff(r0) * diff(r4) + r4[1]
from_primary <- function(y) (y - r4[1]) / diff(r4) * diff(r0) + r0[1]

fig7a_dat <- dplyr::bind_rows(
  pi_by_expcat |> dplyr::transmute(Exp_cat, Metric = "4-fold",
                                   y = pi_4fold, lo = pi_4fold - se_4fold, hi = pi_4fold + se_4fold),
  pi_by_expcat |> dplyr::transmute(Exp_cat, Metric = "0-fold",
                                   y = to_primary(pi_0fold),
                                   lo = to_primary(pi_0fold - se_0fold),
                                   hi = to_primary(pi_0fold + se_0fold))
)

p_fig7a <- ggplot(fig7a_dat, aes(x = factor(format(Exp_cat, nsmall = 1)),
                                 y = y, colour = Metric)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.25, linewidth = 0.5) +
  geom_point(size = 2.2) +
  # "0-fold", not "non-synonymous" (Referee 1): the class is every coding site at
  # which all three alternative bases change the amino acid
  # (miscellanea_code/describe_gene_positions_by_degeneracy.py).
  scale_colour_manual(values = c("4-fold" = "#3B7DD8", "0-fold" = "#E8291C"),
                      name = "Site class") +
  scale_y_continuous(
    name     = expression(pi * " (4-fold)"),
    sec.axis = sec_axis(~ from_primary(.),
                        name = expression(pi * " (0-fold)"))
  ) +
  labs(x = expression("Expression level category (log"[10] * ")")) +
  theme_custom() +
  theme(legend.position = "top", legend.direction = "horizontal",
        legend.background = element_blank(), legend.key = element_blank(),
        legend.margin = margin(b = -6))

ggsave("./results/pi_nonsyn_vs_4fold_by_expression.pdf",
       p_fig7a, width = 9, height = 5.5)
save_figure_panel(p_fig7a, "Fig7A_pi_0fold_4fold_by_expression", width = 9, height = 5.5)
cat("✓ Saved: ./results/pi_nonsyn_vs_4fold_by_expression.pdf\n")

# --- (b) 4-fold diversity against the Wright selection coefficient -----------
# bin_sw is built in Section 8.3.4 but was never plotted; the drift barrier is
# marked so the rise of pi with S is readable against it.
p_fig7d <- ggplot(bin_sw, aes(x = mean_S_Wright, y = pi_bin)) +
  geom_errorbar(aes(ymin = pi_bin - pi_se, ymax = pi_bin + pi_se),
                width = 0.02, colour = "#7FA8DE", linewidth = 0.5) +
  geom_point(aes(size = sites_total), colour = "#3B7DD8", alpha = 0.9) +
  geom_vline(xintercept = S_BARRIER, linetype = "dashed", colour = "#3B7DD8") +
  scale_size_continuous(name = "4-fold sites / bin", labels = scales::comma) +
  labs(x = expression("Mean(" * S[Wright] * ")"),
       y = expression(pi * " (4-fold)")) +
  theme_custom() +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))

ggsave("./results/pi_4fold_vs_S_Wright.pdf", p_fig7d, width = 8, height = 6)
cat("✓ Saved: ./results/pi_4fold_vs_S_Wright.pdf\n")

# 12.1d) Preferred-base frequency across the expression range ----
#
# Q_pref_base is the per-gene fraction of 4-fold sites carrying the preferred
# base. Plotted against expression it is the clearest single view of the two
# regimes: Q rises to a maximum in the lower-middle of the expression range,
# falls steadily through the drift-dominated bulk as AT-biased mutation pushes
# the preferred base down, and then reverses sharply among the most highly
# expressed genes where selection becomes effective. This is the same structure
# the optimal-codon estimator keys on, shown here in the raw data.

q_pref_by_exp <- msd_data |>
  dplyr::filter(!is.na(Q_pref_base), !is.na(Mean_Log10_Exp), N_4fold_sites >= 20) |>
  dplyr::mutate(Exp_cat = round(Mean_Log10_Exp / exp_bin_width) * exp_bin_width) |>
  dplyr::group_by(Exp_cat) |>
  dplyr::summarize(
    n_genes = dplyr::n(),
    Q_mean  = mean(Q_pref_base),
    Q_se    = stats::sd(Q_pref_base) / sqrt(dplyr::n()),
    .groups = "drop"
  ) |>
  dplyr::filter(n_genes >= 100) |>
  dplyr::mutate(CI_lo = Q_mean - 1.96 * Q_se, CI_hi = Q_mean + 1.96 * Q_se)

write.csv(q_pref_by_exp, "./results/Q_preferred_by_expression_category.csv", row.names = FALSE)

p_qpref <- ggplot(q_pref_by_exp,
                  aes(x = factor(format(Exp_cat, nsmall = 1)), y = Q_mean)) +
  geom_errorbar(aes(ymin = CI_lo, ymax = CI_hi), width = 0.25,
                colour = "#2C6BAA", linewidth = 0.6) +
  geom_point(size = 2.4, colour = "#2C6BAA") +
  labs(x = expression("Expression level category (log"[10] * ")"),
       y = "Q preferred") +
  theme_custom()

ggsave("./results/Q_preferred_by_expression.pdf", p_qpref, width = 6.5, height = 5)
cat(sprintf("✓ Saved: ./results/Q_preferred_by_expression.pdf (%d categories, Q from %.3f to %.3f)\n",
            nrow(q_pref_by_exp), min(q_pref_by_exp$Q_mean), max(q_pref_by_exp$Q_mean)))

# S_Wright against expression (asked for by J. Kelly). Not linear: S inherits the
# two-regime shape of Q, so the expression axis and the S axis group genes
# differently, which is why the selection tests in 12.1e-12.1i bin by S.
S_by_exp <- S_wright_by_expression(msd_data, barrier = S_BARRIER)
data.table::fwrite(S_by_exp, "./results/S_Wright_by_expression_category.csv")
cat(sprintf("[S vs expression] Spearman rho = %+.3f over %d genes; share above the barrier %.1f%%\n",
            attr(S_by_exp, "rho"), nrow(attr(S_by_exp, "genes")), 100 * attr(S_by_exp, "share_above")))
print(S_by_exp[, .(Exp_cat, n_genes, mean_S = round(mean_S, 3),
                   CI = sprintf("[%.3f, %.3f]", mean_lo, mean_hi),
                   above_pct = round(100 * above, 1))])
p_S_exp <- plot_S_wright_by_expression(S_by_exp, barrier = S_BARRIER)
ggsave("./results/S_Wright_by_expression.pdf", p_S_exp, width = 7, height = 8)
save_figure_panel(p_S_exp, "FigS_S_Wright_by_expression", width = 7, height = 8)
rm(S_by_exp, p_S_exp)

rm(p_qpref)


# 12.1b-bis) Recombination as a control on the gBGC alternative ----
#
# gBGC acts through recombination, so for it to produce the expression-dependent
# codon signal reported here, the opportunity for gBGC would have to covary with
# expression. Against the per-gene crossover map of Lovell et al. (2025) it does
# not: the rate is flat above the lowest expression category, and across the
# bulk-versus-elite contrast the whole argument rests on it differs by ~2.6%
# (p = 0.22). The companion CDC panel uses the length- and breadth-controlled
# partial effect, because raw CDC DECLINES with expression - it is dominated by
# CDS length - and a raw panel would contradict the CDC figure in the main text.

recomb_map <- data.table::fread(
  "./data/Lovell_et_al_2025_IM767_recombination_map_Appendix_S6.csv")

recomb_by_exp <- summarise_recombination_by_expression(
  recomb_map, integrated_data, expression_var = "Mean_Log10_Exp")
data.table::fwrite(recomb_by_exp, "./results/recombination_by_expression.csv")

p_recomb <- plot_recombination_by_expression(attr(recomb_by_exp, "per_gene"),
                                             recomb_by_exp)
ggsave("./results/recombination_by_expression.pdf", p_recomb,
       width = 6.5, height = 8)

# Effect sizes, not p-values: with >22,000 genes a negligible correlation is
# still "significant", so report the magnitude and the regional contrast.
{
  rr <- merge(recomb_map[, .(Gene_name = geneID, recombRate)],
              data.table::as.data.table(integrated_data)[, .(Gene_name, Mean_Log10_Exp)],
              by = "Gene_name")[is.finite(recombRate) & is.finite(Mean_Log10_Exp)]
  sp <- suppressWarnings(stats::cor.test(rr$Mean_Log10_Exp, rr$recombRate,
                                         method = "spearman"))
  tt <- stats::t.test(rr[Mean_Log10_Exp >= PARTITION_CROSSOVER]$recombRate,
                      rr[Mean_Log10_Exp <= PARTITION_BULK_MAX]$recombRate)
  cat(sprintf("[Recomb] rho = %+.4f (p = %.3g) but only %.2f%% of deviance; category means span %.2f-%.2f cM/Mb\n",
              sp$estimate, sp$p.value,
              100 * summary(mgcv::gam(recombRate ~ s(Mean_Log10_Exp), data = rr))$dev.expl,
              min(recomb_by_exp$rate_mean), max(recomb_by_exp$rate_mean)))
  cat(sprintf("[Recomb] expression category accounts for %.1f%% of the variance in crossover rate\n",
              100 * stats::var(rr[, mean(recombRate), by = round(round(Mean_Log10_Exp/0.2)*0.2, 1)]$V1) /
                    stats::var(rr$recombRate)))
  cat(sprintf("[Recomb] post-crossover vs bulk: %+.3f cM/Mb (95%% CI %+.3f to %+.3f), p = %.3f = %+.1f%%\n",
              diff(rev(tt$estimate)), tt$conf.int[1], tt$conf.int[2], tt$p.value,
              100 * diff(rev(tt$estimate)) / mean(rr[Mean_Log10_Exp <= PARTITION_BULK_MAX]$recombRate)))
  rm(rr, sp, tt)
}
rm(recomb_map, p_recomb); gc()

