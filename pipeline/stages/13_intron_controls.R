## -----------------------------------------------------------------------------
## 12.1e-12.1h  The introns of the same genes as the no-selection control
## -----------------------------------------------------------------------------
# Referee 2 (second round) proposed that the elite genes' elevated 4-fold
# diversity reflects a different mutational input (open chromatin), and asked
# for the SFS by class and expression. Referee 1 asked whether 4-fold diversity
# is actually higher than it would be without codon selection. Both are answered
# against the introns of the same genes, which share chromatin, transcription,
# recombination, linked selection and demography with the 4-fold sites but carry
# no codons. No outgroup or divergence data are used: the study is framed on one
# population.
#
# Population inputs (cluster, before this script):
#   Bash_scripts/run_intronic_twostate.sh <ALL-SITES vcf.gz> <gff3>
#       data/intron_2_allele.csv data/intron_sfs_by_gene.csv
# Without them 12.1e runs on 4-fold sites alone and 12.1g is skipped; the
# reference-sequence composition test (12.1f) needs only the genome.

# Regions. The trough here is the stretch of falling C content before the
# crossover, kept apart from it; the partition's dip (PARTITION_DIP) shares its top
# category with the post-crossover region. Elite is a subset of post-crossover,
# which is why the bootstrap below computes each region's indices separately.
# Every bootstrap below reseeds the generator. Save its state here and restore
# it at the end of 12.1h, so later sections (e.g. the median_cl_boot intervals
# in Section 14) draw exactly the random numbers they drew before these
# sections existed.
rng_state_controls <- get(".Random.seed", envir = .GlobalEnv)

CONTROL_REGIONS <- list(
  bulk           = c(-Inf, PARTITION_BULK_MAX),
  trough         = PARTITION_TROUGH,
  post_crossover = c(PARTITION_CROSSOVER, Inf),
  elite          = c(PARTITION_ELITE_MIN, Inf)
)
U_ctrl <- U_gene_calib
V_ctrl <- V_gene_calib

control_meta <- data.table::as.data.table(msd_data)[
  , .(Gene = sub("^MgIM767\\.", "", Gene_name), Mean_Log10_Exp,
      S = S_Wright_signed, Q4 = Q_pref_base, n4 = N_4fold_sites, pi4 = pi_2allele,
      S_local, Q0_local, n_intron_local)]
# The same genes on the S_local axis (stage 06): S is each gene's S at its own
# intronic mutation bias, Q0 that bias, so the S-binned tests read Wright at each
# bin's own bias. Only genes with their own intronic estimate.
control_meta_local <- control_meta[n_intron_local > 0 & is.finite(S_local),
                                   .(Gene, Mean_Log10_Exp, S = S_local, Q0 = Q0_local, Q4, n4, pi4)]

# The polarization below takes C as the preferred base of every four-fold family
# with a call. That is this study's result (Section 8.2); stop if a rerun changes it.
# CGN (Arg_4) has no call since 2026-12-30 and is not in S. Its sites stay in the
# site tables: the spectra compare bases (C, G, A/T), not preferred codons.
{
  pref4 <- data.table::as.data.table(preferred_detection$preferred)[
    Family %in% setdiff(FOURFOLD_PREFIX, S_EXCLUDED_FAMILIES)]
  if (nrow(pref4) != length(setdiff(FOURFOLD_PREFIX, S_EXCLUDED_FAMILIES)) ||
      any(pref4$Third_base != "C") || any(pref4$Call != "preferred"))
    stop("[12.1e] the SFS tests assume C is preferred in every four-fold family in S; ",
         "Section 8.2 now says otherwise: ",
         paste(pref4$Family, pref4$Third_base, sep = "=", collapse = ", "))
  rm(pref4)
}

intron_two_file <- "data/intron_2_allele.csv"
intron_sfs_file <- "data/intron_sfs_by_gene.csv"
intron_two <- if (file.exists(intron_two_file)) data.table::fread(intron_two_file) else NULL
intron_ok  <- !is.null(intron_two) && file.exists(intron_sfs_file) &&
  check_intron_two_allele(intron_two, Q_expected = V_ctrl / (U_ctrl + V_ctrl))
if (!intron_ok)
  cat("[Introns] corrected intron_2_allele.csv / intron_sfs_by_gene.csv not available:",
      "12.1e runs without the intronic series and 12.1g is skipped.\n")
cub_require(intron_ok, paste("data/intron_2_allele.csv (all-sites VCF) and data/intron_sfs_by_gene.csv",
                             "are required: the introns are the no-selection control"))

# 12.1e) Preference-polarised SFS at 4-fold sites, with the introns as null ----
#
# Under Wright's model at compositional equilibrium a segregating preferred
# allele is equally likely to be the rare or the common one whatever the mutation
# rate, mutation bias or demography; only selection (or something that mimics it)
# makes the spectrum asymmetric. The statistic is the mean frequency of the focal
# allele among segregating sites (0.5 under neutrality), per gene-bootstrap.
# Introns are the empirical null in the same genes.

fourfold_sites <- extract_fourfold_sites("data/all_chromosomes.codon_frequencies.txt",
                                         pref_base = "C", min_called = 50L)
fourfold_sites <- fourfold_sites[Gene %in% control_meta$Gene]
cat(sprintf("[SFS] %d 4-fold sites (>= 50 called lines) in %d genes; segregating biallelic: %s\n",
            nrow(fourfold_sites), data.table::uniqueN(fourfold_sites$Gene),
            paste(fourfold_sites[Type %in% c("C/W", "C/G", "G/W", "A/T"), .N, by = Type][
              , paste0(Type, " ", N)], collapse = ", ")))

shape_genes <- gene_shape_table(polarised_site_table(fourfold_sites), control_meta)
shape_genes <- pool_shape_types(shape_genes, c("C/W", "C/G"), "C/any")
if (intron_ok) {
  shape_genes <- rbind(shape_genes,
                       intronic_gene_shape(intron_sfs_file, control_meta, focal = "C",
                                           min_n = 50L, type_label = "Intron C"))
  cat(sprintf("[SFS] introns: mean C frequency among %s segregating sites = %.4f (neutral 0.5)\n",
              format(shape_genes[Type == "Intron C", sum(n_seg)], big.mark = ","),
              shape_genes[Type == "Intron C", sum(f_sum) / sum(n_seg)]))
}
# Genome-wide pooled intronic spectrum from the U,V calibration run, for reference.
if (file.exists("./data/sfs_introns_C.csv")) {
  ii <- data.table::fread("./data/sfs_introns_C.csv")[n >= 50 & k > 0 & k < n]
  cat(sprintf("[SFS] pooled intronic SFS (sfs_introns_C.csv): mean C frequency among %s segregating sites = %.4f\n",
              format(ii[, sum(count)], big.mark = ","), ii[, sum(count * k / n) / sum(count)]))
  rm(ii)
}

shape_by_cat <- bootstrap_shape_by_category(shape_genes[Type != "C/any"], n_boot = 2000L)
data.table::fwrite(shape_by_cat, "./results/sfs_preference_shape_by_category.csv")

# Focal-allele frequency against 0.5 by region, and its change from the bulk;
# then the paired contrasts, genes resampled jointly so gene-level factors cancel.
sfs_contrasts <- data.table::rbindlist(c(
  lapply(intersect(c("C/W", "C/G", "G/W", "A/T", "Intron C"), unique(shape_genes$Type)),
         function(t) bootstrap_type_contrast(shape_genes, t, NULL, CONTROL_REGIONS)),
  list(bootstrap_type_contrast(shape_genes, "C/W", "G/W", CONTROL_REGIONS)),
  if (intron_ok) list(bootstrap_type_contrast(shape_genes, "C/any", "Intron C", CONTROL_REGIONS))
))
data.table::fwrite(sfs_contrasts, "./results/sfs_preference_contrasts.csv")
with(sfs_contrasts, for (i in seq_along(Contrast))
  cat(sprintf("[SFS] %-17s %-15s %5d genes  %+.4f [%+.4f, %+.4f]%s\n",
              Contrast[i], Region[i], n_genes[i], estimate[i], lo[i], hi[i],
              if (is.na(P_change[i])) "" else
                sprintf("   change vs bulk %+.4f [%+.4f, %+.4f] P = %.3g",
                        change_vs_ref[i], change_lo[i], change_hi[i], P_change[i]))))

# theta_pi / theta_W by type and region (1 = neutral equilibrium). Referee 2
# expected ~1 and no expression trend for the unpreferred/unpreferred class.
# First full run (2026-11-14): every 4-fold class falls with expression (A/T
# 0.98 -> 0.71, C/W 0.98 -> 0.84) while the introns of the same genes stay at
# 0.965 in every region. The rare-variant excess is specific to 4-fold sites,
# so linked selection, which reaches the interleaved introns too, does not
# explain it.
sfs_theta_ratio <- data.table::rbindlist(lapply(names(CONTROL_REGIONS), function(r) {
  lim <- CONTROL_REGIONS[[r]]
  shape_genes[Exp_cat >= lim[1] & Exp_cat <= lim[2],
              .(Region = r, n_genes = .N, theta_pi_over_w = sum(theta_pi) / sum(theta_w)),
              by = Type]
}))
data.table::fwrite(sfs_theta_ratio, "./results/sfs_theta_ratio_by_region.csv")
print(data.table::dcast(sfs_theta_ratio, Type ~ Region, value.var = "theta_pi_over_w")[
  , lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)])

# Shape-based S: fitted to the segregating part of the projected spectrum only,
# so it does not use composition and is independent of S_Wright, which is
# inverted from composition.
# THE NULL IS NOT S = 0. With U > V the model's neutral mean preferred-allele
# frequency among segregating sites is slightly below 0.5 (0.486 at n = 100),
# while the introns sit at 0.4999. Symmetric introns therefore return
# S_shape ~ 0.09, and that intronic value, per region, is the baseline the
# 4-fold estimates are compared against.
sfs_S_fit <- data.table::rbindlist(c(
  lapply(c("C/W", "C/G"), function(t) {
    M <- project_gene_sfs(fourfold_sites, target_n = 100L, types = t)
    data.table::data.table(Type = t,
                           fit_shape_S_by_region(M, control_meta, CONTROL_REGIONS,
                                                 U_ctrl, V_ctrl, n_boot = 300L))
  }),
  if (intron_ok) list({
    M <- project_intronic_sfs(intron_sfs_file, intron_two, target_n = 100L, focal = "C")
    data.table::data.table(Type = "Intron C",
                           fit_shape_S_by_region(M, control_meta, CONTROL_REGIONS,
                                                 U_ctrl, V_ctrl, n_boot = 300L))
  })
))
sfs_S_fit <- merge(sfs_S_fit, data.table::rbindlist(lapply(names(CONTROL_REGIONS), function(r) {
  lim <- CONTROL_REGIONS[[r]]
  x <- control_meta[round(round(Mean_Log10_Exp / 0.2) * 0.2, 1) >= lim[1] &
                    round(round(Mean_Log10_Exp / 0.2) * 0.2, 1) <= lim[2]]
  data.table::data.table(Region = r, S_Wright_mean = mean(x$S, na.rm = TRUE),
                         S_Wright_median = stats::median(x$S, na.rm = TRUE))
})), by = "Region", sort = FALSE)
data.table::fwrite(sfs_S_fit, "./results/sfs_shape_S_by_region.csv")
print(sfs_S_fit[, .(Type, Region, n_genes, S_shape = round(S_shape, 3),
                    CI = sprintf("[%.3f, %.3f]", S_lo, S_hi),
                    S_Wright_mean = round(S_Wright_mean, 3))])

# 12.1e-bis) The partition by allele pair ----
#
# Referee 2 read Fig 7B's two classes as rising together. Split by the pair of
# bases segregating at each 4-fold site: the "unpreferred/unpreferred" class is
# ~80% G-vs-A/T by diversity; the jump in the top expression category is shared
# by every pair, A/T included (and the introns, 12.1h), so it is gene-level; and
# pooled over the whole post-crossover region only C-vs-A/T rises, while G-vs-A/T
# falls. Supplementary figure (the two-class version is the paired contrast of
# 12.1c).
pair_pi   <- pair_type_pi_by_gene(fourfold_sites)
pair_traj <- pair_type_trajectory(pair_pi, control_meta, bulk_max = PARTITION_BULK_MAX)
top_cat   <- max(pair_traj$Exp_cat)
pair_windows <- list(c(PARTITION_CROSSOVER, Inf), c(top_cat, top_cat))
names(pair_windows) <- c(sprintf("Post-crossover (%.1f and above)", PARTITION_CROSSOVER),
                         sprintf("Top category (%.1f)", top_cat))
pair_rise <- pair_type_rise(pair_pi, control_meta, from = CONTROL_REGIONS$trough,
                            windows = pair_windows)
data.table::fwrite(pair_traj, "./results/pi_by_pair_type_by_category.csv")
data.table::fwrite(pair_rise, "./results/pi_by_pair_type_rise.csv")
{
  b <- merge(pair_pi, control_meta[, .(Gene, Mean_Log10_Exp)], by = "Gene")[
    round(round(Mean_Log10_Exp / 0.2) * 0.2, 1) <= PARTITION_BULK_MAX]
  cat(sprintf("[Pairs] unpreferred/unpreferred diversity carried by G vs A/T in the bulk: %.1f%%\n",
              100 * sum(b[["G/W"]]) / (sum(b[["G/W"]]) + sum(b[["A/T"]]))))
  rm(b)
}
with(pair_rise, for (i in seq_along(Quantity))
  cat(sprintf("[Pairs] %-34s %-14s %+6.1f%s [%+6.1f, %+6.1f]%s\n", Window[i], Quantity[i],
              100 * estimate[i], if (kind[i] == "contrast") " points" else "%",
              100 * lo[i], 100 * hi[i],
              if (is.na(P[i])) "" else sprintf("  P = %.4f", P[i]))))
p_pairs <- (plot_pair_type_trajectory(pair_traj) + labs(tag = "A")) /
  (plot_pair_type_rise(pair_rise) + labs(tag = "B"))
ggsave("./results/pi_by_pair_type.pdf", p_pairs, width = 7, height = 9)
save_figure_panel(p_pairs, "FigS_pi_by_pair_type", width = 7, height = 9)
rm(pair_pi, pair_traj, top_cat, pair_windows, pair_rise, p_pairs)

# 12.1f) C content of 4-fold sites against the introns of the same genes ----
#
# Referee 2's mechanism (open chromatin changes the mutational input of the
# most highly expressed genes) acts on the introns of those genes too. From the
# reference sequence alone: if mutation drove the 4-fold rise in C, intronic C
# would rise with it.

intron_ref_comp <- intronic_reference_composition(
  gff_file     = "data/Mguttatusvar_IM767_887_v2.1.gene.gff3",
  genome_fasta = "data/Mguttatusvar_IM767_887_v2.0.fa")
data.table::fwrite(intron_ref_comp, "./results/intron_reference_composition_by_gene.csv")
cat(sprintf("[Composition] %d genes with trimmed introns; genome-wide intronic A %.3f C %.3f G %.3f T %.3f\n",
            nrow(intron_ref_comp),
            intron_ref_comp[, sum(A) / sum(n)], intron_ref_comp[, sum(C) / sum(n)],
            intron_ref_comp[, sum(G) / sum(n)], intron_ref_comp[, sum(T) / sum(n)]))

gene_q <- control_meta[n4 >= 20, .(Gene, Q4, n4, Exp = Mean_Log10_Exp)]
intron_comp_use <- intron_ref_comp[n >= 200]
comp_by_cat <- composition_exon_vs_intron(gene_q, intron_comp_use, bulk_max = PARTITION_BULK_MAX)
data.table::fwrite(comp_by_cat, "./results/C_content_4fold_vs_intron_by_category.csv")
# Fig 7B: standalone half-width panel for the figure assembly.
p_fig7b <- plot_composition_exon_vs_intron(comp_by_cat) +
  scale_x_continuous(breaks = seq(0, 2.6, 0.4), labels = scales::number_format(accuracy = 0.1))
ggsave("./results/C_content_4fold_vs_intron_by_expression.pdf", p_fig7b, width = 6.5, height = 5)
save_figure_panel(p_fig7b, "Fig7B_C_content_4fold_vs_intron", width = 6.5, height = 5)
rm(p_fig7b)

comp_changes <- data.table::rbindlist(list(
  composition_change_between(gene_q, intron_comp_use, CONTROL_REGIONS$bulk,   CONTROL_REGIONS$elite),
  composition_change_between(gene_q, intron_comp_use, CONTROL_REGIONS$trough, CONTROL_REGIONS$elite),
  composition_change_between(gene_q, intron_comp_use, CONTROL_REGIONS$trough, CONTROL_REGIONS$post_crossover)
))
data.table::fwrite(comp_changes, "./results/C_content_4fold_vs_intron_changes.csv")
with(comp_changes, for (i in seq_along(from))
  cat(sprintf("[Composition] %s -> %s: 4-fold C %+.1f%% [%+.1f, %+.1f], intronic C %+.1f%% [%+.1f, %+.1f]; difference %+.1f points, P = %.3g\n",
              from[i], to[i], 100 * change_4fold[i], 100 * change_4fold_lo[i], 100 * change_4fold_hi[i],
              100 * change_intron[i], 100 * change_intron_lo[i], 100 * change_intron_hi[i],
              100 * difference[i], P_difference[i])))
{
  cc <- merge(gene_q, intron_comp_use[, .(Gene, fC)], by = "Gene")
  cat(sprintf("[Composition] Spearman across %d genes: rho(intronic C, expression) = %+.3f; rho(4-fold Q, intronic C) = %+.3f\n",
              nrow(cc), stats::cor(cc$fC, cc$Exp, method = "spearman"),
              stats::cor(cc$Q4, cc$fC, method = "spearman")))
  rm(cc)
}

control_breaks <- seq(0, 3, 0.4)
p_sfs_comp <- (
  plot_preference_asymmetry(shape_by_cat,
                            intron_table = if (intron_ok) shape_by_cat[Type == "Intron C"]) +
    scale_x_continuous(breaks = control_breaks) + labs(tag = "A")
) / (
  plot_composition_exon_vs_intron(comp_by_cat) +
    scale_x_continuous(breaks = control_breaks) + labs(tag = "B")
)
ggsave("./results/sfs_preference_and_intron_composition.pdf", p_sfs_comp, width = 7, height = 9)
rm(p_sfs_comp)

# 12.1g) Synonymous diversity against the no-selection counterfactual ----
#
# Referee 1: Fig 7C shows 4-fold pi rising with S_Wright, which is a
# correlation, not evidence that pi is higher than it would be WITHOUT codon
# selection. Dividing by the intronic pi of the same gene removes what the two
# share; Wright predicts the remaining ratio rises as pi(S)/pi(S_ref) for
# 0 < S < ~1.5 (McVean & Charlesworth 1999). Both are C-vs-other two-allele pi
# per site over all sites.
if (intron_ok) {
  ratio_by_S <- exon_intron_pi_ratio_by_S(control_meta[, .(Gene, S, pi4, n4, Q4)],
                                          intron_two, U = U_ctrl, V = V_ctrl)
  data.table::fwrite(ratio_by_S, "./results/pi_4fold_over_intron_by_S.csv")
  cat(sprintf("[12.1g] Interpolated S = 0 baseline pi_4fold / pi_intron = %.4f\n",
              attr(ratio_by_S, "ratio_S0_interp")))
  print(ratio_by_S[, .(Sbin, n_genes, mean_S = round(mean_S, 2),
                       observed = round(observed_inflation, 3),
                       CI = sprintf("[%.3f, %.3f]", inflation_lo, inflation_hi),
                       Wright = round(predicted_inflation, 3),
                       obs_vs_S0 = round(observed_vs_S0, 3),
                       CI_vs_S0 = sprintf("[%.3f, %.3f]", vs_S0_lo, vs_S0_hi),
                       Wright_vs_S0 = round(predicted_vs_S0, 3),
                       mutation_vs_S0 = round(mutation_vs_S0, 3))])
  # Supplementary since 2026-11-17: Fig 7C is now the pi/d version (12.1i),
  # which needs no constructed mutational curve.
  p_ratio <- plot_exon_intron_pi_ratio(ratio_by_S, vs_S0 = TRUE)
  ggsave("./results/pi_4fold_over_intron_by_S.pdf", p_ratio, width = 6.5, height = 5)
  save_figure_panel(p_ratio, "FigS_pi4_over_intron_by_S", width = 6.5, height = 5)
  rm(p_ratio)
  rm(ratio_by_S)
} else {
  cat("[12.1g] skipped: needs the corrected data/intron_2_allele.csv.\n")
}

# 12.1h) How much of the elite-gene uptick do the introns share? ----
#
# Total (not two-allele) pi from the all-sites feature file, each sequence
# relative to its own bulk. Whatever the introns share is not codon-specific,
# so the paper claims the differential, not the total uptick.
pi_shared_uptick <- pi_intron_vs_4fold_by_category(
  "data/all_chromosomes.pi_per_gene_feature.txt", control_meta,
  bulk_max = PARTITION_BULK_MAX)
data.table::fwrite(pi_shared_uptick, "./results/pi_intron_vs_4fold_by_expression_category.csv")
print(data.table::dcast(pi_shared_uptick[Exp_cat >= PARTITION_DIP[1]], Exp_cat ~ Sequence,
                        value.var = "rel_to_bulk")[
  , lapply(.SD, function(z) round(z, 3))])

