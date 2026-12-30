# 12.1i) Polymorphism over divergence: M. jungermannioides outgroup ----
#
# pi and d are both proportional to a site class's mutational input, so pi / d
# is flat under ANY mutational explanation (rate or spectrum, shared with the
# intron or confined to exons). Weak selection raises pi and lowers the
# substitution rate, so 4-fold pi / d rises with S; introns should stay flat.
# Linked selection lowers pi but not d, so pi / d falls, introns included.
# Outgroup: M. jungermannioides (JUNG1, ~22% 4-fold divergence: substitutions,
# not shared ancestral polymorphism); M. glabratus (KONZA, ~7%) as the check.
# pi and d are always measured over the same sites (aligned 4-fold sites joined
# by coordinate; aligned intronic sites through the mask).
#
# Inputs (cluster, before this script):
#   Bash_scripts/run_divergence_by_gene.sh            -> data/divergence/*
#   OUTGROUPS="JUNG1=data/divergence/intron_outgroup_JUNG1.fa.gz KONZA=data/divergence/intron_outgroup_KONZA.fa.gz" \
#     Bash_scripts/run_intronic_twostate.sh ...        -> data/intron_2_allele_{JUNG1,KONZA}.csv
div_dir   <- "data/divergence"
div_sites <- file.path(div_dir, "fourfold_sites.tsv.gz")
div_intr  <- file.path(div_dir, "intron_divergence_by_gene.tsv")
cub_require(file.exists(div_sites) && file.exists(div_intr),
            "data/divergence/ (Bash_scripts/run_divergence_by_gene.sh) is required for Fig 7C-D")
if (file.exists(div_sites) && file.exists(div_intr)) {
  div_taxa <- c("JUNG1", "KONZA")
  for (tx in div_taxa)
    cub_require(file.exists(sprintf("data/intron_2_allele_%s.csv", tx)),
                sprintf("data/intron_2_allele_%s.csv (intronic script with OUTGROUPS) is required", tx))
  div_sites_tab <- data.table::fread(div_sites)
  print(data.table::fread(file.path(div_dir, "summary_by_chrom.tsv"))[
    , .(aligned_4fold = sum(n_4fold_aln) / sum(n_4fold), p_4fold = sum(sub_4fold) / sum(n_4fold_aln),
        aligned_intron = sum(n_intron_aln) / sum(n_intron), p_intron = sum(sub_intron) / sum(n_intron_aln)),
      by = Taxon][, lapply(.SD, function(z) if (is.numeric(z)) round(z, 4) else z)])

  pd_S <- list(); pd_E <- list(); pd_genes <- list()
  for (tx in div_taxa) {
    g4 <- fourfold_pi_d_by_gene(fourfold_sites, div_sites_tab, tx)
    j  <- attr(g4, "join")
    cat(sprintf("[12.1i] %s 4-fold: %d codon-file sites, %d joined (reference base agrees %.4f), %d aligned\n",
                tx, j["codon_sites"], j["joined"], j["ref_match"], j["aligned"]))
    tabs <- list("4-fold sites" = g4)
    masked <- sprintf("data/intron_2_allele_%s.csv", tx)
    if (file.exists(masked)) tabs[["Introns, same genes"]] <- intron_pi_d_by_gene(div_intr, masked, tx)
    else cat(sprintf("[12.1i] %s: %s missing; introns skipped (rerun the intronic script with OUTGROUPS)\n", tx, masked))
    pd_genes[[tx]] <- tabs
    for (sq in names(tabs)) {
      pd_S[[length(pd_S) + 1]] <- data.table::data.table(
        Outgroup = tx, Sequence = sq, pi_d_by_S(tabs[[sq]], control_meta, U = U_ctrl, V = V_ctrl, measure = "C"))
      pd_E[[length(pd_E) + 1]] <- data.table::data.table(
        Outgroup = tx, Sequence = sq, pi_d_by_expression(tabs[[sq]], control_meta, measure = "tot",
                                                         bulk_max = PARTITION_BULK_MAX))
    }
  }
  pd_S <- data.table::rbindlist(pd_S); pd_E <- data.table::rbindlist(pd_E)
  data.table::fwrite(pd_S, "./results/pi_over_d_by_S.csv")
  data.table::fwrite(pd_E, "./results/pi_over_d_by_expression.csv")
  print(pd_S[, .(Outgroup, Sequence, Sbin, n_genes, mean_S = round(mean_S, 2),
                 pi_d = round(pd_rel, 3), CI = sprintf("[%.3f, %.3f]", pd_lo, pd_hi),
                 Wright = round(pred_pd, 3), d_rel = round(d_rel, 3), Wright_d = round(pred_d, 3))])
  print(pd_E[Exp_cat >= PARTITION_DIP[1], .(Outgroup, Sequence, Exp_cat, n_genes, pi_rel = round(pi_rel, 3),
                               d_rel = round(d_rel, 3), pi_d = round(pd_rel, 3),
                               CI = sprintf("[%.3f, %.3f]", pd_lo, pd_hi))])

  ggsave("./results/pi_over_d_by_S.pdf",
         plot_pi_over_d_by_S(pd_S[Outgroup == "JUNG1"]), width = 6.5, height = 5)
  ggsave("./results/pi_over_d_by_S_with_KONZA.pdf",
         plot_pi_over_d_by_S(pd_S[Outgroup == "JUNG1"], check = pd_S[Outgroup == "KONZA"]),
         width = 6.5, height = 5)
  for (w in c("pd", "d", "pi"))
    ggsave(sprintf("./results/%s_by_expression_JUNG1.pdf", c(pd = "pi_over_d", d = "divergence", pi = "pi_aligned")[w]),
           plot_pi_d_by_expression(pd_E[Outgroup == "JUNG1"], what = w), width = 6.5, height = 5)

  # The selection test (Fig 7C): 4-fold pi/d over intronic pi/d of the same genes,
  # by S. 4-fold pi/d alone understates selection, because linked selection is
  # stronger in high-S genes and lowers pi/d in both classes (intronic pi/d falls
  # to ~0.92 at S ~ 1.2). Mutation in any form and linked selection predict 1.
  # S is not monotone with expression (it dips through the trough), so the test is
  # repeated within expression strata.
  dbl_strata <- list("All genes" = c(-Inf, Inf),
                     "Expression below 0.6" = c(-Inf, 0.4),
                     "Bulk" = c(0.6, PARTITION_BULK_MAX),
                     "High" = c(PARTITION_TROUGH[1], Inf))
  names(dbl_strata)[3:4] <- c(sprintf("Bulk (0.6 to %.1f)", PARTITION_BULK_MAX),
                              sprintf("High (%.1f and above)", PARTITION_TROUGH[1]))
  pd_dbl <- data.table::rbindlist(lapply(names(pd_genes), function(tx) {
    tb <- pd_genes[[tx]]
    if (!"Introns, same genes" %in% names(tb)) return(NULL)
    data.table::rbindlist(lapply(names(dbl_strata), function(st) data.table::data.table(
      Outgroup = tx, stratum = st,
      pi_d_double_ratio_by_S(tb[["4-fold sites"]], tb[["Introns, same genes"]], control_meta,
                             U = U_ctrl, V = V_ctrl, expr_range = dbl_strata[[st]]))))
  }))
  if (nrow(pd_dbl)) {
    data.table::fwrite(pd_dbl, "./results/pi_d_4fold_over_intron_by_S.csv")
    print(pd_dbl[, .(Outgroup, stratum, Sbin, n_genes, mean_S = round(mean_S, 2),
                     pd4 = round(pd4_rel, 3), pdI = round(pdI_rel, 3), ratio = round(double, 3),
                     CI = sprintf("[%.3f, %.3f]", lo, hi), P = signif(P, 2), Wright = round(pred_pd, 3))])
    p_fig7c <- plot_pi_d_double_ratio(pd_dbl[Outgroup == "JUNG1" & stratum == "All genes"],
                                      check = pd_dbl[Outgroup == "KONZA" & stratum == "All genes"])
    ggsave("./results/pi_d_4fold_over_intron_by_S.pdf", p_fig7c, width = 6.5, height = 5)
    # Supplement since 2026-11-18 (Fig 7C is now pi and divergence by S, below).
    save_figure_panel(p_fig7c, "FigS_pi_d_double_ratio_4fold_vs_intron_by_S", width = 6.5, height = 5)
    p_strata <- plot_pi_d_double_ratio(pd_dbl[Outgroup == "JUNG1" & stratum != "All genes"],
                                       check = pd_dbl[Outgroup == "KONZA" & stratum != "All genes"])
    ggsave("./results/pi_d_4fold_over_intron_by_S_strata.pdf", p_strata, width = 12, height = 4.8)
    save_figure_panel(p_strata, "FigS_pi_over_d_4fold_vs_intron_by_expression_stratum",
                      width = 12, height = 4.8)
    rm(p_fig7c, p_strata)
  }

  # Divergence on its own. (1) Raw p and Jukes-Cantor at 0-fold, 4-fold and
  # intronic sites by expression category, one gene set, before any scaling.
  # (2) The divergence-only selection test: neutral divergence tracks the
  # mutation rate, and that rate rises ~30-50% with S (introns; A/G/T changes at
  # 4-fold sites), so raw 4-fold C divergence overshoots Wright's K(S). Against a
  # yardstick inside the same genes (A/G/T changes at the same 4-fold sites;
  # introns as a second), C/non-C turnover per opportunity is 1 under any shared
  # mutational model and f(-S) (V e^S + U) / (U + V) under Wright (~0.70 at S = 1.2).
  div_zero <- file.path(div_dir, "zerofold_divergence_by_gene.tsv")
  if (!file.exists(div_zero))
    cat("[12.1i] no 0-fold divergence: rerun Bash_scripts/run_divergence_by_gene.sh\n")
  # Two ways to count a 4-fold difference (John Kelly, 2026-11-18): IM767's base
  # vs the outgroup's picks up polymorphism (37% of JUNG1 and 72% of KONZA
  # reference differences fall on sites segregating among the 187 lines, which
  # carry half of pi). Every 4-fold test therefore uses FIXED differences, the
  # outgroup base absent from all lines. The reference counts remain for the raw
  # table and for the intronic yardstick, which has no per-site polymorphism.
  div_raw <- list(); div_turn <- list(); div_turn_ref <- list(); div_comp <- list()
  div_robust <- list(); part_scaled <- NULL; div_abs <- list(); div_count <- list()
  div_turn_local <- list(); div_comp_local <- list()
  t_exact <- list()
  # Fixed 0-fold differences: per-site outgroup bases (divergence_by_gene.py from
  # 2026-11-18) joined to the lines' codon counts at 0-fold positions.
  zf_file <- file.path(div_dir, "zerofold_sites.tsv.gz")
  cub_require(file.exists(zf_file), "data/divergence/zerofold_sites.tsv.gz is required for fixed 0-fold d")
  zf_gene <- list()
  if (file.exists(zf_file)) {
    zf_sites <- data.table::fread(zf_file)
    zf_pop <- extract_zerofold_sites("data/all_chromosomes.codon_frequencies.txt", min_called = 50L,
                                     genes = control_meta$Gene)
    for (tx in div_taxa) {
      zf_gene[[tx]] <- zerofold_divergence_by_gene(zf_sites, zf_pop, tx)
      j <- attr(zf_gene[[tx]], "join")
      cat(sprintf("[12.1i] %s 0-fold: %d aligned sites, %d joined to the lines (reference base agrees %.4f)\n",
                  tx, j[["aligned"]], j[["joined"]], j[["ref_match"]]))
    }
    rm(zf_sites, zf_pop); gc()
  } else {
    cat("[12.1i] no zerofold_sites.tsv.gz: 0-fold divergence is reference-based only ",
        "(rerun Bash_scripts/run_divergence_by_gene.sh)\n")
  }
  for (tx in div_taxa) {
    masked <- sprintf("data/intron_2_allele_%s.csv", tx)
    if (!file.exists(masked)) next
    gd <- divergence_per_gene(div_sites_tab, div_zero, div_intr, masked, tx)
    gf <- divergence_per_gene(div_sites_tab, div_zero, div_intr, masked, tx,
                              pop_sites = fourfold_sites)
    ov <- attr(gf, "overlap")
    cat(sprintf(paste0("[12.1i] %s: %.1f%% of 4-fold sites segregate; %.1f%% of reference ",
                       "differences fall on them (%.1f%% if independent) and carry %.1f%% of pi; ",
                       "divergence %.4f by reference, %.4f fixed\n"),
                tx, 100 * ov[["segregating"]], 100 * ov[["ref_differences_on_segregating_sites"]],
                100 * ov[["expected_if_independent"]], 100 * ov[["share_of_pi_on_ref_differences"]],
                ov[["differ_from_ref"]], ov[["fixed"]]))
    div_raw[[tx]]  <- data.table::data.table(
      Outgroup = tx, divergence_raw_by_expression(gd, control_meta, bulk_max = PARTITION_BULK_MAX))
    # Divergence time for the EXACT fixed-difference predictions (2026-11-19): the
    # closed forms describe two genomes without ancestral polymorphism; our counts
    # are fixed differences from a 187-line sample (wright_fixed_divergence_exact).
    a <- divergence_absolute_by_S(gf, control_meta, U = U_ctrl, V = V_ctrl)
    t_exact[[tx]] <- fit_t_exact(1 - exp(-(U_ctrl + V_ctrl) * attr(a, "t")[["t"]]), U_ctrl, V_ctrl)
    cat(sprintf("[12.1i] %s: exact-model divergence time t = %.2f (closed two-genome form %.2f)\n",
                tx, t_exact[[tx]], attr(a, "t")[["t"]]))
    cub_report(sprintf("%s divergence time t (exact fixed-difference model)", tx), t_exact[[tx]])
    cub_report(sprintf("%s 4-fold divergence, fixed differences", tx), attr(gf, "overlap")[["fixed"]])
    # Fixed differences: use ratio_nonC only (its ratio_intron would mix fixed
    # 4-fold counts with reference-based intronic ones).
    div_turn[[tx]] <- data.table::data.table(
      Outgroup = tx, divergence_turnover_by_S(gf, control_meta, U = U_ctrl, V = V_ctrl, t = t_exact[[tx]]))
    div_turn_ref[[tx]] <- data.table::data.table(
      Outgroup = tx, divergence_turnover_by_S(gd, control_meta, U = U_ctrl, V = V_ctrl))
    # Numerators and denominators: pi and fixed divergence by S, raw and per unit
    # of the neutral rate, against Wright's pi(S) and K(S).
    div_comp[[tx]] <- data.table::data.table(
      Outgroup = tx, pi_d_components_by_S(gf, control_meta, U = U_ctrl, V = V_ctrl))
    # The same two tests on the S_local axis (each gene's own mutation bias).
    div_turn_local[[tx]] <- data.table::data.table(
      Outgroup = tx, divergence_turnover_by_S(gf, control_meta_local, U = U_ctrl, V = V_ctrl, t = t_exact[[tx]]))
    div_comp_local[[tx]] <- data.table::data.table(
      Outgroup = tx, pi_d_components_by_S(gf, control_meta_local, U = U_ctrl, V = V_ctrl))
    # Referee 2's partition: both classes rise at the top because the neutral
    # rate does; per unit of it, only the preferred/unpreferred class recovers.
    if (tx == "JUNG1")
      part_scaled <- partition_scaled_by_neutral(partition_genes, gf, bulk_max = PARTITION_BULK_MAX)
    # Fig 7D's robustness: A<->T and intronic yardsticks, split-half S, and S from
    # each gene's own intronic mutation bias instead of the global U/V.
    div_robust[[tx]] <- data.table::data.table(
      Outgroup = tx, divergence_turnover_robustness(fourfold_sites, div_sites_tab, control_meta,
                                                    masked, U = U_ctrl, V = V_ctrl, taxon = tx,
                                                    t = t_exact[[tx]]))
    # Without the ratios (John Kelly, 2026-11-18): absolute pi and divergence by S
    # with Wright's predictions for a divergence time t, and raw divergence by
    # expression category counted on all aligned sites and as fixed differences.
    cat(sprintf("[12.1i] %s: divergence time t = %.2f [%.2f, %.2f] (4N generations, both lineages) from ",
                tx, attr(a, "t")[["t"]], attr(a, "t")[["lo"]], attr(a, "t")[["hi"]]),
        sprintf("4-fold sites at S = 0; from introns alone: %s\n",
                if (is.finite(attr(a, "t_intron"))) sprintf("%.2f", attr(a, "t_intron")) else "needs fixed intronic d"))
    div_abs[[tx]] <- data.table::data.table(Outgroup = tx, t = attr(a, "t")[["t"]],
                                            t_intron = attr(a, "t_intron"), a)
    div_count[[tx]] <- divergence_counting_by_expression(
      fourfold_sites, div_sites_tab, control_meta, tx, div_intr, masked,
      zerofold = zf_gene[[tx]], zerofold_div = div_zero, bulk_max = PARTITION_BULK_MAX)
    rm(gd, gf, ov, a)
  }
  if (length(div_raw)) {
    div_raw <- data.table::rbindlist(div_raw); div_turn <- data.table::rbindlist(div_turn)
    div_turn_ref <- data.table::rbindlist(div_turn_ref); div_comp <- data.table::rbindlist(div_comp)
    div_robust <- data.table::rbindlist(div_robust)
    data.table::fwrite(div_robust, "./results/divergence_turnover_robustness.csv")
    # Fig 7C and 7D on the S_local axis
    div_turn_local <- data.table::rbindlist(div_turn_local); div_comp_local <- data.table::rbindlist(div_comp_local)
    data.table::fwrite(div_turn_local, "./results/divergence_turnover_fixed_by_S_local.csv")
    data.table::fwrite(div_comp_local, "./results/pi_and_divergence_by_S_local_components.csv")
    print(div_turn_local[, .(Outgroup, Sbin, n_genes, mean_S = round(mean_S, 2), Q0 = round(Q0_bin, 3),
                             vs_AGT = round(ratio_nonC, 3), CI = sprintf("[%.3f, %.3f]", lo_nonC, hi_nonC),
                             Wright = round(Wright_exact, 3))])
    save_figure_panel(plot_divergence_turnover(div_turn_local[Outgroup == "JUNG1"],
                                               check = div_turn_local[Outgroup == "KONZA"]) +
                        labs(x = expression(S[local] * " (bin mean)")),
                      "FigS_divergence_turnover_by_S_local", width = 6.5, height = 5)
    save_figure_panel(plot_pi_d_components(div_comp_local[Outgroup == "JUNG1"]) +
                        labs(x = expression(S[local] * " (bin mean)")),
                      "FigS_pi_and_divergence_by_S_local", width = 10, height = 5)
    for (i in which(div_turn_local$Outgroup == "JUNG1"))
      cub_report(sprintf("S_local turnover (JUNG1, fixed) %s", div_turn_local$Sbin[i]),
                 div_turn_local$ratio_nonC[i], div_turn_local$lo_nonC[i], div_turn_local$hi_nonC[i],
                 note = sprintf("Wright exact %.3f", div_turn_local$Wright_exact[i]))
    print(div_robust[Sbin %in% c("[0.5,0.75)", "[1,1.5)"),
                     .(Outgroup, variant, Sbin, S = round(S, 2), turnover = round(turnover, 3),
                       CI = sprintf("[%.3f, %.3f]", lo, hi), Wright = round(Wright, 3),
                       bias_alone = sprintf("%.2f to %.2f", bias_less_C_loss, bias_more_C_gain))])
    data.table::fwrite(div_raw, "./results/divergence_raw_by_expression.csv")
    data.table::fwrite(div_turn, "./results/divergence_turnover_fixed_by_S.csv")
    data.table::fwrite(div_turn_ref, "./results/divergence_turnover_reference_by_S.csv")
    data.table::fwrite(div_comp, "./results/pi_and_divergence_by_S_components.csv")
    num <- names(div_raw)[vapply(div_raw, is.numeric, logical(1))]
    print(div_raw[, (num) := lapply(.SD, signif, 3), .SDcols = num][])
    print(div_turn[, .(Outgroup, Sbin, n_genes, mean_S = round(mean_S, 2),
                       vs_AGT = round(ratio_nonC, 3), CI = sprintf("[%.3f, %.3f]", lo_nonC, hi_nonC),
                       P = signif(P_nonC, 2), Wright = round(Wright_turnover, 3))])
    print(div_turn_ref[, .(Outgroup, Sbin, mean_S = round(mean_S, 2),
                           vs_AGT_ref = round(ratio_nonC, 3), vs_intron = round(ratio_intron, 3),
                           CI_I = sprintf("[%.3f, %.3f]", lo_intron, hi_intron),
                           Wright = round(Wright_turnover, 3))])
    print(div_comp[, .(Outgroup, Sbin, mean_S = round(mean_S, 2),
                       pi = round(pi_rel, 3), pi_per_neutral = round(pi_sc_rel, 3), Wright_pi = round(Wright_pi_rel, 3),
                       d = round(d_rel, 3), d_per_neutral = round(d_sc_rel, 3), Wright_d = round(Wright_d_rel, 3),
                       neutral = round(neutral_rel, 3), pi_d = round(pd_rel, 3), Wright_pi_d = round(Wright_pd_rel, 3))])
    # Fig 7D: the divergence-only test with fixed differences, A/G/T changes at
    # the same 4-fold sites as the yardstick. Supplement: the intronic yardstick
    # (reference counts), the numerator/denominator panels, the scaled partition.
    turn_chk <- div_turn[Outgroup == "KONZA"]
    if (!nrow(turn_chk)) turn_chk <- NULL
    p_fig7d <- plot_divergence_turnover(div_turn[Outgroup == "JUNG1"], check = turn_chk)
    ggsave("./results/divergence_turnover_by_S.pdf", p_fig7d, width = 6.5, height = 5)
    save_figure_panel(p_fig7d, "Fig7D_divergence_turnover_by_S", width = 6.5, height = 5)
    ref_chk <- div_turn_ref[Outgroup == "KONZA"]
    if (!nrow(ref_chk)) ref_chk <- NULL
    p_turn_I <- plot_divergence_turnover(div_turn_ref[Outgroup == "JUNG1"], check = ref_chk,
                                         yardstick = "intron")
    ggsave("./results/divergence_turnover_intron_yardstick_by_S.pdf", p_turn_I, width = 6.5, height = 5)
    save_figure_panel(p_turn_I, "FigS_divergence_turnover_intron_yardstick_by_S",
                      width = 6.5, height = 5)
    # Fig 7C: pi and fixed divergence separately, raw and per unit of the neutral
    # rate, against Wright (replaces the double ratio, which needed introns).
    p_comp <- plot_pi_d_components(div_comp[Outgroup == "JUNG1"])
    ggsave("./results/pi_and_divergence_by_S_components.pdf", p_comp, width = 10, height = 5)
    save_figure_panel(p_comp, "Fig7C_pi_and_divergence_by_S", width = 10, height = 5)
    if (nrow(div_comp[Outgroup == "KONZA"]))
      save_figure_panel(plot_pi_d_components(div_comp[Outgroup == "KONZA"]),
                        "FigS_pi_and_divergence_by_S_KONZA", width = 10, height = 5)
    p_robust <- plot_turnover_robustness(div_robust)
    ggsave("./results/divergence_turnover_robustness.pdf", p_robust, width = 12, height = 8)
    save_figure_panel(p_robust, "FigS_divergence_turnover_robustness", width = 12, height = 8)
    if (!is.null(part_scaled)) {
      data.table::fwrite(part_scaled, "./results/polymorphism_partition_per_neutral_rate.csv")
      p_part_sc <- plot_partition_scaled(part_scaled)
      ggsave("./results/polymorphism_partition_per_neutral_rate.pdf", p_part_sc, width = 6.5, height = 5.5)
      save_figure_panel(p_part_sc, "FigS_polymorphism_partition_per_neutral_rate", width = 6.5, height = 5.5)
      rm(p_part_sc)
    }
    div_abs <- data.table::rbindlist(div_abs); div_count <- data.table::rbindlist(div_count)
    data.table::fwrite(div_abs, "./results/pi_and_divergence_absolute_by_S.csv")
    data.table::fwrite(div_count, "./results/divergence_by_expression_all_vs_fixed.csv")
    # John's layout: d at 0-fold, 4-fold and intronic sites only, two rows per
    # expression category and outgroup (all aligned sites; fixed differences).
    div_count_short <- div_count[, .(Outgroup, Exp_cat, Counting, Genes = genes,
                                     d_0fold = if ("p_0-fold" %in% names(div_count)) `p_0-fold` else NA_real_,
                                     d_4fold = `p_4-fold`, d_intron = p_intron)]
    data.table::fwrite(div_count_short, "./results/divergence_0fold_4fold_intron_by_expression.csv")
    rm(div_count_short)
    print(div_abs[, .(Outgroup, Sbin, n_genes, S = round(mean_S, 2), pi = signif(pi, 3),
                      pi_Wright = signif(pi_Wright, 3), d = signif(d, 3), d_Wright = signif(d_Wright, 3),
                      d_per_opp = signif(d_per_opp, 3), d_per_opp_Wright = signif(d_per_opp_Wright, 3),
                      AGT_per_opp = signif(dAGT_per_opp, 3), pi_over_d = round(pi_over_d, 3),
                      pi_over_d_Wright = round(pi_over_d_Wright, 3))])
    num <- names(div_count)[startsWith(names(div_count), "p_")]
    print(div_count[, c("Outgroup", "Exp_cat", "Counting", "genes", num), with = FALSE][
      , (num) := lapply(.SD, signif, 3), .SDcols = num][])
    p_abs <- plot_divergence_absolute(div_abs[Outgroup == "JUNG1"])
    ggsave("./results/pi_and_divergence_absolute_by_S.pdf", p_abs, width = 12, height = 4.6)
    save_figure_panel(p_abs, "FigS_pi_and_divergence_absolute_by_S", width = 12, height = 4.6)
    rm(num, turn_chk, ref_chk, p_fig7d, p_turn_I, p_comp, p_robust, p_abs)
    # Above S ~ 1.5 divergence runs above Wright while pi does not. Test the two
    # cheap explanations: a recent C gain on the IM lineage (IM vs its sister
    # M. glabratus) and an artifact of ranking genes on IM's own composition
    # (rank on the outgroup, or on both, instead). Split half throughout.
    if (all(c("JUNG1_base", "KONZA_base") %in% names(div_sites_tab))) {
      hiS <- divergence_high_S_check(fourfold_sites, div_sites_tab, U = U_ctrl, V = V_ctrl)
      data.table::fwrite(hiS, "./results/divergence_high_S_check.csv")
      print(hiS[, .(ranking, Sbin, n_genes, S = round(S, 2), turnover = round(turnover, 3),
                    CI = sprintf("[%.3f, %.3f]", turnover_lo, turnover_hi),
                    Wright = round(Wright_turnover, 3), d_per_neutral = round(d_per_neutral, 3),
                    Wright_K = round(Wright_K, 3), pi_per_neutral = round(pi_per_neutral, 3),
                    Wright_pi = round(Wright_pi, 3), asym = round(asym, 3),
                    IM_minus_JUNG1 = round(IM_minus_out, 4), KONZA_minus_JUNG1 = round(sister_minus_out, 4),
                    IM_minus_KONZA = round(IM_minus_sister, 4))])
      p_hiS <- plot_high_S_check(hiS)
      ggsave("./results/divergence_high_S_composition.pdf", p_hiS$composition, width = 6.5, height = 5)
      ggsave("./results/divergence_high_S_ranking.pdf", p_hiS$ranking, width = 6.5, height = 5)
      save_figure_panel(p_hiS$composition, "FigS_high_S_C_content_by_taxon", width = 6.5, height = 5)
      save_figure_panel(p_hiS$ranking, "FigS_high_S_turnover_by_ranking", width = 6.5, height = 5)
      rm(hiS, p_hiS)
    }

  }
  rm(div_zero, div_raw, div_turn, div_turn_ref, div_comp, div_robust, part_scaled, div_abs, div_count,
     zf_file, zf_gene, div_turn_local, div_comp_local); gc()
  # t_exact, div_taxa and div_sites_tab stay for stage 15 (selection vs mutation).
  rm(pd_S, pd_E, pd_genes, pd_dbl, dbl_strata, g4, j, tabs, masked, tx, sq, w)
} else {
  cat("[12.1i] skipped: data/divergence/ not found (run Bash_scripts/run_divergence_by_gene.sh).\n")
}
rm(div_dir, div_sites, div_intr)

# fourfold_sites, control_meta, U_ctrl, V_ctrl and the intron tables stay for stage 15.
