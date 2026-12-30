# 12.1j) Selection vs mutation at 4-fold sites (adversarial review, 2026-11-18/19) ----
#
# Its own stage since 2026-11-26 (it sat inside 12.1i's divergence block). Needs
# from stage 14: fourfold_sites, div_sites_tab, control_meta, t_exact, U_ctrl,
# V_ctrl.
cub_require(exists("div_sites_tab") && exists("t_exact") && length(t_exact) > 0,
            "stage 15 needs the divergence tables of stage 14 (data/divergence/)")
if (exists("div_sites_tab") && exists("t_exact") && length(t_exact) > 0) {
  # The C-vs-rest model treats G like A/T, part of the C gradient is mutational,
  # and the turnover test cannot exclude a mutation-bias mixture. Statistics that
  # need no preferred-codon call: the unfolded spectrum polarised by the two
  # outgroups (selection = slope; mutation moves only the intercept), composition
  # log-odds split into rare-variant mutation and selection, the turnover test by
  # CpG context with exact predictions, and pi/d by site class against introns.
  pol <- polarise_fourfold(fourfold_sites, div_sites_tab)
  sv_slopes <- rbind(sfs_direction_slopes(pol, control_meta, "S"),
                     sfs_direction_slopes(pol, control_meta, "expression"))
  sv_decomp <- rbind(decompose_composition(pol, control_meta, "data/intron_2_allele.csv", "S"),
                     decompose_composition(pol, control_meta, "data/intron_2_allele.csv", "expression"))
  sv_context <- data.table::rbindlist(lapply(names(t_exact), function(tx)
    turnover_by_context(fourfold_sites, div_sites_tab, control_meta, U_ctrl, V_ctrl, tx, t = t_exact[[tx]])))
  sv_classes <- data.table::rbindlist(lapply(names(t_exact), function(tx)
    pi_d_by_site_class(fourfold_sites, div_sites_tab, sprintf("data/intron_2_allele_%s.csv", tx),
                       control_meta, tx)))
  data.table::fwrite(sv_slopes, "./results/sfs_direction_slopes.csv")
  data.table::fwrite(sv_decomp, "./results/composition_mutation_selection_decomposition.csv")
  data.table::fwrite(sv_context, "./results/divergence_turnover_by_context.csv")
  data.table::fwrite(sv_classes, "./results/pi_d_by_site_class.csv")
  print(data.table::dcast(sv_slopes[, .(grouping, group, pair, v = sprintf("%.2f [%.2f, %.2f]", slope, lo, hi))],
                          grouping + group ~ pair, value.var = "v"))
  for (gb in c("S", "expression")) {
    p_sl <- plot_sfs_slopes(sv_slopes[grouping == gb])
    save_figure_panel(p_sl, paste0("FigS_sfs_selection_slopes_by_", gb), width = 7, height = 4.8)
    p_dc <- plot_decomposition(sv_decomp[grouping == gb])
    save_figure_panel(p_dc, paste0("FigS_composition_mutation_selection_by_", gb), width = 11, height = 4.4)
  }
  rm(sv_decomp, sv_context, sv_classes, p_sl, p_dc, gb)

  # 12.1k) The reframe: two forces, the corrected diversity hump, polarization
  # and paralogs (ground truth 2026-11-19, pipeline since 2026-11-26) ----
  # (a) Selection for C and for G separately. The strong-over-weak force (G and
  #     C both over A+T) is strongest in lowly expressed genes and falls with
  #     expression; C over G, the GC-conservative contrast gBGC cannot produce,
  #     is the only component that rises at the top.
  tf <- two_force_composition(pol, control_meta, "data/intron_2_allele.csv",
                              trough = PARTITION_TROUGH, top_min = PARTITION_ELITE_MIN)
  data.table::fwrite(tf, "./results/two_force_composition.csv")
  data.table::fwrite(attr(tf, "top_minus_trough"), "./results/two_force_top_minus_trough.csv")
  print(data.table::dcast(tf[grouping == "expression"], group ~ stat, value.var = "est")[
    , lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
  with(attr(tf, "top_minus_trough"), for (i in seq_along(stat)) {
    cat(sprintf("[12.1k] top (>= %.1f) minus trough (%.1f-%.1f): %-8s %+.2f [%+.2f, %+.2f]\n",
                PARTITION_ELITE_MIN, PARTITION_TROUGH[1], PARTITION_TROUGH[2], stat[i], est[i], lo[i], hi[i]))
    cub_report(sprintf("two-force %s, top minus trough", stat[i]), est[i], lo[i], hi[i])
  })
  for (i in which(sv_slopes$grouping == "expression" & sv_slopes$pair %in% c("W->C", "W->G")))
    cub_report(sprintf("SFS slope %s, expression %s", sv_slopes$pair[i], sv_slopes$group[i]),
               sv_slopes$slope[i], sv_slopes$lo[i], sv_slopes$hi[i])
  save_figure_panel(plot_two_force(tf), "FigS_two_force_composition_by_expression", width = 7, height = 4.8)

  # (b) The diversity hump with gene-specific mutation bias (replaces the claim
  #     of Section 14, which compares site classes whose neutral diversity
  #     differs anyway). Binned on one half of each gene's 4-fold sites,
  #     measured on the other.
  hc <- diversity_hump_check(fourfold_sites, div_sites_tab, "data/intron_2_allele.csv",
                             theta_C = U_ctrl + V_ctrl)
  data.table::fwrite(hc, "./results/diversity_hump_corrected.csv")
  data.table::fwrite(attr(hc, "theta_sensitivity"), "./results/diversity_hump_corrected_theta_sensitivity.csv")
  print(data.table::dcast(hc[system == "C"], bin + S_sel ~ quantity, value.var = "rel_to_bin1")[
    , lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)])
  save_figure_panel(plot_hump_check(hc, "C"), "FigS_diversity_hump_corrected", width = 7.5, height = 5)
  {
    top <- hc[system == "C" & bin == max(bin)]
    cub_report("hump check: S_sel of the top composition bin", top$S_sel[1])
    cub_report("hump check: Wright / no-selection pi, top bin",
               top[quantity == "Wright"]$rel_to_bin1 / top[quantity == "no_selection"]$rel_to_bin1)
    cub_report("hump check: observed raw pi, top bin rel. to bin 1", top[quantity == "obs_raw"]$rel_to_bin1,
               top[quantity == "obs_raw"]$lo, top[quantity == "obs_raw"]$hi)
    rm(top)
  }

  # (c) Polarization: outgroup disagreement, the misorientation rate it implies,
  #     and the SFS slopes corrected for misorientation.
  pol_err <- rbind(outgroup_disagreement(fourfold_sites, div_sites_tab, control_meta, "S"),
                   outgroup_disagreement(fourfold_sites, div_sites_tab, control_meta, "expression"))
  data.table::fwrite(pol_err, "./results/outgroup_disagreement_and_misorientation.csv")
  cat(sprintf("[12.1k] misorientation estimate (third-base rate / 2): %.4f to %.4f across groups\n",
              min(pol_err$eps_est), max(pol_err$eps_est)))
  cub_report("misorientation rate, lowest group estimate", min(pol_err$eps_est))
  cub_report("misorientation rate, highest group estimate", max(pol_err$eps_est))
  sl_eps <- rbind(sfs_slopes_misorientation(pol, control_meta, "S", eps = c(0, 0.005, 0.01, 0.02, 0.05)),
                  sfs_slopes_misorientation(pol, control_meta, "expression", eps = c(0, 0.005, 0.01, 0.02, 0.05)))
  data.table::fwrite(sl_eps, "./results/sfs_direction_slopes_misorientation.csv")

  # (d) Paralogs: single-copy genes against all genes with a PANTHER hit.
  sc <- data.table::rbindlist(lapply(names(t_exact), function(tx)
    single_copy_check(fourfold_sites, div_sites_tab, control_meta,
                      "data/Mguttatusvar_IM767_887_v2.1.annotation_info.txt", taxon = tx)))
  data.table::fwrite(sc, "./results/single_copy_check.csv")
  print(sc[, .(Outgroup, gene_set, genes, quantity, high_over_low = round(high_over_low, 3),
               CI = sprintf("[%.3f, %.3f]", lo, hi))])
  for (i in which(sc$Outgroup == "JUNG1"))
    cub_report(sprintf("%s, %s: S [1,1.5) over S < 0.25", sc$gene_set[i], sc$quantity[i]),
               sc$high_over_low[i], sc$lo[i], sc$hi[i])

  # (e) The gBGC test: SFS-direction slopes and rare-variant mutation bias in the
  #     introns of the same genes. GC-biased gene conversion acts on introns as
  #     on 4-fold sites, so it predicts intronic slopes that track the 4-fold
  #     ones (strongest in lowly expressed, high-S genes); selection on codon
  #     usage predicts flat intronic slopes. Gene-level (not positional).
  ipol_file <- "data/intron_polarized_sfs.csv"
  cub_require(file.exists(ipol_file),
              paste("data/intron_polarized_sfs.csv is required for the intronic SFS slopes",
                    "(Bash_scripts/run_intronic_twostate.sh with OUTGROUPS, 2026-11-26 or later)"))
  if (file.exists(ipol_file)) {
    ipol <- intron_polarized_sites(ipol_file, genes = control_meta$Gene)
    cat(sprintf("[12.1k] introns: %s polarized segregating sites in %d genes\n",
                format(nrow(ipol), big.mark = ","), data.table::uniqueN(ipol$Gene)))
    isl <- rbind(sfs_direction_slopes(ipol, control_meta, "S"),
                 sfs_direction_slopes(ipol, control_meta, "expression"))
    isl_eps <- rbind(sfs_slopes_misorientation(ipol, control_meta, "S", eps = c(0, 0.005, 0.01, 0.02)),
                     sfs_slopes_misorientation(ipol, control_meta, "expression", eps = c(0, 0.005, 0.01, 0.02)))
    imut <- rbind(intron_rare_mutation_bias(ipol, control_meta, "S"),
                  intron_rare_mutation_bias(ipol, control_meta, "expression"))
    data.table::fwrite(isl, "./results/sfs_direction_slopes_introns.csv")
    data.table::fwrite(isl_eps, "./results/sfs_direction_slopes_introns_misorientation.csv")
    data.table::fwrite(imut, "./results/intron_rare_variant_mutation_bias.csv")
    both <- rbind(data.table::data.table(site_class = "4-fold sites", sv_slopes),
                  data.table::data.table(site_class = "Introns, same genes", isl))
    print(data.table::dcast(both[, .(grouping, group, pair, site_class, v = sprintf("%.2f [%.2f, %.2f]", slope, lo, hi))],
                            grouping + group + pair ~ site_class, value.var = "v"))
    for (i in which(isl$grouping == "expression" & isl$pair %in% c("W->C", "W->G")))
      cub_report(sprintf("intronic SFS slope %s, expression %s", isl$pair[i], isl$group[i]),
                 isl$slope[i], isl$lo[i], isl$hi[i])
    for (gb in c("S", "expression"))
      save_figure_panel(plot_sfs_slopes_4fold_vs_intron(both[grouping == gb]),
                        paste0("FigS_sfs_slopes_4fold_vs_intron_by_", gb), width = 11, height = 4.6)
    rm(isl, isl_eps, imut, both, gb)
  }

  # (f) Gene-specific mutation bias (2026-11-27). Three ways the analyses stop
  #     assuming one mutation bias for every gene:
  #     - the two-force contrasts against each group's own intronic composition;
  #     - the selection tests binned on S_local (stage 06), not S_Wright;
  #     - the reversibility of mutation among C, G and A+T, on which the
  #       two-force decomposition rests (Kolmogorov's cycle condition).
  tf_gene <- two_force_composition(pol, control_meta, "data/intron_2_allele.csv", baseline = "gene",
                                   trough = PARTITION_TROUGH, top_min = PARTITION_ELITE_MIN)
  data.table::fwrite(tf_gene, "./results/two_force_composition_gene_baseline.csv")
  data.table::fwrite(attr(tf_gene, "top_minus_trough"), "./results/two_force_top_minus_trough_gene_baseline.csv")
  with(attr(tf_gene, "top_minus_trough"), for (i in seq_along(stat)) {
    cat(sprintf("[12.1k] gene-baseline top minus trough: %-8s %+.2f [%+.2f, %+.2f]\n", stat[i], est[i], lo[i], hi[i]))
    cub_report(sprintf("two-force %s, top minus trough, each group's own intronic baseline", stat[i]),
               est[i], lo[i], hi[i])
  })
  sl_local <- sfs_direction_slopes(pol, control_meta_local, "S")
  dc_local <- decompose_composition(pol, control_meta_local, "data/intron_2_allele.csv", "S")
  tf_local <- two_force_composition(pol, control_meta_local, "data/intron_2_allele.csv",
                                    trough = PARTITION_TROUGH, top_min = PARTITION_ELITE_MIN)[grouping == "S"]
  data.table::fwrite(sl_local, "./results/sfs_direction_slopes_by_S_local.csv")
  data.table::fwrite(dc_local, "./results/composition_mutation_selection_decomposition_by_S_local.csv")
  data.table::fwrite(tf_local, "./results/two_force_composition_by_S_local.csv")
  save_figure_panel(plot_sfs_slopes(sl_local) + labs(x = expression(S[local] * " bin")),
                    "FigS_sfs_selection_slopes_by_S_local", width = 7, height = 4.8)
  cyc <- rbind(mutation_cycle_ratio(pol, control_meta, "S"), mutation_cycle_ratio(pol, control_meta, "expression"))
  data.table::fwrite(cyc, "./results/mutation_cycle_ratio.csv")
  print(cyc[, .(grouping, group, genes, log_cycle = round(log_cycle, 3), CI = sprintf("[%.3f, %.3f]", lo, hi))])
  cub_report("log cycle ratio of rare-variant mutation (W->C->G->W), all genes",
             cyc[grouping == "S" & group == "all genes"]$log_cycle,
             cyc[grouping == "S" & group == "all genes"]$lo, cyc[grouping == "S" & group == "all genes"]$hi,
             note = "0 = reversible; the two-force decomposition is exact only then")
  rm(tf_gene, sl_local, dc_local, tf_local, cyc)

  # (g) McDonald-Kreitman test for weak selection at silent sites (Akashi 1995):
  #     the direction of polymorphisms against the direction of substitutions on
  #     the IM lineage, 4-fold sites and introns of the same genes, by S_Wright,
  #     S_local and expression. Fixation excess L > 0: favoured changes fix more
  #     often than they segregate. dev: the fixed class against the SFS-slope line
  #     at frequency 1 (0 if mutation bias and selection were constant in time).
  fix4 <- fourfold_fixed_differences(fourfold_sites, div_sites_tab)
  cat(sprintf("[12.1k] 4-fold substitutions on the IM lineage: %s (W->C %s, C->W %s)\n",
              format(nrow(fix4), big.mark = ","), format(fix4[anc %chin% c("A", "T") & der == "C", .N], big.mark = ","),
              format(fix4[anc == "C" & der %chin% c("A", "T"), .N], big.mark = ",")))
  ak <- rbind(data.table::data.table(site_class = "4-fold sites", axis = "S_Wright", akashi_test(pol, fix4, control_meta, "S")),
              data.table::data.table(site_class = "4-fold sites", axis = "S_local", akashi_test(pol, fix4, control_meta_local, "S")),
              data.table::data.table(site_class = "4-fold sites", axis = "expression", akashi_test(pol, fix4, control_meta, "expression")))
  if (exists("ipol") && !is.null(attr(ipol, "fixed")) && nrow(attr(ipol, "fixed")) > 0) {
    ifx <- attr(ipol, "fixed")
    ak <- rbind(ak,
      data.table::data.table(site_class = "Introns, same genes", axis = "S_Wright", akashi_test(ipol, ifx, control_meta, "S")),
      data.table::data.table(site_class = "Introns, same genes", axis = "S_local", akashi_test(ipol, ifx, control_meta_local, "S")),
      data.table::data.table(site_class = "Introns, same genes", axis = "expression", akashi_test(ipol, ifx, control_meta, "expression")))
    rm(ifx)
  } else {
    cub_require(FALSE, paste("intronic substitutions (Kind D in data/intron_polarized_sfs.csv, intronic script",
                             "of 2026-11-27 or later) are needed for the intronic McDonald-Kreitman table"))
  }
  data.table::fwrite(ak, "./results/mcdonald_kreitman_akashi.csv")
  print(ak[pair %in% c("W->C", "W->G", "G->C"), .(site_class, axis, group, pair, P_fav, P_unf, D_fav, D_unf,
                                                   L = round(L, 3), CI = sprintf("[%.3f, %.3f]", L_lo, L_hi),
                                                   dev = round(dev, 3))])
  for (ax in c("S_Wright", "expression")) {
    sub <- ak[axis == ax]
    save_figure_panel(plot_akashi(sub) +
                        labs(x = if (ax == "S_Wright") expression(S[Wright] * " bin") else
                          "Genes by expression rank"),
                      paste0("FigS_mcdonald_kreitman_by_", ax), width = 11, height = 4.6)
  }
  for (i in which(ak$axis == "expression" & ak$pair %in% c("W->C", "G->C")))
    cub_report(sprintf("MK fixation excess %s, %s, expression %s", ak$pair[i], ak$site_class[i], ak$group[i]),
               ak$L[i], ak$L_lo[i], ak$L_hi[i], note = sprintf("dev from SFS line %.3f", ak$dev[i]))
  rm(fix4, ak, ax, sub)
  rm(list = intersect(c("ipol"), ls()))
  rm(ipol_file, pol, tf, hc, pol_err, sl_eps, sc, sv_slopes)
}

# fourfold_sites, div_sites_tab and control_meta stay alive for stages 18 and 19 (joint
# SFS model, 2026-12); stage 19 removes them.
rm(list = intersect(c("t_exact", "div_taxa", "control_meta_local"), ls()))
rm(shape_genes, shape_by_cat, sfs_contrasts, sfs_theta_ratio, sfs_S_fit,
   intron_ref_comp, intron_comp_use, gene_q, comp_by_cat, comp_changes,
   pi_shared_uptick, control_breaks, intron_two, intron_ok,
   intron_two_file, intron_sfs_file, U_ctrl, V_ctrl)
gc()
assign(".Random.seed", rng_state_controls, envir = .GlobalEnv)
rm(rng_state_controls)



rm(list = intersect(c("fig7a_dat", "p_fig7a", "p_fig7d", "r4", "r0"), ls()))

