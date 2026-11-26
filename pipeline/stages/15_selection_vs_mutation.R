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
  rm(sv_slopes, sv_decomp, sv_context, sv_classes, p_sl, p_dc, gb)

  # 12.1k) The reframe: two forces, the corrected diversity hump, polarization
  # and paralogs (ground truth 2026-11-19, pipeline since 2026-11-26) ----
  # (a) Selection for C and for G separately. The strong-over-weak force (G and
  #     C both over A+T) is strongest in lowly expressed genes and falls with
  #     expression; C over G, the GC-conservative contrast gBGC cannot produce,
  #     is the only component that rises at the top.
  tf <- two_force_composition(pol, control_meta, "data/intron_2_allele.csv")
  data.table::fwrite(tf, "./results/two_force_composition.csv")
  data.table::fwrite(attr(tf, "top_minus_trough"), "./results/two_force_top_minus_trough.csv")
  print(data.table::dcast(tf[grouping == "expression"], group ~ stat, value.var = "est")[
    , lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
  with(attr(tf, "top_minus_trough"), for (i in seq_along(stat))
    cat(sprintf("[12.1k] top (>= 2.4) minus trough (1.4-2.0): %-8s %+.2f [%+.2f, %+.2f]\n",
                stat[i], est[i], lo[i], hi[i])))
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

  # (c) Polarization: outgroup disagreement, the misorientation rate it implies,
  #     and the SFS slopes corrected for misorientation.
  pol_err <- rbind(outgroup_disagreement(fourfold_sites, div_sites_tab, control_meta, "S"),
                   outgroup_disagreement(fourfold_sites, div_sites_tab, control_meta, "expression"))
  data.table::fwrite(pol_err, "./results/outgroup_disagreement_and_misorientation.csv")
  cat(sprintf("[12.1k] misorientation estimate (third-base rate / 2): %.4f to %.4f across groups\n",
              min(pol_err$eps_est), max(pol_err$eps_est)))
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
  rm(pol, tf, hc, pol_err, sl_eps, sc)
}

rm(list = intersect(c("t_exact", "div_taxa", "div_sites_tab"), ls()))
rm(fourfold_sites, shape_genes, shape_by_cat, sfs_contrasts, sfs_theta_ratio, sfs_S_fit,
   intron_ref_comp, intron_comp_use, gene_q, comp_by_cat, comp_changes,
   pi_shared_uptick, control_breaks, intron_two, intron_ok, control_meta,
   intron_two_file, intron_sfs_file, U_ctrl, V_ctrl)
gc()
assign(".Random.seed", rng_state_controls, envir = .GlobalEnv)
rm(rng_state_controls)



rm(list = intersect(c("fig7a_dat", "p_fig7a", "p_fig7d", "r4", "r0"), ls()))

