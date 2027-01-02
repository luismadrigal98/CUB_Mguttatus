# 19) Joint site-frequency-spectrum model by kind of change ----
#
# Stage 18 gives every strong-over-weak change the same force b. At 4-fold sites the
# force differs several-fold between kinds of change (review of 2026-12-24): it is
# strongest where a change gains or loses a CpG and absent from transversions that do
# not touch one. This stage fits one force per kind (src/sfs_kind_of_change.R) at
# 4-fold sites and, tagged by the same rule, in introns, UTRs and splice-proximal
# introns. The question it answers: is the CpG preference specific to coding sequence?
#
# Tags come from the genomic flanking bases, in transcript orientation. At 4-fold
# sites they are read from the reference genome here; for the non-coding classes they
# are the prev and next columns that calculate_intronic_twostatepi.py writes with
# --context-fasta (data/context/; pipeline/README.md, "Kinds of change").
#
# Groupings: pooled (all, multi-exon, intronless genes); CDS exon count; expression.
# Also: C<->T changes by the next base and G<->A by the previous one (at 4-fold sites
# the codon is the same whatever the next base, so codon selection predicts no
# difference); sensitivities (no singletons, misorientation fixed at 1%).
# Gene bootstrap paired across site classes: SFS_BOOT replicates (default 500).
# Needs from earlier stages: fourfold_sites, div_sites_tab, control_meta.

# Stage 18 passes these on since 2026-12-24. A checkpoint written after 18 before then
# lacks them; the one after 17 has them, so --only 19 works without repeating 18.
if (!all(vapply(c("fourfold_sites", "div_sites_tab", "control_meta"), exists, logical(1)))) {
  ck17 <- file.path("results", "checkpoints", "after_17.rds")
  if (file.exists(ck17)) {
    ck17 <- readRDS(ck17)
    .check_data_version(ck17, "after_17.rds")
    ck17 <- ck17$objects
    ck17 <- ck17[intersect(c("fourfold_sites", "div_sites_tab", "control_meta"), names(ck17))]
    list2env(ck17, envir = globalenv())
    message("[19] taken from the checkpoint after stage 17: ", paste(names(ck17), collapse = ", "))
  }
  rm(ck17)
}
cub_require(exists("fourfold_sites") && exists("div_sites_tab") && exists("control_meta"),
            "stage 19 needs fourfold_sites, div_sites_tab and control_meta (stages 13-15)")
ctx_files <- c("Introns" = "data/context/intron_polarized_sfs.csv",
               "Splice-proximal introns" = "data/context/intron_junction_polarized_sfs.csv",
               "5' UTR" = "data/context/utr_polarized_sfs_utr5.csv",
               "3' UTR" = "data/context/utr_polarized_sfs_utr3.csv")
cub_require(file.exists(ctx_files[["Introns"]]),
            paste(ctx_files[["Introns"]], "is required (run_intronic_twostate.sh with OUTGROUPS and CONTEXT_FASTA)"))

if (exists("fourfold_sites") && file.exists(ctx_files[["Introns"]])) {
  kc_m <- 100L
  kc_ker <- sfs_kernel(kc_m)
  kc_B <- as.integer(Sys.getenv("SFS_BOOT", "500"))

  # genes and groups ---------------------------------------------------------------
  gmeta <- merge(data.table::as.data.table(control_meta)[!is.na(Mean_Log10_Exp), .(Gene, E = Mean_Log10_Exp)],
                 gene_exon_counts("data/Mguttatusvar_IM767_887_v2.1.gene.gff3"), by = "Gene")
  universe <- gmeta$Gene
  gmeta[, exon4 := as.character(cut(n_ex, c(0, 1, 4, 12, Inf), labels = c("1", "2-4", "5-12", "13+")))]
  gmeta[, expr4 := as.character(cut(E, stats::quantile(E, c(0, 1/3, 2/3, 0.9, 1)), include.lowest = TRUE,
                                    labels = c("lowest third", "middle third", "67-90%", "top 10%")))]
  groups <- list(
    pooled = rbind(gmeta[, .(Gene, group = "all genes")], gmeta[n_ex > 1, .(Gene, group = "multi-exon genes")],
                   gmeta[n_ex == 1, .(Gene, group = "intronless genes")]),
    exons = gmeta[, .(Gene, group = exon4)],
    expression = gmeta[, .(Gene, group = expr4)])

  # sites, with flanking bases -------------------------------------------------------
  genome <- Biostrings::readDNAStringSet("data/Mguttatusvar_IM767_887_v2.0.fa")
  sites <- list("4-fold sites" = sfs_sites_fourfold_context(fourfold_sites, div_sites_tab, genome))
  rm(genome)
  for (nm in names(ctx_files)) {
    if (file.exists(ctx_files[[nm]])) sites[[nm]] <- sfs_sites_context_file(ctx_files[[nm]])
    else message(sprintf("[19] not found (%s): %s; run the cluster commands in pipeline/README.md", nm, ctx_files[[nm]]))
  }
  # The rerun with flanking bases must hold the sites of the run stages 15 and 18 use.
  if (file.exists("data/intron_polarized_sfs.csv")) {
    old <- data.table::fread("data/intron_polarized_sfs.csv")[Kind == "S", .(count = sum(count)), by = .(Gene, anc, der, n, k)]
    new <- sites[["Introns"]][, .(count = sum(count)), by = .(Gene, anc, der, n, k)]
    cub_require(isTRUE(all.equal(old, new, ignore.row.order = TRUE, check.attributes = FALSE)),
                "data/context/intron_polarized_sfs.csv, summed over flanking bases, equals data/intron_polarized_sfs.csv")
    rm(old, new)
  }
  sites <- lapply(sites, function(s) s[Gene %chin% universe])
  gs <- lapply(sites, sfs_kind_spectra, m = kc_m)
  gs_nb <- lapply(sites, sfs_kind_spectra, m = kc_m, by = "neighbor")
  for (nm in names(sites)) cat(sprintf("[19] %-24s %s polarized segregating sites in %d genes\n", nm,
                                       format(sum(sites[[nm]]$count), big.mark = ","), data.table::uniqueN(sites[[nm]]$Gene)))
  rm(sites); gc()

  # point estimates and sensitivities --------------------------------------------------
  pt <- sfs_kind_table(gs, groups, kc_ker)
  pt_nb <- sfs_kind_table(gs_nb, groups["pooled"], kc_ker, contrasts = FALSE)
  sens <- rbind(
    data.table::data.table(check = "no singletons", sfs_kind_table(gs, groups["pooled"], kc_ker, min_count = 2L)),
    data.table::data.table(check = "misorientation fixed at 0.01", sfs_kind_table(gs, groups["pooled"], kc_ker, eps = 0.01)))
  # Ancestors misread more often for some kinds of change than for others (2027-01-02).
  # One free rate per kind, with its own bootstrap; then, because a rate that differs by
  # direction cannot be told from a force, a grid: extra G/C>A/T transitions read as
  # A/T>G/C, in both site classes or at 4-fold sites only. The grid says how large that
  # share must be to remove the difference between 4-fold sites and introns.
  kc_two <- gs[c("4-fold sites", "Introns")]
  pt_ek <- sfs_kind_table(kc_two, groups["pooled"], kc_ker, eps_per_kind = TRUE)
  bt_ek <- sfs_kind_bootstrap(kc_two, groups["pooled"], kc_ker, universe, attr(pt_ek, "starts"), B = min(kc_B, 200L),
                              cores = pipeline_n_cores, seed = 19000L, eps_per_kind = TRUE)
  summ_ek <- sfs_kind_summarize(pt_ek, bt_ek)
  data.table::fwrite(summ_ek, "./results/sfs_kind_of_change_misorientation_per_kind.csv")
  kc_eps <- function(extra) function(cls) {
    a <- substr(cls, 1, 1); d <- substr(cls, 3, 3)
    0.005 + extra * (paste0(a, d) %in% c("CT", "GA"))
  }
  grid <- data.table::rbindlist(lapply(c(0, 0.01, 0.02, 0.03, 0.05, 0.08), function(x) {
    f <- function(s, e) sfs_kind_table(kc_two[s], groups["pooled"], kc_ker, eps = kc_eps(e))[group == "all genes", .(kind, gamma)]
    z <- Reduce(function(u, v) merge(u, v, by = "kind"), list(f("4-fold sites", x), f("Introns", x), f("Introns", 0)))
    data.table::setnames(z, c("kind", "fourfold", "intron_same", "intron_0"))
    z[, .(extra_misread = x, kind, both_classes = fourfold - intron_same, fourfold_only = fourfold - intron_0)]
  }))
  data.table::fwrite(grid, "./results/sfs_kind_of_change_misorientation_grid.csv")
  print(data.table::dcast(grid[kind %in% c("ts_CpG", "ts_other", "ts_minus_tv_other")], extra_misread ~ kind, value.var = c("both_classes", "fourfold_only")), digits = 2)
  for (k in c("ts_CpG", "ts_other", "tv_CpG", "tv_other", "ts_minus_tv_other"))
    with(summ_ek[group == "all genes" & site_class == "Introns" & kind == k],
         cub_report(sprintf("SFS force difference (%s), 4-fold minus Introns, one misorientation rate per kind", k), diff, diff_lo, diff_hi))
  data.table::fwrite(sens, "./results/sfs_kind_of_change_sensitivity.csv")

  # C over G by expression: the preference gene conversion cannot produce (2027-01-02) ------
  # (stage 20 finds it in codon composition at high expression)
  ex2 <- list(expression = rbind(groups$expression, gmeta[E > stats::quantile(E, 1/3) & E <= stats::quantile(E, 0.9), .(Gene, group = "33-90%")]))
  pt_cg <- sfs_kind_table(kc_two, ex2, kc_ker, design = sfs_allele_design, contrasts = FALSE)
  bt_cg <- sfs_kind_bootstrap(kc_two, ex2, kc_ker, universe, attr(pt_cg, "starts"), B = kc_B, cores = pipeline_n_cores,
                              seed = 19000L, design = sfs_allele_design, contrasts = FALSE)
  summ_cg <- sfs_kind_summarize(pt_cg, bt_cg)
  data.table::fwrite(summ_cg, "./results/sfs_C_over_G_by_expression.csv")
  w <- data.table::dcast(bt_cg[kind == "C_over_G"], rep_id ~ group + site_class, value.var = "gamma", sep = "|")
  w0 <- data.table::dcast(pt_cg[kind == "C_over_G"], . ~ group + site_class, value.var = "gamma", sep = "|")
  top_minus_bulk <- function(z, s) z[[paste0("top 10%|", s)]] - z[[paste0("33-90%|", s)]]
  for (s in c("4-fold sites", "Introns")) { q <- stats::quantile(top_minus_bulk(w, s), c(0.025, 0.975), na.rm = TRUE)
    cub_report(sprintf("SFS C over G, top 10%% minus 33-90%%, %s", s), top_minus_bulk(w0, s), q[[1]], q[[2]]) }
  q <- stats::quantile(top_minus_bulk(w, "4-fold sites") - top_minus_bulk(w, "Introns"), c(0.025, 0.975), na.rm = TRUE)
  cub_report("SFS C over G, top 10% minus 33-90%, 4-fold minus Introns", top_minus_bulk(w0, "4-fold sites") - top_minus_bulk(w0, "Introns"), q[[1]], q[[2]])
  for (i in which(summ_cg$kind == "C_over_G")) with(summ_cg[i], cub_report(sprintf("SFS C over G, %s, %s", site_class, group), gamma, lo, hi))
  print(summ_cg[kind == "C_over_G", .(group, site_class, v = sprintf("%.2f [%.2f, %.2f]", gamma, lo, hi))])
  rm(kc_two, pt_ek, bt_ek, summ_ek, kc_eps, grid, ex2, pt_cg, bt_cg, summ_cg, w, w0, q, top_minus_bulk, k, s)

  # gene bootstrap -----------------------------------------------------------------------
  t0 <- Sys.time()
  bt <- sfs_kind_bootstrap(gs, groups, kc_ker, universe, attr(pt, "starts"), B = kc_B, cores = pipeline_n_cores, seed = 19000L)
  bt_nb <- sfs_kind_bootstrap(gs_nb, groups["pooled"], kc_ker, universe, attr(pt_nb, "starts"), B = kc_B,
                              cores = pipeline_n_cores, seed = 19000L, contrasts = FALSE)
  cat(sprintf("[19] %d bootstrap replicates in %.1f min\n", kc_B, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  summ <- sfs_kind_summarize(pt, bt)
  summ_nb <- sfs_kind_summarize(pt_nb, bt_nb)
  data.table::fwrite(summ, "./results/sfs_kind_of_change_summary.csv")
  data.table::fwrite(summ_nb[grepl("^ts_", kind)], "./results/sfs_transitions_by_neighboring_base.csv")
  data.table::fwrite(bt, "./results/sfs_kind_of_change_bootstrap.csv")
  print(data.table::dcast(summ[group == "all genes"][, v := sprintf("%.2f [%.2f, %.2f]", gamma, lo, hi)],
                          factor(kind, c(.kind_levels, names(.kind_contrasts))) ~ site_class, value.var = "v"))

  # key numbers -----------------------------------------------------------------------------
  lab <- c(.kind_labels, .kind_contrasts)
  for (i in which(!is.na(summ$gamma))) {
    r <- summ[i]
    # strata: the strong-over-weak kinds and the C<->G contrast only (all are in the summary table)
    if (r$grouping != "pooled" && (!r$site_class %in% c("4-fold sites", "Introns") ||
                                   !r$kind %in% c(.kind_levels[1:4], "CpG_effect_CG"))) next
    cub_report(sprintf("SFS force (%s), %s, %s: %s", lab[[r$kind]], r$site_class, r$grouping, r$group), r$gamma, r$lo, r$hi,
               note = if (is.na(r$kind_snps)) "" else sprintf("%d SNPs", as.integer(r$kind_snps)))
    if (r$grouping == "pooled" && !is.na(r$diff))
      cub_report(sprintf("SFS force difference (%s), 4-fold minus %s: %s", lab[[r$kind]], r$site_class, r$group), r$diff, r$diff_lo, r$diff_hi)
  }
  for (i in which(grepl("^ts_", summ_nb$kind) & summ_nb$group == "all genes" & !is.na(summ_nb$gamma)))
    cub_report(sprintf("SFS force, %s changes, %s base %s, %s", if (grepl("next", summ_nb$kind[i])) "C<->T" else "G<->A",
                       if (grepl("next", summ_nb$kind[i])) "next" else "previous", sub("^ts_(next|prev)", "", summ_nb$kind[i]),
                       summ_nb$site_class[i]), summ_nb$gamma[i], summ_nb$lo[i], summ_nb$hi[i])

  # figures (no titles; legend order pinned) ---------------------------------------------------
  sc_cols <- c("4-fold sites" = "#2C7FB8", "Introns" = "gray45", "Splice-proximal introns" = "#7570B3",
               "5' UTR" = "#D95F02", "3' UTR" = "#E6AB02")
  kc_panel <- function(d, xvar, xlab, facet = NULL) {
    d <- data.table::copy(d)[!is.na(gamma)]
    d[, site_class := factor(site_class, names(sc_cols))]
    p <- ggplot2::ggplot(d, ggplot2::aes(.data[[xvar]], gamma, colour = site_class)) +
      ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "gray60") +
      ggplot2::geom_pointrange(ggplot2::aes(ymin = lo, ymax = hi), position = ggplot2::position_dodge(0.6), size = 0.3) +
      ggplot2::scale_colour_manual(values = sc_cols, name = NULL, drop = TRUE, guide = ggplot2::guide_legend(order = 1)) +
      ggplot2::labs(x = xlab, y = "Force on the favored allele, 4Ns") + theme_custom() +
      ggplot2::theme(legend.position = "top", axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
    if (!is.null(facet)) p <- p + ggplot2::facet_wrap(facet, nrow = 1)
    p
  }
  dir.create("./results/figure_panels", showWarnings = FALSE, recursive = TRUE)
  d <- summ[group == "all genes" & kind %in% .kind_levels][, x := factor(.kind_labels[kind], .kind_labels)]
  ggplot2::ggsave("./results/figure_panels/FigK_A_sfs_force_by_kind_of_change.pdf", kc_panel(d, "x", NULL), width = 7.5, height = 4.8)
  ws <- .kind_levels[1:4]
  d <- summ[grouping == "exons" & kind %in% ws & site_class %in% c("4-fold sites", "Introns")]
  d[, `:=`(x = factor(group, c("1", "2-4", "5-12", "13+")), kind_f = factor(.kind_labels[kind], .kind_labels[ws]))]
  ggplot2::ggsave("./results/figure_panels/FigK_B_sfs_force_by_kind_and_exon_count.pdf", kc_panel(d, "x", "CDS exons", ~kind_f), width = 10, height = 4)
  d <- summ[grouping == "expression" & kind %in% ws & site_class %in% c("4-fold sites", "Introns")]
  d[, `:=`(x = factor(group, c("lowest third", "middle third", "67-90%", "top 10%")), kind_f = factor(.kind_labels[kind], .kind_labels[ws]))]
  ggplot2::ggsave("./results/figure_panels/FigK_C_sfs_force_by_kind_and_expression.pdf", kc_panel(d, "x", "Expression (quantile of genes)", ~kind_f), width = 10, height = 4.4)
  d <- summ_nb[group == "all genes" & grepl("^ts_", kind)]
  d[, `:=`(x = factor(sub("^ts_(next|prev)", "", kind), c("A", "C", "G", "T")),
           side = factor(ifelse(grepl("next", kind), "C<->T, by next base", "G<->A, by previous base")))]
  ggplot2::ggsave("./results/figure_panels/FigK_D_sfs_transitions_by_neighboring_base.pdf", kc_panel(d, "x", "Neighboring base", ~side), width = 7, height = 4)

  rm(kc_m, kc_ker, kc_B, gmeta, universe, groups, gs, gs_nb, pt, pt_nb, sens, bt, bt_nb, summ, summ_nb, lab, r, i, nm, d, ws,
     sc_cols, kc_panel, t0)
}
rm(list = intersect(c("fourfold_sites", "div_sites_tab"), ls()))      # stage 20 uses control_meta
rm(ctx_files)
gc()
