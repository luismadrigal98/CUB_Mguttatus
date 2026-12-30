# 18) Joint site-frequency-spectrum model: 4-fold sites against non-coding controls ----
#
# The central test of the revision (Path B, 2026-12). src/sfs_joint_model.R fits, to
# the unfolded spectra of every class of change, a mutation input per class, a
# strong-over-weak force b (W = 0, G = b, C = b + c) and a C-over-G preference c,
# with per-frequency nuisance parameters for any distortion shared by all classes
# (demography, sampling, linked selection, allele-independent mapping effects) and a
# misorientation rate. Composition need not be at equilibrium.
#
# Site classes: 4-fold sites; introns of the same genes; and, when the mapping-control
# runs exist (pipeline/README.md, "Mapping controls"), 5' and 3' UTR exons minus any
# CDS and splice-proximal introns (31-150 bp from a splice site).
# Groupings: pooled (all, multi-exon, intronless, single-copy genes); genes binned on
# the C content of one half of their 4-fold sites, spectra from the other half (the
# S axis without circularity); CDS exon count; expression; exon count x expression;
# the expression tail. Sensitivities: no singletons, misorientation fixed at 0.005,
# no A<->T anchor; call-depth strata (descriptive only: intronic missingness depends
# on the allele carried). Gene bootstrap, paired across site classes:
# SFS_BOOT replicates (default 500).
# Needs from earlier stages: fourfold_sites, div_sites_tab, control_meta.

cub_require(exists("fourfold_sites") && exists("div_sites_tab") && exists("control_meta"),
            "stage 18 needs fourfold_sites, div_sites_tab and control_meta (stages 13-15)")
ipol_file <- "data/intron_polarized_sfs.csv"
cub_require(file.exists(ipol_file), paste(ipol_file, "is required (run_intronic_twostate.sh with OUTGROUPS)"))
gff_file <- "data/Mguttatusvar_IM767_887_v2.1.gene.gff3"
annot_file <- "data/Mguttatusvar_IM767_887_v2.1.annotation_info.txt"
mc_files <- c("5' UTR" = "data/mapping_controls/utr_polarized_sfs_utr5.csv",
              "3' UTR" = "data/mapping_controls/utr_polarized_sfs_utr3.csv",
              "Splice-proximal introns" = "data/mapping_controls/intron_junction_polarized_sfs.csv")

if (exists("fourfold_sites") && file.exists(ipol_file)) {
  sfs_m <- 100L
  sfs_ker <- sfs_kernel(sfs_m)
  sfs_B <- as.integer(Sys.getenv("SFS_BOOT", "500"))

  # gene metadata: S, expression, CDS exon count, single-copy flag ----------------
  exm <- gene_exon_counts(gff_file)
  gmeta <- merge(data.table::as.data.table(control_meta)[, .(Gene, E = Mean_Log10_Exp, S)], exm, by = "Gene")
  gmeta <- gmeta[!is.na(E)]
  an <- data.table::fread(annot_file, sep = "\t", quote = "")
  data.table::setnames(an, 1, "pacId")
  pan <- unique(an[, .(Gene = sub("^MgIM767\\.", "", locusName), sf = sub("^.* ", "", Panther))][sf != ""], by = "Gene")
  pan[, fam_size := .N, by = sf]
  gmeta[, single_copy := Gene %chin% pan[fam_size == 1L, Gene]]
  universe <- gmeta$Gene
  cat(sprintf("[18] genes: %d (intronless %.1f%%, single-copy %d)\n", nrow(gmeta),
              100 * gmeta[, mean(n_ex == 1)], gmeta[, sum(single_copy)]))

  # gene architecture: the S-expression relation within exon strata ---------------
  gmeta[, exon_bin := cut(n_ex, c(0, 1, 2, 4, 7, 12, Inf), labels = c("1", "2", "3-4", "5-7", "8-12", "13+"))]
  rk <- function(x) rank(x, na.last = "keep")
  gm <- gmeta[!is.na(S)]
  part <- stats::cor(stats::resid(stats::lm(rk(S) ~ rk(log10(n_ex)), gm)), stats::resid(stats::lm(rk(E) ~ rk(log10(n_ex)), gm)))
  arch <- gm[, .(genes = .N, median_expression = stats::median(E), mean_S = mean(S), pct_S_ge_1 = 100 * mean(S >= 1),
                 rho_S_expression = stats::cor(S, E, method = "spearman")), by = exon_bin][order(exon_bin)]
  data.table::fwrite(arch, "./results/gene_architecture_summary.csv")
  cub_report("architecture: intronless share of genes with S_Wright >= 1", gm[S >= 1, mean(n_ex == 1)],
             note = sprintf("%d of %d; %.3f of genes with S < 1", gm[S >= 1 & n_ex == 1, .N], gm[S >= 1, .N], gm[S < 1, mean(n_ex == 1)]))
  cub_report("architecture: Spearman S_Wright vs expression", stats::cor(gm$S, gm$E, method = "spearman"))
  cub_report("architecture: partial Spearman S_Wright vs expression | log exon count", part)
  cub_report("architecture: Spearman S_Wright vs CDS exon count", stats::cor(gm$S, gm$n_ex, method = "spearman"))
  print(arch)

  # GO terms of the S >= 1 class among multi-exon genes only (direct annotations) -
  go <- an[GO != "", .(Gene = sub("^MgIM767\\.", "", locusName), GO)]
  go <- go[, .(GO = unique(unlist(strsplit(paste(GO, collapse = " "), "[ ,]+")))), by = Gene][GO != ""]
  bg <- gm[Gene %chin% go$Gene]
  go_terms <- c("GO:0009538" = "photosystem I reaction center", "GO:0009522" = "photosystem I",
                "GO:0009765" = "photosynthesis, light harvesting", "GO:0015979" = "photosynthesis",
                "GO:0003735" = "structural constituent of ribosome", "GO:0006412" = "translation",
                "GO:0005315" = "phosphate transmembrane transporter activity", "GO:0008519" = "ammonium channel activity",
                "GO:0045735" = "nutrient reservoir activity", "GO:0004857" = "enzyme inhibitor activity")
  fisher_up <- function(gg, bb) {
    x <- matrix(c(gg[S >= 1, .N], gg[S < 1, .N], bb[S >= 1, .N] - gg[S >= 1, .N], bb[S < 1, .N] - gg[S < 1, .N]), 2)
    if (any(x < 0)) NA_real_ else stats::fisher.test(x, alternative = "greater")$p.value
  }
  go_chk <- data.table::rbindlist(lapply(names(go_terms), function(t) {
    g <- bg[Gene %chin% go[GO == t, Gene]]
    if (!nrow(g)) return(NULL)
    data.table::data.table(term = t, name = go_terms[[t]], genes = nrow(g), S_ge_1 = g[S >= 1, .N],
                           intronless = g[, sum(n_ex == 1)], intronless_S_ge_1 = g[S >= 1, sum(n_ex == 1)],
                           multi_exon_genes = g[n_ex > 1, .N], multi_exon_S_ge_1 = g[n_ex > 1 & S >= 1, .N],
                           p_all = fisher_up(g, bg), p_multi_exon = fisher_up(g[n_ex > 1], bg[n_ex > 1]))
  }))
  data.table::fwrite(go_chk, "./results/go_terms_multi_exon_check.csv")
  print(go_chk[, .(name, genes, S_ge_1, intronless, multi_exon_genes, multi_exon_S_ge_1,
                   p_all = signif(p_all, 2), p_multi_exon = signif(p_multi_exon, 2))])

  # site classes ------------------------------------------------------------------
  halves <- composition_halves(fourfold_sites, universe)
  sites <- list("4-fold sites" = sfs_sites_fourfold(fourfold_sites, div_sites_tab),
                "Introns" = sfs_sites_from_file(ipol_file))
  for (nm in names(mc_files)) {
    if (file.exists(mc_files[[nm]])) sites[[nm]] <- sfs_sites_from_file(mc_files[[nm]])
    else message(sprintf("[18] mapping control not found (%s): %s; run the cluster commands in pipeline/README.md",
                         nm, mc_files[[nm]]))
  }
  sites <- lapply(sites, function(s) s[Gene %chin% universe])
  for (nm in names(sites)) cat(sprintf("[18] %-24s %s polarized segregating sites in %d genes\n", nm,
                                       format(sum(sites[[nm]]$count), big.mark = ","), data.table::uniqueN(sites[[nm]]$Gene)))
  gs <- lapply(sites, sfs_gene_spectra, m = sfs_m)
  gs_half <- list("4-fold sites" = sfs_gene_spectra(sfs_sites_fourfold(fourfold_sites, div_sites_tab, keep = halves$half_b), m = sfs_m),
                  "Introns" = gs[["Introns"]])

  # groupings -----------------------------------------------------------------------
  q99 <- stats::quantile(gmeta$E, 0.99); q98 <- stats::quantile(gmeta$E, 0.98)
  gmeta[, expr_bin := as.character(expression_groups(E))]   # rank groups: 0.4-wide log bins leave 67 genes on top
  gmeta[, exon4 := data.table::fcase(n_ex == 1, "1", n_ex <= 4, "2-4", n_ex <= 8, "5-8", default = "9+")]
  gmeta[, expr3 := as.character(cut(rank(E) / .N, c(0, 0.44, 0.83, 1), include.lowest = TRUE, labels = c("low", "mid", "high")))]   # shares of genes below 0.8 and 1.6 on the CPM scale
  gmeta[, tail := data.table::fcase(E >= q99, "top 1%", E >= q98, "top 1-2%", default = "rest")]
  groups <- list(
    pooled = rbind(gmeta[, .(Gene, group = "all genes")], gmeta[n_ex > 1, .(Gene, group = "multi-exon genes")],
                   gmeta[n_ex == 1, .(Gene, group = "intronless genes")], gmeta[single_copy == TRUE, .(Gene, group = "single-copy genes")]),
    exons = gmeta[, .(Gene, group = as.character(exon_bin))],
    expression = gmeta[, .(Gene, group = expr_bin)],
    exon_x_expression = gmeta[, .(Gene, group = paste(exon4, expr3))],
    tail = gmeta[, .(Gene, group = tail)])
  groups_half <- list(composition = halves$bins[, .(Gene, group = as.character(bin))])

  # point estimates -------------------------------------------------------------------
  t0 <- Sys.time()
  pt <- rbind(sfs_fit_table(gs, groups, sfs_ker), sfs_fit_table(gs_half, groups_half, sfs_ker))
  pairs <- sfs_fit_table(gs, groups["pooled"], sfs_ker, model = "pairs")
  data.table::setnames(pairs, c("b", "c"), c("gWC", "gWG"))     # free-pairs model: gamma(W->C), gamma(W->G)
  sens <- rbind(
    data.table::data.table(check = "no singletons", sfs_fit_table(gs, groups["pooled"], sfs_ker, min_count = 2L)),
    data.table::data.table(check = "misorientation fixed at 0.005", sfs_fit_table(gs, groups["pooled"], sfs_ker, eps = 0.005)),
    data.table::data.table(check = "no A<->T anchor", sfs_fit_table(gs, groups["pooled"], sfs_ker, drop_classes = c("AT", "TA"))))
  depth <- data.table::rbindlist(lapply(list("[100,150)" = c(100, 150), "[150,170)" = c(150, 170), "[170,200)" = c(170, 200)), function(r) {
    gsd <- lapply(sites[c("4-fold sites", "Introns")], function(s) sfs_gene_spectra(s[n >= r[1] & n < r[2]], m = sfs_m))
    sfs_fit_table(gsd, groups["pooled"], sfs_ker)
  }), idcol = "lines_called")
  cat(sprintf("[18] point estimates in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  data.table::fwrite(pt, "./results/sfs_joint_model_estimates.csv")
  data.table::fwrite(pairs, "./results/sfs_joint_model_pairs.csv")
  data.table::fwrite(sens, "./results/sfs_joint_model_sensitivity.csv")
  data.table::fwrite(depth, "./results/sfs_joint_model_by_call_depth.csv")

  # gene bootstrap, paired across site classes -----------------------------------------
  t0 <- Sys.time()
  bt <- rbind(sfs_bootstrap(gs, groups, sfs_ker, universe, B = sfs_B, cores = pipeline_n_cores, seed = 18000L),
              sfs_bootstrap(gs_half, groups_half, sfs_ker, universe, B = sfs_B, cores = pipeline_n_cores, seed = 18000L))
  cat(sprintf("[18] %d bootstrap replicates in %.1f min\n", sfs_B, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  data.table::fwrite(bt, "./results/sfs_joint_model_bootstrap.csv")
  summ <- sfs_summarise(pt, bt)
  data.table::fwrite(summ, "./results/sfs_joint_model_summary.csv")

  # key numbers -------------------------------------------------------------------------
  kr <- function(gn, g, sc, what = "b") {
    r <- summ[grouping == gn & group == g & site_class == sc]
    if (!nrow(r)) return(invisible())
    if (what == "b") cub_report(sprintf("SFS b, %s, %s: %s", sc, gn, g), r$b, r$b_lo, r$b_hi, note = sprintf("%d SNPs", r$snps))
    if (what == "c") cub_report(sprintf("SFS c, %s, %s: %s", sc, gn, g), r$c, r$c_lo, r$c_hi, note = sprintf("%d SNPs", r$snps))
    if (what == "diff" && !is.na(r$diff_lo))
      cub_report(sprintf("SFS b difference, 4-fold minus %s, %s: %s", sc, gn, g),
                 summ[grouping == gn & group == g & site_class == "4-fold sites", b] - r$b, r$diff_lo, r$diff_hi)
  }
  for (g in unique(groups$pooled$group)) for (sc in names(gs)) { kr("pooled", g, sc); kr("pooled", g, sc, "c"); if (sc != "4-fold sites") kr("pooled", g, sc, "diff") }
  for (gn in c("exons", "expression", "tail")) for (g in unique(summ[grouping == gn, group])) for (sc in c("4-fold sites", "Introns")) kr(gn, g, sc)
  for (g in unique(summ[grouping == "tail", group])) kr("tail", g, "4-fold sites", "c")
  for (g in unique(summ[grouping == "composition", group])) for (sc in c("4-fold sites", "Introns")) kr("composition", g, sc)
  pw <- pairs[grouping == "pooled" & group == "multi-exon genes"]
  for (i in seq_len(nrow(pw))) cub_report(sprintf("SFS pairs model gamma(W->C), %s, multi-exon genes", pw$site_class[i]), pw$gWC[i],
                                          note = sprintf("gamma(W->G) %.3f", pw$gWG[i]))
  for (i in seq_len(nrow(sens))) if (sens$group[i] == "multi-exon genes")
    cub_report(sprintf("SFS b sensitivity (%s), %s, multi-exon genes", sens$check[i], sens$site_class[i]), sens$b[i])

  # A/T changes: theta_pi / theta_W at 4-fold sites and in introns, by expression -------
  # (are A<->T changes a neutral control? Introns share the genes' linkage and demography)
  a_n <- function(n) vapply(n, function(x) sum(1 / seq_len(x - 1)), numeric(1))
  th_ratio <- function(n, k, w) sum(w * 2 * k * (n - k) / (n * (n - 1))) / sum(w / a_n(n))
  at4 <- merge(data.table::as.data.table(fourfold_sites)[Type == "A/T" & n >= 100, .(Gene, n, k = pmin(A, T))][k > 0],
               gmeta[, .(Gene, expr_bin)], by = "Gene")
  atI <- merge(data.table::fread(ipol_file)[Kind == "S" & paste0(anc, der) %chin% c("AT", "TA") & n >= 100,
                                            .(Gene = as.character(Gene), n = as.integer(n), k = as.integer(k), count)],
               gmeta[, .(Gene, expr_bin)], by = "Gene")
  at_tab <- rbind(at4[, .(site_class = "4-fold sites", sites = .N, theta_ratio = th_ratio(n, k, 1)), by = expr_bin],
                  atI[, .(site_class = "Introns", sites = sum(count), theta_ratio = th_ratio(n, k, count)), by = expr_bin])
  at_tab[, expr_bin := factor(expr_bin, levels = levels(expression_groups(gmeta$E)))]
  data.table::setorder(at_tab, site_class, expr_bin)
  data.table::fwrite(at_tab, "./results/at_theta_ratio_by_expression.csv")
  for (i in seq_len(nrow(at_tab))) cub_report(sprintf("A/T theta_pi/theta_W, %s, expression %s", at_tab$site_class[i], at_tab$expr_bin[i]),
                                              at_tab$theta_ratio[i], note = sprintf("%d sites", at_tab$sites[i]))

  # figures (no titles; legend order pinned) ----------------------------------------------
  sc_cols <- c("4-fold sites" = "#2C7FB8", "Introns" = "gray45", "Splice-proximal introns" = "#7570B3",
               "5' UTR" = "#D95F02", "3' UTR" = "#E6AB02")
  pd <- summ[site_class %in% names(sc_cols)]
  pd[, site_class := factor(site_class, names(sc_cols))]
  panel <- function(gn, xlab, lev = NULL) {
    d <- pd[grouping == gn]
    if (!is.null(lev)) d[, group := factor(group, lev)]
    ggplot2::ggplot(d, ggplot2::aes(group, b, colour = site_class)) +
      ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "gray60") +
      ggplot2::geom_pointrange(ggplot2::aes(ymin = b_lo, ymax = b_hi), position = ggplot2::position_dodge(0.5), size = 0.3) +
      ggplot2::scale_colour_manual(values = sc_cols, name = NULL, drop = TRUE,
                                   guide = ggplot2::guide_legend(order = 1, nrow = 2)) +
      ggplot2::labs(x = xlab, y = "Strong-over-weak force, b = 4Ns") +
      theme_custom() + ggplot2::theme(legend.position = "top", axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  }
  dir.create("./results/figure_panels", showWarnings = FALSE)
  pa <- panel("pooled", NULL, c("all genes", "multi-exon genes", "intronless genes", "single-copy genes"))
  pb <- panel("composition", "Gene bin by C content of half of its 4-fold sites", paste0("Q", 1:6))
  pc <- panel("exons", "CDS exons", c("1", "2", "3-4", "5-7", "8-12", "13+"))
  pe <- panel("expression", "Genes by expression rank", levels(expression_groups(gmeta$E)))
  ggplot2::ggsave("./results/figure_panels/Fig8A_sfs_b_pooled_controls.pdf", pa, width = 6, height = 4)
  ggplot2::ggsave("./results/figure_panels/Fig8B_sfs_b_by_composition_split_half.pdf", pb, width = 6, height = 4)
  ggplot2::ggsave("./results/figure_panels/Fig8C_sfs_b_by_exon_count.pdf", pc, width = 6, height = 4)
  ggplot2::ggsave("./results/figure_panels/Fig8D_sfs_b_by_expression.pdf", pe, width = 6, height = 4)
  if (file.exists("./results/pi_intron_vs_4fold_by_expression_category.csv")) {
    pr <- data.table::fread("./results/pi_intron_vs_4fold_by_expression_category.csv")
    pr[, Sequence := factor(Sequence, c("4-fold sites", "Introns"))]
    p7 <- ggplot2::ggplot(pr, ggplot2::aes(Exp_cat, rel_to_bulk, colour = Sequence)) +
      ggplot2::geom_hline(yintercept = 1, linetype = 2, colour = "gray60") +
      ggplot2::geom_line() + ggplot2::geom_point() +
      ggplot2::scale_colour_manual(values = c("4-fold sites" = "#2C7FB8", "Introns" = "gray45"), name = NULL,
                                   guide = ggplot2::guide_legend(order = 1)) +
      ggplot2::labs(x = expression("Expression level category (log"[10] * ")"), y = expression(pi * " relative to the bulk of genes")) +
      theme_custom() + ggplot2::theme(legend.position = "top")
    ggplot2::ggsave("./results/figure_panels/Fig7C_pi_4fold_vs_intron_by_expression.pdf", p7, width = 5.5, height = 4)
  }

  rm(exm, gmeta, an, pan, gm, part, arch, go, bg, go_terms, go_chk, halves, sites, gs, gs_half, groups, groups_half,
     pt, pairs, sens, depth, bt, summ, pd, pa, pb, pc, pe, q99, q98, sfs_ker, universe, pw,
     sfs_m, sfs_B, rk, kr, panel, fisher_up, sc_cols, t0)
  pt_at <- ggplot2::ggplot(at_tab, ggplot2::aes(expr_bin, theta_ratio, colour = site_class, group = site_class)) +
    ggplot2::geom_hline(yintercept = 1, linetype = 2, colour = "gray60") + ggplot2::geom_line() + ggplot2::geom_point() +
    ggplot2::scale_colour_manual(values = c("4-fold sites" = "#2C7FB8", "Introns" = "gray45"), name = NULL,
                                 guide = ggplot2::guide_legend(order = 1)) +
    ggplot2::labs(x = "Genes by expression rank", y = expression(theta[pi] / theta[W] * ", A/T sites")) +
    theme_custom() + ggplot2::theme(legend.position = "top")
  ggplot2::ggsave("./results/figure_panels/FigS_at_theta_ratio_4fold_vs_intron.pdf", pt_at, width = 5.5, height = 4)
  rm(list = intersect(c("pr", "p7"), ls()))
  rm(a_n, th_ratio, at4, atI, at_tab, pt_at)
}
# fourfold_sites, div_sites_tab and control_meta stay alive for stage 19, which removes them.
rm(ipol_file, gff_file, annot_file, mc_files)
gc()
