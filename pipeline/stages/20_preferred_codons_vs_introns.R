# 20) Preferred codons and codon preference against the introns of the same genes ----
#
# Stage 05 finds the preferred codons from expression. This stage asks three questions
# without that step (src/preferred_from_introns.R; de Oliveira et al. 2021 is the
# criticism it answers):
#   (a) which codon of each family is used more than introns of the same genes predict,
#       given the two neighboring bases? Expression is not used. Agreement in base class
#       (C/G against A/T) is expected whenever third positions are richer in G and C than
#       introns, so the exact codon, C or G, is the informative part. Two more nulls: 3' UTRs,
#       and the equilibrium of mutation rates read from rare intron polymorphisms.
#   (b) does the preference over introns change with expression? Introns share a gene's
#       mutation, recombination and chromatin. The G+C that introns predict is flat across
#       expression, but their C/G ratio is not (it falls), so the shift is also given as
#       observed and expected parts. UTRs are the control for what separates exons, and not
#       codons, from introns; 5' UTRs do move toward C at high expression. Top genes against
#       the bulk, also with the bulk reweighted to their exon numbers and CDS lengths, and
#       without CpG contexts.
#   (c) how much of the change of codon usage with expression do mutation rates explain?
#       The rates are measured at the same codons of the same genes, from synonymous
#       variants at frequency <= 10% (and <= 3%) in the 187 lines. What is left over is the
#       part that needs something else, selection on codons being the candidate. The same
#       base change beside the same bases in two-fold and four-fold families is one of the
#       contrasts; without the measured rates it does not exclude mutation.
# These are long-term compositions: they do not date the selection, and (c) accounts for the
# mutation rates of today, not for any rate the genes may have had before.
# No outgroup is used. Needs control_meta (stage 13), data/all_chromosomes.codon_frequencies.txt
# and results/preferred_codon_detection_by_family.csv (stage 05).

if (!exists("control_meta")) {
  ck17 <- file.path("results", "checkpoints", "after_17.rds")
  if (file.exists(ck17)) {
    ck17 <- readRDS(ck17)
    .check_data_version(ck17, "after_17.rds")
    list2env(ck17$objects["control_meta"], envir = globalenv())
    message("[20] expression taken from the checkpoint after stage 17")
  }
  rm(ck17)
}
cub_require(exists("control_meta"), "stage 20 needs control_meta (stage 13)")
cub_require(file.exists("data/all_chromosomes.codon_frequencies.txt"), "stage 20 needs the codon counts of the 187 lines")
cub_require(file.exists("./results/preferred_codon_detection_by_family.csv"), "stage 20 needs the calls of stage 05")

{
  ip_B <- as.integer(Sys.getenv("INTRON_BOOT", "500"))
  ip_E <- data.table::as.data.table(control_meta)[!is.na(Mean_Log10_Exp), .(Gene, E = Mean_Log10_Exp)]
  ip_E <- merge(ip_E, gene_exon_counts("data/Mguttatusvar_IM767_887_v2.1.gene.gff3"), by = "Gene")
  ip_E[, `:=`(r = rank(E) / .N, expr5 = expression_groups(E))]
  ip_E[, fine := cut(r, c(0, 1:9 / 10, 0.95, 0.98, 0.99, 1))]

  ip_ctx <- third_position_contexts("data/Mguttatusvar_IM767_887_v2.1.gene.gff3",
                                    Biostrings::readDNAStringSet("data/Mguttatusvar_IM767_887_v2.0.fa"), verbose = FALSE)
  ip_E <- ip_E[Gene %chin% rownames(ip_ctx$cds)]
  ip_E[, `:=`(intron_sites = rowSums(ip_ctx$intron)[Gene], codons = rowSums(attr(ip_ctx$cds, "codons"))[Gene])]
  ip_g <- ip_E[intron_sites >= 200]                     # genes with enough intron to be their own reference
  C <- ip_ctx$cds[ip_g$Gene, ]; I <- ip_ctx$intron[ip_g$Gene, ]
  ip_gc <- rowSums(I[, substr(colnames(I), 2, 2) %in% c("C", "G")]) / rowSums(I)
  ip_st <- cut(rank(ip_gc, ties.method = "first"), 20, labels = FALSE)   # genes compared within 20 classes of intron GC
  cat(sprintf("[20] %d genes, %d with at least 200 intron sites; %s codons, %s intron sites\n", nrow(ip_E), nrow(ip_g),
              format(sum(C), big.mark = ","), format(sum(I), big.mark = ",")))

  # (a) calls ---------------------------------------------------------------------------
  ip_all <- intron_preferred_codons(C, I, ip_st, B = ip_B)
  ip_ncg <- intron_preferred_codons(C, I, ip_st, B = ip_B, contexts = "no_CpG")
  ip_top1 <- function(Cm, Im, st = rep(1, nrow(Cm)))
    intron_preference(expected_codon_counts(Cm, Im, st))[, .(Codon = Codon[which.max(S)]), by = Family]
  U <- ip_ctx$utr3[ip_g$Gene, ]; ok3 <- rowSums(U) >= 100
  calls <- data.table::fread("./results/preferred_codon_detection_by_family.csv")[, .(Family, Expression_Codon = Preferred_Codon, Expression_Call = Call)]
  calls <- merge(calls, ip_all$families, by = "Family")
  calls[, Same_codon := Intron_Codon == Expression_Codon]
  calls[, UTR3_Codon := ip_top1(C[ok3, ], U[ok3, ])[match(calls$Family, Family), Codon]]
  ip_pool <- function(M) matrix(colSums(M), 1, dimnames = list("pooled", colnames(M)))
  if (file.exists("data/context/intron_polarized_sfs.csv"))
    calls[, Mutation_Codon := ip_top1(ip_pool(C), mutation_only_expectation("data/context/intron_polarized_sfs.csv"))[match(calls$Family, Family), Codon]]
  ip_hi <- ip_g$r > 0.98
  calls[, Top2_Codon := ip_top1(ip_pool(C[ip_hi, ]), ip_pool(I[ip_hi, ]))[match(calls$Family, Family), Codon]]
  no_int <- setdiff(ip_E[n_ex == 1, Gene], ip_g$Gene)
  calls[, Intronless_Codon := ip_top1(ip_pool(ip_ctx$cds[no_int, ]), ip_pool(I))[match(calls$Family, Family), Codon]]
  data.table::fwrite(calls, "./results/preferred_codons_vs_introns.csv")
  data.table::fwrite(rbind(data.table::data.table(contexts = "all", ip_all$codons), data.table::data.table(contexts = "no CpG", ip_ncg$codons)),
                     "./results/codon_preference_vs_introns.csv")
  data.table::fwrite(ip_ncg$families, "./results/preferred_codons_vs_introns_no_CpG.csv")
  print(calls[, .(Family, Expression_Codon, Intron_Codon, Same_codon, UTR3_Codon, Top2_Codon, Margin = round(Margin, 2),
                  GC_over_AT = round(GC_over_AT, 2), C_over_G = round(C_over_G, 2))])
  called <- calls[Expression_Call == "preferred"]; both <- called[!is.na(C_over_G)]
  cub_report("intron check: families whose codon is the one called from expression", sum(called$Same_codon), note = sprintf("of %d", nrow(called)))
  cub_report("intron check: the same, four-fold families only (C or G)", sum(both$Same_codon), note = sprintf("of %d", nrow(both)))
  cub_report("intron check: families with a C/G-ending codon above every A/T-ending one (interval above 0)", sum(calls$GC_over_AT_lo > 0), note = sprintf("of %d", nrow(calls)))

  # (b) by expression ---------------------------------------------------------------------
  ip_sites <- list("Codons" = C, "3' UTR" = noncoding_as_fourfold(U), "5' UTR" = noncoding_as_fourfold(ip_ctx$utr5[ip_g$Gene, ]))
  by_expr <- data.table::rbindlist(lapply(names(ip_sites), function(s) data.table::rbindlist(lapply(c("all", "no_CpG"), function(cx)
    data.table::rbindlist(lapply(c(groups = "expr5", fine = "fine"), function(v)
      data.table::data.table(sites = s, contexts = cx, preference_by_group(ip_sites[[s]], I, ip_g[[v]], B = ip_B, contexts = cx))), idcol = "grouping")))))
  by_expr <- by_expr[is.finite(estimate)]                # two-fold measures do not exist for UTRs
  data.table::fwrite(by_expr, "./results/codon_preference_vs_introns_by_expression.csv")

  hi <- which(ip_g$r > 0.98); mid <- which(ip_g$r > 0.9 & ip_g$r <= 0.98); low <- which(ip_g$r <= 1 / 3); bulk <- which(ip_g$r > 1 / 3 & ip_g$r <= 0.9)
  k_ex <- as.character(cut(ip_g$n_ex, c(0, 1, 2, 3, 4, 6, 9, 14, Inf))); k_len <- as.character(cut(ip_g$codons, c(0, 100, 150, 200, 250, 300, 400, 500, 700, 1000, Inf)))
  k_both <- paste(cut(ip_g$n_ex, c(0, 2, 4, 7, Inf)), cut(ip_g$codons, c(0, 150, 250, 400, 700, Inf)))
  cmp <- list(list("top 2%", "none", hi, NULL, "all"), list("top 2%", "CDS exons", hi, k_ex, "all"), list("top 2%", "CDS length", hi, k_len, "all"),
              list("top 2%", "exons and length", hi, k_both, "all"), list("top 2%", "exons and length", hi, k_both, "no_CpG"),
              list("90-98%", "exons and length", mid, k_both, "all"), list("lowest third", "none", low, NULL, "all"), list("lowest third", "exons and length", low, k_both, "all"))
  shifts <- data.table::rbindlist(lapply(names(ip_sites), function(s) data.table::rbindlist(lapply(cmp, function(z)
    data.table::data.table(sites = s, genes = z[[1]], against = "33-90%", matched_on = z[[2]], contexts = z[[5]],
                           preference_shift(ip_sites[[s]], I, z[[3]], bulk, key = z[[4]], B = ip_B, contexts = z[[5]]))))))
  shifts <- shifts[is.finite(estimate)]
  data.table::fwrite(shifts, "./results/codon_preference_shift_top_vs_bulk.csv")
  show <- shifts[sites == "Codons" & !grepl("GC3", measure)][, v := sprintf("%.2f [%.2f, %.2f]", estimate, lo, hi)]
  print(data.table::dcast(show, factor(genes, unique(genes)) + factor(matched_on, unique(matched_on)) + contexts ~ measure, value.var = "v"))
  for (i in which(shifts$genes == "top 2%" & shifts$matched_on %in% c("none", "exons and length") & !grepl("GC3", shifts$measure)))
    with(shifts[i], cub_report(sprintf("preference over introns, %s, top 2%% minus 33-90%%, matched on %s, %s contexts: %s", sites, matched_on, contexts, measure),
                               estimate, lo, hi, note = sprintf("%d genes", genes_a)))
  for (i in which(by_expr$grouping == "groups" & by_expr$contexts == "all" & by_expr$measure %in% c("C_over_G_4fold", "C_over_G_observed", "C_over_G_expected", "GC3_expected", "GC3_observed")))
    with(by_expr[i], cub_report(sprintf("%s against introns, %s: %s", sites, group, measure), estimate, lo, hi, note = sprintf("%d genes", genes)))

  # (c) same base, same neighbors ------------------------------------------------------------
  # every gene counts here: introns are not used
  a <- which(ip_E$r > 0.98); b <- which(ip_E$r > 1 / 3 & ip_E$r <= 0.9); Ca <- ip_ctx$cds[ip_E$Gene, ]
  k_all <- paste(cut(ip_E$n_ex, c(0, 1, 2, 4, 7, Inf)), cut(ip_E$codons, c(0, 150, 250, 400, 700, Inf)))
  same_nb <- rbind(data.table::data.table(matched_on = "none", same_neighbor_shift(Ca, a, b, B = ip_B)),
                   data.table::data.table(matched_on = "exons and length", same_neighbor_shift(Ca, a, b, key = k_all, B = ip_B)))
  print(same_nb[matched_on == "none", .(pair, prev, Family, shift = sprintf("%.2f [%.2f, %.2f]", shift, lo, hi))])
  for (i in seq_len(nrow(same_nb)))
    with(same_nb[i], cub_report(sprintf("top 2%% minus 33-90%%, log %s after %s, matched on %s: %s", pair, prev, matched_on, Family), shift, lo, hi))

  data.table::fwrite(same_nb, "./results/same_neighbors_two_vs_four_fold.csv")

  # observed change, and the change predicted by the mutation rates at the same codons -------------
  ip_X <- rare_third_position_variants("data/all_chromosomes.codon_frequencies.txt", ip_E$Gene, max_freq = c(0.10, 0.03))
  ip_sets <- list("top 2%" = a, "90-98%" = which(ip_E$r > 0.9 & ip_E$r <= 0.98), "top 10%" = which(ip_E$r > 0.9))
  by_mut <- data.table::rbindlist(lapply(names(ip_X), function(mx) data.table::rbindlist(lapply(names(ip_sets), function(s)
    data.table::data.table(genes = s, max_freq = as.numeric(mx), usage_shift_vs_mutation(Ca, ip_X[[mx]], ip_sets[[s]], b, B = ip_B))))))
  data.table::fwrite(by_mut, "./results/codon_usage_shift_vs_mutation_rates.csv")
  print(by_mut[max_freq == 0.10, .(genes, measure, observed = sprintf("%.2f [%.2f, %.2f]", observed, observed_lo, observed_hi),
                                   predicted = sprintf("%.2f [%.2f, %.2f]", predicted, predicted_lo, predicted_hi),
                                   excess = sprintf("%.2f [%.2f, %.2f]", excess, excess_lo, excess_hi))])
  for (i in seq_len(nrow(by_mut))) for (n in c("observed", "predicted", "excess"))
    with(by_mut[i], cub_report(sprintf("%s minus 33-90%%, variants <= %g, %s: %s", genes, max_freq, measure, n),
                               get(n), get(paste0(n, "_lo")), get(paste0(n, "_hi"))))

  # figures (no titles) -------------------------------------------------------------------------
  dir.create("./results/figure_panels", showWarnings = FALSE, recursive = TRUE)
  ip_x <- ip_g[, .(E = mean(E)), by = .(group = as.character(fine))]
  d <- merge(by_expr[grouping == "fine" & contexts == "all" & measure %in% c("C_over_G_4fold", "GC_over_AT_4fold")], ip_x, by = "group")
  d[, `:=`(what = factor(measure, c("GC_over_AT_4fold", "C_over_G_4fold"), c("C or G over A or T", "C over G")),
           sites = factor(sites, c("Codons", "3' UTR", "5' UTR"), c("4-fold codons", "3' UTR", "5' UTR")))]
  p <- ggplot2::ggplot(d, ggplot2::aes(E, estimate, colour = sites)) + ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "gray60") +
    ggplot2::geom_line() + ggplot2::geom_pointrange(ggplot2::aes(ymin = lo, ymax = hi), size = 0.3) + ggplot2::facet_wrap(~what, nrow = 1) +
    ggplot2::scale_colour_manual(values = c("4-fold codons" = "#2C7FB8", "3' UTR" = "#E6AB02", "5' UTR" = "#D95F02"), name = NULL) +
    ggplot2::labs(x = "Mean expression, log10(FPKM + 1)", y = "Log odds against introns\nof the same genes") + theme_custom() +
    ggplot2::theme(legend.position = "top", axis.text.x = ggplot2::element_text(angle = 0, hjust = 0.5))
  ggplot2::ggsave("./results/figure_panels/FigP_A_preference_over_introns_by_expression.pdf", p, width = 8, height = 4)
  d <- data.table::melt(by_mut[max_freq == 0.10 & genes != "top 10%" & !grepl("after", measure)], id.vars = c("genes", "measure"),
                        measure.vars = list(est = c("observed", "predicted", "excess"), lo = c("observed_lo", "predicted_lo", "excess_lo"), hi = c("observed_hi", "predicted_hi", "excess_hi")))
  d[, `:=`(part = factor(variable, 3:1, c("Not explained", "Predicted by mutation rates", "Observed")), genes = factor(genes, c("90-98%", "top 2%"), c("90-98% of expression", "Top 2% of expression")),
           measure = factor(measure, c("C over G, four-fold families", "C over T, two-fold families", "G over A, two-fold families", "Same neighbors, mean of the four"),
                            c("C over G,\nfour-fold", "C over T,\ntwo-fold", "G over A,\ntwo-fold", "Same neighbors,\ntwo- minus four-fold")))]
  p <- ggplot2::ggplot(d, ggplot2::aes(est, part, colour = part)) + ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "gray60") +
    ggplot2::geom_pointrange(ggplot2::aes(xmin = lo, xmax = hi), size = 0.4, show.legend = FALSE) + ggplot2::facet_grid(genes ~ measure) +
    ggplot2::scale_colour_manual(values = c("Observed" = "#2C7FB8", "Predicted by mutation rates" = "gray50", "Not explained" = "#D95F02")) +
    ggplot2::labs(x = "Change in log ratio from genes at 33-90% of expression", y = NULL) + theme_custom() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 0, hjust = 0.5))
  ggplot2::ggsave("./results/figure_panels/FigP_B_codon_usage_shift_vs_mutation.pdf", p, width = 10, height = 4.5)
  d <- data.table::copy(ip_all$codons)[, base := substr(Codon, 3, 3)]
  p <- ggplot2::ggplot(d, ggplot2::aes(Family, S, colour = base)) + ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "gray60") +
    ggplot2::geom_pointrange(ggplot2::aes(ymin = S_lo, ymax = S_hi), size = 0.35) +
    ggplot2::geom_point(data = d[Codon %chin% called$Expression_Codon], shape = 1, size = 4, colour = "black") +
    ggplot2::scale_colour_manual(values = nucleotide_palette("DNA"), name = "Third base") +
    ggplot2::labs(x = NULL, y = "Preference over introns (log scale)") + theme_custom() + ggplot2::theme(legend.position = "top")
  ggplot2::ggsave("./results/figure_panels/FigP_C_codon_preference_over_introns.pdf", p, width = 9, height = 4.2)

  rm(list = intersect(c("C", "I", "U", "Ca", "a", "b", "d", "p", "i", "hi", "mid", "low", "bulk", "cmp", "show", "ok3", "calls", "called", "both", "no_int",
                        "by_expr", "shifts", "same_nb", "by_mut", "k_ex", "k_len", "k_both", "k_all"), ls()))
  rm(list = ls(pattern = "^ip_"))
}
rm(list = intersect("control_meta", ls()))
gc()
