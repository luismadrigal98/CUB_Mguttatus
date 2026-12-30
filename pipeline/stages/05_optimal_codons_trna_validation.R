## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
## RESULTS 4 — Candidate optimal codons; selection acts only on the elite
##   Produces:
##     Codon share across the expression range, by family
##                (`codon_share_expression_regimes.pdf`) 
##                Every point here is an observed pooled share.
##     Regime contrast per codon, with 95% CIs
##                (`preferred_codon_regime_contrast.pdf`)
##     Candidate optimal codons by family
##                (`preferred_codon_detection_by_family.csv`)
##     Per-codon detail, elite-vs-bulk contrast, ROC concordance
##                (`preferred_codon_detection_per_codon.csv`,
##                 `preferred_codon_elite_vs_bulk.csv`,
##                 `preferred_codon_concordance_vs_ROC.csv`)
##
##   SUPPLEMENTARY (AnaCoDa is archived upstream; retained as a cross-check):
##     Intron / intergenic stationary nucleotide frequencies
##                (`Mguttatus_intron_derived_dM.csv`, `Mguttatus_intergenic_derived_dM.csv`)
##     S_ROC / L_ROC translational-load axis (Section 8.3)
##   The AnaCoDa MCMC fit is run externally (see comments at lines 919–933 of
##   full_analysis.R); this script reads the saved posterior summaries.
## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

## *****************************************************************************
## 8) Optimal-codon detection and selection coefficients ----
## _____________________________________________________________________________

# 8.2) Candidate optimal codons — expression-regime detection (PRIMARY) ----
#
# This replaces the former AnaCoDa call `which.min(Delta_eta)`.  The rationale
# is documented in full at the top of src/detect_preferred_codons.R; in brief:
#
#   * Codon share is not monotone in expression.  GC3-ending codons decline
#     steadily across the drift-dominated bulk of genes and reverse sharply in
#     the extreme upper tail, where Ns is large enough for selection on codon
#     usage to be effective.  A single linear expression slope averages the two
#     regimes and returns the drift answer (T-ending codons), which is a
#     statement about mutation bias, not optimality.
#   * The optimal codon is therefore identified by the REGIME CONTRAST: the
#     derivative of a smooth fit at the 99th expression percentile minus the
#     derivative at the median, tested against the joint model covariance.
#     A codon qualifies when its trajectory bends upward specifically where
#     selection becomes effective.
#   * GC12 (non-degenerate positions) controls regional base composition, so a
#     codon cannot be called preferred merely because its gene sits in a
#     GC-rich neighbourhood.  This is what separates codon preference from
#     GC-biased gene conversion.  The call is near-invariant to dropping it
#     (20/21 families unchanged), which is itself the answer to that referee
#     concern.
#
# Note this is the same quantity ROC-SEMPPR reports (which codon wins as
# phi -> infinity), estimated on the scale of the data instead of by
# extrapolating a sigmoid beyond the observed phi range.

preferred_detection <- detect_preferred_codons(
  codon_counts    = codon_usage,
  gene_meta       = integrated_data,
  genetic_code    = genetic_code_dna_long,
  expression_var  = "Mean_Log10_Exp",   # standalone trend; see project convention
  composition_var = "GC12",
  tail_quantile   = 0.99,
  bulk_quantile   = 0.50,
  verbose         = FALSE
)

# Leading codon against its best rival of the other base class (C/G vs A/T) ----
preferred_head_to_head <- separate_base_class(
  preferred_detection$codon_table, codon_usage, integrated_data, genetic_code_dna_long,
  expression_var = "Mean_Log10_Exp", composition_var = "GC12", tail_quantile = 0.99, bulk_quantile = 0.50)
data.table::fwrite(preferred_head_to_head, "./results/preferred_codon_head_to_head.csv")
with(preferred_head_to_head, for (i in which(!Separated_from_other_class))
  cat(sprintf("[Preferred codons] %s: %s not separated from %s, gap %.2f [%.2f, %.2f]\n",
              Family[i], Leader[i], Rival[i], Gap[i], Gap_CI_low[i], Gap_CI_high[i])))

# Arg CGN has no call and is left out of S (author's decision, 2026-12-30). CGC and
# CGT are not separable with the old expression measure (0.13 [-0.12, 0.38]) or the
# new one (which puts CGT first); CGT rises over the whole expression range; and no
# tRNA gene has the GCG anticodon, the inosine tRNA reads both. CGN is 5.5% of 4-fold
# codons. The head-to-head test alone does not decide it: Gly is borderline on the new
# measure (GGC over GGT 0.20 [-0.02, 0.43]) and stays in, because the genome has 35 genes
# for the tRNA that pairs exactly with GGC and none for GGT; for CGC it has none.
S_EXCLUDED_FAMILIES <- "Arg_4"
{
  back <- preferred_head_to_head[Family %in% S_EXCLUDED_FAMILIES & Separated_from_other_class == TRUE]
  if (nrow(back)) message("[Preferred codons] excluded from S but now separated, reconsider: ",
                          paste(back$Family, back$Leader, collapse = ", "))
  rm(back)
}
preferred_detection$preferred[Family %in% S_EXCLUDED_FAMILIES,
                              Call := "unresolved (C- and T-ending codons not separated)"]
preferred_called <- preferred_detection$preferred[Call == "preferred"]

preferred_codons <- preferred_called |>
  dplyr::transmute(
    AA = Family,
    aa = Family,
    Codon = Preferred_Codon,
    # Ordering statistic with ROC's sign convention (lower = more preferred),
    # so merge_2_and_4_to_6_fold() collapses six-fold families unchanged.
    eta = -Slope_contrast
  ) |>
  as.data.frame()

# Exporting preferred codons for polymorphism-based analysis ----

write.table(x = preferred_codons$Codon,
            file = './results/preferred_codons.txt',
            quote = F, row.names = F, col.names = F)

data.table::fwrite(preferred_detection$codon_table,
                   "./results/preferred_codon_detection_per_codon.csv")
data.table::fwrite(preferred_detection$preferred,
                   "./results/preferred_codon_detection_by_family.csv")
data.table::fwrite(preferred_detection$regime,
                   "./results/preferred_codon_elite_vs_bulk.csv")

# Unified object for downstream analyses (Wright MSD, CA/PCA biplots).
# Kept in the shape create_enhanced_biplot() expects.
preferred_codons_call <- preferred_codons |>
  dplyr::rename(Preferred_Codons = Codon,
                Amino_Acid = AA,
                Family = aa) |>
  dplyr::mutate(Source = "Expression_regime")


message(sprintf("✓ Preferred codons (expression-regime): %d families resolved; 3rd base %s",
                nrow(preferred_codons_call),
                paste(names(table(substr(preferred_codons_call$Preferred_Codons, 3, 3))),
                      table(substr(preferred_codons_call$Preferred_Codons, 3, 3)),
                      sep = "=", collapse = " ")))

# ******************************************************************************
# PRIMARY VALIDATION: tRNA gene supply ----
# ______________________________________________________________________________ 

# Independent of both the detector and ROC-SEMPPR: tRNA gene content uses no
# expression data and no codon-usage data.  (ROC-SEMPPR is NOT independent —
# the run its coefficients come from was given the empirical expression, so its
# agreement is reproducibility, not corroboration.  See supplementary_anacoda.R.)
#
# Supply is the tAI weight (dos Reis et al. 2004), which applies the wobble
# penalties.  Read it by family size:
#   * 13 families are supported — 7 because the genome encodes a dedicated
#     Watson-Crick G34 reader for the called C-ending codon (and no inosine
#     route), 6 on actual C34-vs-T34 copy numbers;
#   * 8 are NOT supported: inosine-dominated families where the C-ending codon
#     is served only by I34. In 5 of them (Ala, Arg_4, Ile, Thr, Val) the
#     W(NNC)/W(NNT) ratio is pinned at 1-s(I:C)=0.720 by arithmetic, whatever
#     the copy numbers, so no data enters; the other 3 carry a single token G34
#     gene against 12-22 A34. Nothing is contradicted, but nothing is confirmed
#     either -- and this is exactly where the generic tAI s-values are least
#     reliable (s(I:C) fitted to yeast; I:C is held to be an efficient pairing).
#     The paper's "mostly C-ending" headline leans on four-fold families, so
#     this limitation has to be stated rather than averaged away.

trna_supply <- trna_supply_by_codon(
  trna_file    = "data/Mguttatusvar_IM767_887_v2.0_tRNA_filtered.txt",
  genetic_code = genetic_code_dna_long
)

trna_validation <- validate_preferred_by_trna(
  preferred_called, trna_supply, genetic_code_dna_long
)

data.table::fwrite(trna_supply,               "./results/trna_supply_by_codon.csv")
data.table::fwrite(trna_validation$by_family, "./results/trna_validation_by_family.csv")

cat(sprintf(
  paste0("[tRNA validation] %d/%d families supported (%d by anticodon inventory, ",
         "%d by copy number); %d not supported (inosine-dominated, of which %d have the ",
         "C:T ratio exactly pinned by 1-s(I:C)); %d contradicted.\n"),
  trna_validation$summary$n_supported, trna_validation$summary$n_families,
  trna_validation$summary$n_supported_inv, trna_validation$summary$n_supported_copy,
  trna_validation$summary$n_not_supported, trna_validation$summary$n_ratio_pinned,
  trna_validation$summary$n_contradicted
))
cat(sprintf("  Inosine-dominated (no tRNA support for the C-ending call): %s\n",
            paste(trna_validation$summary$inosine_dominated_families, collapse = ", ")))

plot_trna_supply_vs_preference(
  trna_supply[Family %in% preferred_called$Family],
  preferred_called,
  output_file = "./results/trna_supply_vs_preference.pdf"
)

preferred_bins <- codon_share_by_expression_bin(
  codon_usage, integrated_data, genetic_code_dna_long
)
data.table::fwrite(preferred_bins, "./results/codon_share_by_expression_bin.csv")

plot_codon_regimes(preferred_bins,
                   output_file = "./results/codon_share_expression_regimes.pdf")
plot_preferred_codon_slopes(preferred_detection$codon_table,
                            preferred_called,
                            output_file = "./results/preferred_codon_regime_contrast.pdf")

