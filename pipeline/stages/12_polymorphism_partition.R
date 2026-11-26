# 12.1c) Partitioning segregating 4-fold sites by codon preference ----
#
# Referee 1's line-535 test. Codon-usage selection can only act on a segregating
# site if its alleles differ in preference; where both segregating alleles are
# unpreferred, selection under a single-preferred-base model is indifferent
# between them.
#
# The unpreferred/unpreferred class is NOT a flat control, and the paper must not
# call it one (Referee 2, second round, expected it to be insensitive to
# expression). Its sites sit in the same genes as the selected ones, so they
# inherit everything gene-level: background selection (which is why both classes
# decline with 0-fold pi across the bulk), and whatever lifts diversity in the
# elite genes generally (intronic pi rises there too; see 12.1h). The test is
# therefore the CONTRAST between the classes, paired within genes, and how it
# changes across the drift barrier. Note what the contrast cannot exclude on its
# own: a mutational shift toward C in elite genes would also favour the
# preferred/unpreferred class. That alternative is tested with the introns of the
# same genes in 12.1e-12.1f, not here.
#
# Note the quantity that matters is pi CONTRIBUTED PER 4-FOLD SITE (segregating
# and monomorphic alike), not heterozygosity conditional on segregating. The
# conditional measure is flat-to-declining in both classes; the elevation lives
# in the DENSITY of segregating sites.

# Region boundaries (PARTITION_BULK_MAX, PARTITION_ELITE_MIN,
# PARTITION_CROSSOVER) are defined at the top of Section 12: 12.1b-bis uses them
# first.

polymorphism_sites <- classify_fourfold_polymorphism(
  codon_freq_file  = "data/all_chromosomes.codon_frequencies.txt",
  preferred_codons = preferred_detection$preferred,
  genetic_code     = genetic_code_dna_long
)

polymorphism_partition <- summarise_polymorphism_partition(
  polymorphism_sites, integrated_data, expression_var = "Mean_Log10_Exp"
)
data.table::fwrite(polymorphism_partition,
                   "./results/polymorphism_partition_by_preference.csv")

cat(sprintf("[Partition] %d segregating 4-fold sites | pref/non-pref %d, non-pref/non-pref %d\n",
            nrow(polymorphism_sites),
            sum(polymorphism_sites$Class == "pref/non-pref"),
            sum(polymorphism_sites$Class == "non-pref/non-pref")))

# Density form: pi contributed per 4-fold site, common denominator. This is the
# version that carries the signal and the one plotted (Supplementary Figure 8).
polymorphism_density <- summarise_polymorphism_partition_density(
  polymorphism_sites, integrated_data, expression_var = "Mean_Log10_Exp"
)
data.table::fwrite(polymorphism_density,
                   "./results/polymorphism_partition_density.csv")

partition_genes <- gene_level_partition_table(
  polymorphism_sites, integrated_data, expression_var = "Mean_Log10_Exp"
)
data.table::fwrite(partition_genes,
                   "./results/polymorphism_partition_by_gene.csv")

# Confidence bands, and the paired class contrast that panel B plots. Genes are
# the resampling unit here too; a binomial interval on site counts would ignore
# linkage and come out far too narrow.
partition_bands    <- bootstrap_partition_density_bands(partition_genes, n_boot = 4000L)
partition_contrast <- attr(partition_bands, "contrast")
data.table::fwrite(partition_bands,
                   "./results/polymorphism_partition_density_bands.csv")
data.table::fwrite(partition_contrast,
                   "./results/polymorphism_partition_contrast_bands.csv")

# Panel A shows the two classes, panel B the difference between them. B is the
# quantity actually tested: the marginal bands in A overlap in the top
# categories, but the classes are measured on the same genes and share a
# denominator, so the paired contrast is much better resolved than that overlap
# suggests.
# Pooled regions. These, not the individual categories, are the unit of
# inference: the tail bins hold 83-184 genes each and are underpowered on their
# own, and pooling into the two regimes the paper is about is what corrects for
# testing fourteen categories.
partition_pooled <- pool_partition_contrast(partition_genes, list(
  "drift-dominated bulk" = c(-Inf, PARTITION_BULK_MAX),
  "post-crossover"       = c(PARTITION_CROSSOVER, Inf)
), n_boot = 50000L)
# The trough (1.8-2.2) is quoted in the Results ("5.8% less diverse through the
# trough") but was never computed here. Its own call, so the two regions above
# keep their bootstrap draws; it is reported, not plotted (it shares category
# 2.2 with the post-crossover region).
partition_pooled <- rbind(partition_pooled,
  pool_partition_contrast(partition_genes, list(trough = c(1.8, PARTITION_CROSSOVER)),
                          n_boot = 50000L))
data.table::fwrite(partition_pooled,
                   "./results/polymorphism_partition_pooled_regions.csv")
with(partition_pooled, for (i in seq_along(region))
  cat(sprintf("[Partition] pooled %-22s %+6.2f%%  95%% CI [%+.2f%%, %+.2f%%]  p = %.4f  (%d genes)\n",
              region[i], 100 * estimate[i], 100 * ci_low[i], 100 * ci_high[i],
              p_two_sided[i], n_genes[i])))

# Reproduces the two numbers Supplementary Figure 8's caption relies on: the
# correlation between the class estimates, and the fact that the paired contrast
# excludes zero in categories where the marginal bands overlap.
partition_overlap <- diagnose_partition_overlap(partition_genes, n_boot = 4000L)
data.table::fwrite(partition_overlap,
                   "./results/polymorphism_partition_overlap_diagnostic.csv")
cat(sprintf("[Partition] class-estimate correlation r = %.2f to %.2f; paired interval is %.0f%% the width of the independent one\n",
            min(partition_overlap$r), max(partition_overlap$r),
            100 * mean(partition_overlap$width_ratio)))
cat(sprintf("[Partition] categories where the bands overlap but the contrast excludes zero: %s\n",
            paste(partition_overlap[bands_overlap & contrast_excludes_zero]$Exp_cat,
                  collapse = ", ")))

# The two classes sum to the site-weighted 4-fold pi in every category; drawing
# that sum stops a reader taking either class for the total (Referee 2 read them
# as "half" of panel A's pi and suspected a calculation error).
partition_total <- data.table::as.data.table(partition_genes)[
  Exp_cat %in% partition_bands$Exp_cat,
  .(pi_total = sum(pi_sum_pref + pi_sum_ctrl) / sum(tot_sites)), by = Exp_cat]
data.table::setorder(partition_total, Exp_cat)
cat(sprintf("[Partition] both classes per 4-fold site: %.4f to %.4f across categories\n",
            min(partition_total$pi_total), max(partition_total$pi_total)))

partition_breaks <- seq(0, max(partition_bands$Exp_cat), 0.4)
p_partition_classes <- plot_polymorphism_partition(partition_bands) +
  scale_x_continuous(breaks = partition_breaks)
p_partition_contrast <- plot_partition_contrast(partition_contrast,
                                                pooled = partition_pooled[region != "trough"]) +
  scale_x_continuous(breaks = partition_breaks)
p_partition <- (p_partition_classes / p_partition_contrast) +
  patchwork::plot_annotation(tag_levels = "A")

ggsave("./results/polymorphism_partition_density.pdf", p_partition,
       width = 6.5, height = 8)
save_figure_panel(p_partition, "FigS_polymorphism_partition_two_class", width = 6.5, height = 8)
# Separate panels for assembling the main-text figure. The contrast panel is the
# quantity actually tested and must travel with the class panel: on its own the
# class panel shows overlapping marginal bands, which is what Referee 2 read as
# "overlapping error bars".
ggsave("./results/polymorphism_partition_classes.pdf", p_partition_classes,
       width = 6.5, height = 4.5)
ggsave("./results/polymorphism_partition_contrast.pdf", p_partition_contrast,
       width = 6.5, height = 4)
# For the response letter, not the figure: the classes with their sum. Drawn in
# the figure it compresses the two classes and hides the reversal. The sum is
# SITE-weighted; Fig 7A's 4-fold pi is GENE-averaged (see 12.1b), so the two
# differ by that choice (e.g. ~0.025 vs ~0.028 at category 2.0), which the
# legends must say.
ggsave("./results/polymorphism_partition_classes_with_total.pdf",
       plot_polymorphism_partition(partition_bands, total = partition_total) +
         scale_x_continuous(breaks = partition_breaks) +
         theme(legend.box = "vertical"),
       width = 6.5, height = 5)
rm(p_partition_classes, p_partition_contrast)

# Trough-to-peak elevation in each class.
{
  pd <- data.table::as.data.table(polymorphism_density)
  top_cat <- max(pd$Exp_cat)
  for (cl in c("pref/non-pref", "non-pref/non-pref")) {
    a  <- pd[Class == cl]
    tr <- a[Exp_cat >= 1.4 & Exp_cat <= 2.2]
    lo <- min(tr$pi_per_site); hi <- a[Exp_cat == top_cat]$pi_per_site
    cat(sprintf("[Partition] %-18s trough %.5f (cat %.1f) -> cat %.1f %.5f = %+.1f%%\n",
                cl, lo, tr$Exp_cat[which.min(tr$pi_per_site)], top_cat, hi,
                100 * (hi - lo) / lo))
  }
  rm(pd)
}

# Inference on the reversal, resampling GENES.
#
# The claim is an interaction — the two classes CHANGE ORDER across the drift
# barrier — so the statistic tested is contrast(elite) - contrast(bulk), not the
# elite excess on its own. Genes are the resampling unit because segregating
# sites within a gene are linked; a site-level test treats ~10^5 correlated
# observations as independent and is badly anticonservative.

# Two elite windows. The capped one matches the plotted categories, so its
# interval describes exactly what the reader sees in the figure; the uncapped
# one adds the sparsely populated bins above and is the more powerful test.
partition_top_plotted <- max(polymorphism_density$Exp_cat)
partition_boot <- list(
  plotted = bootstrap_partition_contrast(
    partition_genes, bulk_max = PARTITION_BULK_MAX,
    elite_min = PARTITION_ELITE_MIN, elite_max = partition_top_plotted,
    n_boot = 50000L),
  full = bootstrap_partition_contrast(
    partition_genes, bulk_max = PARTITION_BULK_MAX,
    elite_min = PARTITION_ELITE_MIN, n_boot = 50000L)
)
partition_boot_out <- data.table::rbindlist(
  lapply(names(partition_boot),
         function(k) data.table::data.table(window = k, partition_boot[[k]]$ci)))
data.table::fwrite(partition_boot_out,
                   "./results/polymorphism_partition_bootstrap.csv")

for (k in names(partition_boot)) {
  b <- partition_boot[[k]]
  cat(sprintf("[Partition] %s window: bulk <= %.1f (n = %d genes), elite >= %.1f%s (n = %d genes)\n",
              k, PARTITION_BULK_MAX, b$regions$n_bulk, PARTITION_ELITE_MIN,
              if (is.finite(b$regions$elite_max))
                sprintf(" and <= %.1f", b$regions$elite_max) else "",
              b$regions$n_elite))
  with(b$ci, for (i in seq_along(statistic))
    cat(sprintf("[Partition]   %-9s %+6.2f%%  95%% CI [%+.2f%%, %+.2f%%]  p %s\n",
                statistic[i], 100 * estimate[i], 100 * ci_low[i], 100 * ci_high[i],
                if (p_two_sided[i] < 4 / b$regions$n_boot)
                  sprintf("< %.0e", 4 / b$regions$n_boot)
                else sprintf("= %.4f", p_two_sided[i]))))
}
rm(b, k)

# Site-level chi-square retained for comparison only. It ignores linkage within
# genes, so its p-value is an upper bound on the evidence, not a usable test —
# the bootstrap above is what the manuscript reports.
{
  pd <- data.table::as.data.table(polymorphism_density)
  tp <- pd[Exp_cat >= PARTITION_ELITE_MIN & Exp_cat <= partition_top_plotted,
           .(n_seg = sum(n_seg), tot = sum(tot_sites)), by = Class]
  m  <- matrix(c(tp[Class == "pref/non-pref"]$n_seg,
                 tp[Class == "pref/non-pref"]$tot - tp[Class == "pref/non-pref"]$n_seg,
                 tp[Class == "non-pref/non-pref"]$n_seg,
                 tp[Class == "non-pref/non-pref"]$tot - tp[Class == "non-pref/non-pref"]$n_seg),
               nrow = 2)
  ct <- suppressWarnings(chisq.test(m))
  cat(sprintf("[Partition] (site-level, linkage ignored) chi2 = %.1f, df = %d, p = %.3g\n",
              ct$statistic, ct$parameter, ct$p.value))
  rm(pd, tp, m, ct)
}

rm(polymorphism_sites, p_partition, partition_bands, partition_breaks, partition_total); gc()

