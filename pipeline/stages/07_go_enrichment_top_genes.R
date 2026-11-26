# 8.4) GO-enrichment for the selection group ----
#
#   S_Wright_signed >= S_BARRIER -> "selection" group (drift-barrier genes)
#
# The former group (a) — top 50 by L_ROC, the "load-paying" set — was defined
# from an AnaCoDa quantity and moved to supplementary_anacoda.R.  The two
# groups are close in size (top-50 by load vs the ~47-49 genes clearing the
# drift barrier), so the S_Wright group is the natural AnaCoDa-free
# replacement, and it is the metric this paper actually argues about:
# S_Wright measures efficacy of selection, L_ROC measures the load being paid.

custom_bag <- integrated_data |> dplyr::pull(Gene_name)


# (b) Selection group: S_Wright >= S_BARRIER ------------------------------
# Defined once, above, as drift_barrier_gene_set.
subset_selection <- drift_barrier_gene_set

# g:Profiler is a web service (custom organism token gp__q7VP_EAck_dZk). Each
# successful call is saved with its query, background and g:Profiler version;
# the saved result is used only if the service cannot be reached AND the query
# and background are exactly the same genes.
go_cache <- "./results/cache/gost_selection_S_Wright.rds"
go_call <- tryCatch(list(ok = TRUE, res = gost(query = subset_selection,
                             organism = "gp__q7VP_EAck_dZk",
                             multi_query = FALSE, significant = TRUE,
                             correction_method = "fdr",
                             domain_scope = "custom", custom_bg = custom_bag,
                             user_threshold = 0.05)),
                    error = function(e) list(ok = FALSE, msg = conditionMessage(e)))
if (go_call$ok) {
  GO_results_selection <- go_call$res
  dir.create(dirname(go_cache), showWarnings = FALSE, recursive = TRUE)
  saveRDS(list(result = GO_results_selection, query = sort(subset_selection),
               background = sort(custom_bag), saved = Sys.time(),
               gprofiler = tryCatch(gprofiler2::get_version_info(organism = "gp__q7VP_EAck_dZk"),
                                    error = function(e) NULL)), go_cache)
} else {
  cached <- if (file.exists(go_cache)) readRDS(go_cache) else NULL
  same <- !is.null(cached) && identical(cached$query, sort(subset_selection)) &&
    identical(cached$background, sort(custom_bag))
  cub_require(same, sprintf("g:Profiler unreachable (%s) and no saved result for this exact gene set", go_call$msg))
  message(sprintf("[GO] g:Profiler unreachable (%s); using the result saved %s", go_call$msg, format(cached$saved)))
  GO_results_selection <- cached$result
  rm(cached, same)
}
rm(go_call, go_cache)
write.csv(x = GO_results_selection$result |> dplyr::select(-parents),
          file = "./results/Go_enrichment_selection_S_Wright.csv",
          quote = TRUE, row.names = FALSE)
cat(sprintf("[GO] Selection group (S_Wright >= %.4f): n = %d genes\n",
            S_BARRIER, length(subset_selection)))

GO_results <- GO_results_selection
write.csv(x = GO_results$result |> dplyr::select(-parents),
          file = "./results/Go_enrichment.csv",
          quote = TRUE, row.names = FALSE)

# 8.4b) GO enrichment dot-plot visualisation ----
#
# Shows ALL significant terms after removing overly generic ones
# (term_size > 500). Plot height scales automatically with term count.
# Gene ratio (precision) drives the x-axis; dot size = overlap count;
# colour = -log10(FDR p-value).

.go_dotplot <- function(go_result, title, max_term_size = 500) {
  empty_plot <- function(sub) {
    ggplot() +
      labs(title = title, subtitle = sub) +
      theme_void()
  }

  if (is.null(go_result) || nrow(go_result$result) == 0)
    return(list(plot = empty_plot("No significant GO terms"), nterms = 0L))

  df <- go_result$result |>
    dplyr::filter(term_size <= max_term_size) |>
    dplyr::arrange(p_value) |>
    dplyr::mutate(
      neg_log10_p = -log10(p_value),
      gene_ratio  = precision,
      term_label  = sapply(
        term_name,
        function(x) paste(strwrap(x, width = 45), collapse = "\n")
      )
    )

  if (nrow(df) == 0)
    return(list(plot = empty_plot("No specific terms (all filtered as generic)"), nterms = 0L))

  p <- ggplot(df, aes(x = gene_ratio,
                      y = reorder(term_label, gene_ratio),
                      size = intersection_size,
                      colour = neg_log10_p)) +
    geom_point() +
    scale_colour_viridis_c(
      name   = expression(-log[10](italic(p))),
      option = "plasma",
      begin  = 0.2, end = 0.95
    ) +
    scale_size_continuous(name = "Genes", range = c(2, 9)) +
    scale_x_continuous(
      labels = scales::percent_format(accuracy = 1),
      expand = expansion(mult = c(0.05, 0.2))
    ) +
    labs(title = title, x = "Gene ratio", y = NULL) +
    theme_custom() +
    theme(
      axis.text.y       = element_text(size = 8, lineheight = 1.15),
      legend.key.height = unit(0.5, "cm")
    )

  list(plot = p, nterms = nrow(df))
}

.go_height <- function(n) max(5, 2 + n * 0.32)

res_sel <- .go_dotplot(
  GO_results_selection,
  sprintf("Population-genetic selection  (S_Wright >= %.1f,  n = %d)",
          S_BARRIER, length(subset_selection))
)

ggsave("./results/GO_dotplot_selection.pdf",
       res_sel$plot,  width = 8, height = .go_height(res_sel$nterms))

cat(sprintf("[GO plots] Selection: %d terms shown\n", res_sel$nterms))

rm(res_sel, .go_dotplot, .go_height)
gc()

# 8.5) Top genes by L_ROC (load) and by S_Wright (selection) -----------------------------------

detailed_annotation_full <- read.delim(
  "data/Mguttatusvar_IM767_887_v2.1.annotation_info.txt",
  header = TRUE, sep = "\t", comment.char = "", quote = "",
  fill = TRUE, na.strings = ""
) |>
  dplyr::select(locusName, Best.hit.arabi.name, Best.hit.arabi.defline) |>
  dplyr::distinct()

# The former "top 50 by L_ROC (load-paying)" table moved to
# supplementary_anacoda.R along with L_ROC itself.

# Selection group: S_Wright >= S_BARRIER
# Two outputs, because they answer different questions and the previous single
# file conflated them: the supplementary TABLE is a readable top-50 (matching the
# size of the L_ROC table it replaces), while the full drift-barrier group is
# written separately as a data file. Writing all ~3,500 genes as "top genes" made
# a table nobody can read.
selection_gene_table <- msd_data |>
  dplyr::filter(!is.na(S_Wright_signed), S_Wright_signed >= S_BARRIER) |>
  dplyr::arrange(dplyr::desc(S_Wright_signed)) |>
  dplyr::select(Gene_name, S_Wright = S_Wright_signed, Mean_Log10_Exp) |>
  dplyr::left_join(detailed_annotation_full,
                   by = c("Gene_name" = "locusName"))

top_selection <- head(selection_gene_table, n_outlier_genes)

write.csv(top_selection,
          "./results/Top_genes_strong_selection_S_Wright.csv",
          quote = TRUE, row.names = FALSE)
write.csv(selection_gene_table,
          "./results/Selection_group_full_S_Wright.csv",
          quote = TRUE, row.names = FALSE)

cat(sprintf("[Top genes] supplementary table = top %d by S_Wright; full drift-barrier group (S_Wright >= %.2f) = %d genes written separately\n",
            n_outlier_genes, S_BARRIER, nrow(selection_gene_table)))

