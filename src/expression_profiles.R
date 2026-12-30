summarize_expression <- function(cpm, libraries, length_nt, platform_use = "Illumina", cpm_min = 1)
{
  #' One expression level, one maximum and one breadth per gene from a CPM matrix.
  #'
  #' Replaces (2026-12-30) the plain mean and maximum over all 29 libraries, which
  #' had two problems. Ten of the 29 are shallow PacBio Iso-Seq libraries (0.2-1.7 M
  #' reads against 8-52 M), all five pools and five of the eight leaf libraries among
  #' them, with the same weight as an Illumina library; and CPM is not corrected for
  #' transcript length, so long genes ranked too high (Spearman with length 0.48,
  #' 0.20 here). Breadth counted libraries, not tissues.
  #'
  #' Level: fragments per million per kb of annotated transcript (FPKM), log10(x + 1),
  #' averaged over replicate libraries, then over the two lines, then over tissues, so
  #' a tissue weighs the same however many libraries it has. Salmon's TPM is not used:
  #' its effective length overcorrects short transcripts (checked on ribosomal
  #' proteins, which are made in equal numbers whatever their length).
  #'
  #' @param cpm numeric matrix, genes (row names) x libraries (column names), CPM.
  #' @param libraries data.frame with library, line, tissue, platform.
  #' @param length_nt named vector, transcript length of every gene.
  #' @param platform_use platform whose libraries enter (default "Illumina").
  #' @param cpm_min a tissue counts toward breadth when its averaged expression is
  #'   above this many CPM (CPM and not FPKM: detection depends on fragments).
  #' @return data.frame(Gene_name, Mean_Log10_Exp, Max_Log10_Exp, Exp_breadth),
  #'   with the tissue means in attribute "tissue_log10_fpkm".
  #' ___________________________________________________________________________

  libraries <- as.data.frame(libraries)
  stopifnot(is.matrix(cpm), !is.null(rownames(cpm)), !anyDuplicated(rownames(cpm)),
            all(c("library", "line", "tissue", "platform") %in% names(libraries)))
  if (!setequal(colnames(cpm), libraries$library))
    stop("libraries of the CPM matrix and of the library table differ: ",
         paste(c(setdiff(colnames(cpm), libraries$library), setdiff(libraries$library, colnames(cpm))), collapse = ", "))
  len <- length_nt[rownames(cpm)]
  if (anyNA(len) || any(len <= 0)) stop(sum(is.na(len) | len <= 0), " genes without a transcript length")

  use <- libraries[libraries$platform == platform_use, ]
  if (!nrow(use)) stop("no library of platform ", platform_use)
  mean_of <- function(m, by) {                      # average columns within groups
    out <- vapply(unique(by), function(b) rowMeans(m[, by == b, drop = FALSE]), numeric(nrow(m)))
    matrix(out, nrow(m), dimnames = list(rownames(m), unique(by)))
  }
  by_tissue <- function(x) {                        # replicates -> line -> tissue
    cell <- paste(use$tissue, use$line, sep = "|")
    m <- mean_of(log10(x[, use$library, drop = FALSE] + 1), cell)
    mean_of(m, sub("\\|.*$", "", colnames(m)))
  }
  level <- by_tissue(cpm / (len / 1000))
  found <- by_tissue(cpm) > log10(cpm_min + 1)

  out <- data.frame(Gene_name = rownames(cpm),
                    Mean_Log10_Exp = unname(rowMeans(level)),
                    Max_Log10_Exp = unname(apply(level, 1, max)),
                    Exp_breadth = unname(as.integer(rowSums(found))),
                    stringsAsFactors = FALSE)
  attr(out, "tissue_log10_fpkm") <- level
  out
}

expression_groups <- function(E)
{
  #' Five groups of genes by expression rank: the thirds, with the top third split at
  #' the 90th and 98th percentiles. Used where a group must hold enough sites for a
  #' spectrum: fixed log10 bins left 67 genes in the top one on the FPKM scale.
  #' @param E expression, no missing values.
  #' @return factor with levels in increasing expression.
  #' ___________________________________________________________________________
  stopifnot(!anyNA(E))
  cut(rank(E, ties.method = "average") / length(E), c(0, 1/3, 2/3, 0.9, 0.98, 1), include.lowest = TRUE,
      labels = c("lowest third", "middle third", "67-90%", "90-98%", "top 2%"))
}
