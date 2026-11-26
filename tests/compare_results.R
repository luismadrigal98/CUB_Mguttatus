##' Compare two results/ directories file by file.
##'
##' Usage: Rscript tests/compare_results.R <results_A> <results_B> [report.tsv] [tolerance]
##'
##' Tables (.csv, .tsv, .txt) are read and compared cell by cell: numeric
##' columns within a relative tolerance (default 1e-9), everything else exactly.
##' PDFs are compared after removing their creation dates and document IDs;
##' other files (PNG, RDS, ...) by md5. Each file gets one row:
##'   identical | equal_within_tol | differs | only_in_A | only_in_B
##' with the columns and the largest relative difference when a table differs.
##' Exit status is 1 if any file differs or is missing on one side.
##' ____________________________________________________________________________

suppressMessages(library(data.table))

.strip_pdf <- function(path) {
  b <- readBin(path, "raw", file.info(path)$size)
  txt <- rawToChar(b[b != as.raw(0)])
  txt <- gsub("/(CreationDate|ModDate) *\\([^)]*\\)", "", txt, useBytes = TRUE)
  txt <- gsub("/ID *\\[[^]]*\\]", "", txt, useBytes = TRUE)
  txt <- gsub("<xmp:(Create|Modify|Metadata)Date>[^<]*</xmp:[A-Za-z]+Date>", "", txt, useBytes = TRUE)
  txt
}

.read_table <- function(path) {
  out <- tryCatch(fread(path, sep = "auto", header = "auto", showProgress = FALSE,
                        na.strings = c("NA", ""), colClasses = NULL),
                  error = function(e) NULL, warning = function(w) NULL)
  if (is.null(out)) out <- tryCatch(data.table(line = readLines(path, warn = FALSE)), error = function(e) NULL)
  out
}

compare_tables <- function(a, b, tol) {
  if (!identical(dim(a), dim(b)))
    return(list(status = "differs", detail = sprintf("dim %s vs %s", paste(dim(a), collapse = "x"),
                                                     paste(dim(b), collapse = "x")), max_rel = NA_real_))
  if (!identical(names(a), names(b)))
    return(list(status = "differs", detail = "column names differ", max_rel = NA_real_))
  bad <- character(); worst <- 0; exact <- TRUE
  for (j in names(a)) {
    x <- a[[j]]; y <- b[[j]]
    if (is.numeric(x) && is.numeric(y)) {
      nx <- is.na(x); ny <- is.na(y)
      if (!identical(nx, ny)) { bad <- c(bad, paste0(j, "(NA pattern)")); next }
      d <- abs(x[!nx] - y[!nx]); s <- pmax(abs(x[!nx]), abs(y[!nx]), .Machine$double.xmin)
      rel <- if (length(d)) max(ifelse(d == 0, 0, d / s)) else 0
      if (rel > 0) exact <- FALSE
      if (rel > tol) { bad <- c(bad, sprintf("%s(%.2g)", j, rel)); worst <- max(worst, rel) }
    } else if (!identical(as.character(x), as.character(y))) {
      bad <- c(bad, j); exact <- FALSE
    }
  }
  if (length(bad)) list(status = "differs", detail = paste(bad, collapse = ", "), max_rel = worst)
  else list(status = if (exact) "identical" else "equal_within_tol", detail = "", max_rel = 0)
}

compare_results <- function(dir_a, dir_b, tol = 1e-9) {
  fa <- list.files(dir_a, recursive = TRUE); fb <- list.files(dir_b, recursive = TRUE)
  skip <- "^(run|checkpoints)/"
  fa <- fa[!grepl(skip, fa)]; fb <- fb[!grepl(skip, fb)]
  rows <- list()
  for (f in sort(union(fa, fb))) {
    pa <- file.path(dir_a, f); pb <- file.path(dir_b, f)
    if (!f %in% fb) { rows[[f]] <- data.table(file = f, status = "only_in_A", detail = "", max_rel = NA_real_); next }
    if (!f %in% fa) { rows[[f]] <- data.table(file = f, status = "only_in_B", detail = "", max_rel = NA_real_); next }
    ext <- tolower(tools::file_ext(f))
    if (unname(tools::md5sum(pa)) == unname(tools::md5sum(pb))) {
      r <- list(status = "identical", detail = "", max_rel = 0)
    } else if (ext %in% c("csv", "tsv", "txt")) {
      ta <- .read_table(pa); tb <- .read_table(pb)
      r <- if (is.null(ta) || is.null(tb)) list(status = "differs", detail = "unreadable", max_rel = NA_real_)
           else compare_tables(ta, tb, tol)
    } else if (ext == "pdf") {
      r <- if (identical(.strip_pdf(pa), .strip_pdf(pb))) list(status = "identical", detail = "dates only", max_rel = 0)
           else list(status = "differs", detail = "pdf content", max_rel = NA_real_)
    } else {
      r <- list(status = "differs", detail = "binary", max_rel = NA_real_)
    }
    rows[[f]] <- data.table(file = f, status = r$status, detail = r$detail, max_rel = r$max_rel)
  }
  rbindlist(rows)
}

if (sys.nframe() == 0L) {
  a <- commandArgs(trailingOnly = TRUE)
  if (length(a) < 2) stop("usage: Rscript tests/compare_results.R <results_A> <results_B> [report.tsv] [tolerance]")
  tol <- if (length(a) >= 4) as.numeric(a[4]) else 1e-9
  rep <- compare_results(a[1], a[2], tol)
  if (length(a) >= 3) fwrite(rep, a[3], sep = "\t")
  print(rep[, .N, by = status])
  print(rep[status != "identical"], nrows = 200)
  quit(status = if (any(rep$status %in% c("differs", "only_in_A", "only_in_B"))) 1L else 0L)
}
