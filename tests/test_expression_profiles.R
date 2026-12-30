# Expression level, maximum and breadth (src/expression_profiles.R), the expression
# windows of stage 01, and the 0-8 breadth in the GAM helpers. Run from the repo root.
suppressMessages(library(data.table)); source("src/expression_profiles.R"); source("src/analyze_nonlinearity.R")
ok <- function(what, cond) { if (!isTRUE(cond)) stop("FAILED: ", what); cat("ok  ", what, "\n") }

# 1. Hand-made case: 2 genes; leaf has 2 + 1 Illumina libraries, bud 1, pool only Iso-Seq.
lib <- data.frame(library = c("a1", "a2", "b1", "a3", "iso1", "iso2"), line = c("A", "A", "B", "A", "A", "B"),
                  tissue = c("leaf", "leaf", "leaf", "bud", "leaf", "pool"),
                  platform = c(rep("Illumina", 4), rep("Iso-Seq", 2)))
cpm <- rbind(g1 = c(9, 99, 999, 0, 1e5, 1e5), g2 = c(1.5, 1.5, 0.2, 3, 0, 0)); colnames(cpm) <- lib$library
r <- summarize_expression(cpm, lib, c(g2 = 500, g1 = 1000))          # lengths matched by name, not order
leaf <- mean(c(mean(log10(c(9, 99) + 1)), log10(999 + 1)))            # (1.5 + 3) / 2: replicates first, then lines
ok("level: replicates, then lines, then tissues; Iso-Seq ignored", all.equal(r$Mean_Log10_Exp[1], (leaf + 0) / 2))
ok("maximum is the highest tissue mean, not the highest library", all.equal(r$Max_Log10_Exp[1], leaf))
ok("length: FPKM of a 500 nt transcript is twice its CPM",
   all.equal(r$Max_Log10_Exp[2], max(mean(c(log10(4), log10(1.4))), log10(7))))
ok("breadth counts tissues above 1 CPM, not libraries or FPKM", identical(r$Exp_breadth, c(1L, 1L)))
r2 <- summarize_expression(cpm[, c(6, 2, 4, 1, 3, 5)], lib[c(3, 1, 2, 6, 5, 4), ], c(g1 = 1000, g2 = 500))
ok("library order does not matter", all.equal(r2$Mean_Log10_Exp, r$Mean_Log10_Exp))
bad <- function(e) inherits(try(e, silent = TRUE), "try-error")
ok("stops on a gene without length", bad(summarize_expression(cpm, lib, c(g1 = 1000))))
ok("stops when matrix and library table disagree", bad(summarize_expression(cpm[, -1], lib, c(g1 = 1000, g2 = 500))))

# 2. The real tables.
x <- as.data.frame(unique(fread("data/compiled_expression_IM767.txt"), by = 1L)); m <- as.matrix(x[, -1]); rownames(m) <- x[[1]]
L <- read.delim("data/expression_libraries.tsv"); len <- read.delim("data/expression_transcript_length.tsv")
E <- summarize_expression(m, L, setNames(len$length_nt, len$Gene_name))
ok("19 Illumina and 10 Iso-Seq libraries, 8 tissues", identical(c(table(L$platform)), c(Illumina = 19L, `Iso-Seq` = 10L)) && ncol(attr(E, "tissue_log10_fpkm")) == 8L)
ok("breadth spans 0 to 8", identical(sort(unique(E$Exp_breadth)), 0:8))
ref <- "pipeline/exploratory/expression_measures_2026-12-30/output/expression_measures.csv"
if (file.exists(ref)) {
  z <- merge(E, fread(ref)[, .(Gene_name = paste0("MgIM767.", Gene), bal_fpk, max_fpk)], by = "Gene_name")
  ok("same values as the exploratory code, written separately", nrow(z) == nrow(E) &&
       max(abs(z$Mean_Log10_Exp - z$bal_fpk), abs(z$Max_Log10_Exp - z$max_fpk)) < 1e-10)
}
g <- expression_groups(E$Mean_Log10_Exp)
ok("rank groups hold 1/3, 1/3, 0.233, 0.08, 0.02 of genes", max(abs(prop.table(table(g)) - c(1/3, 1/3, 0.9 - 2/3, 0.08, 0.02))) < 0.002)
ok("rank groups follow expression", !is.unsorted(tapply(E$Mean_Log10_Exp, g, median)))

# 3. Smooths on breadth: the default k stops, smooth_k() does not.
suppressMessages(library(mgcv)); set.seed(1); d <- data.frame(b = sample(1:8, 2000, TRUE)); d$y <- plogis(-1 + 0.1 * d$b + rnorm(2000, 0, 0.3))
ok("mgcv default basis fails on 8 values", bad(gam(y ~ s(b), data = d)))
ok("analyze_nonlinearity() fits breadth", analyze_nonlinearity("y", "b", d)$Recommendation != "ERROR")
ok("continuous predictors keep mgcv's default basis", smooth_k(rnorm(100)) == 10L)

# 4. A checkpoint from before the change is refused, a new one loads.
rt <- new.env(); sys.source("pipeline/runtime.R", envir = rt); wd <- setwd(tempdir()); dir.create("results/checkpoints", recursive = TRUE, showWarnings = FALSE)
put <- function(...) saveRDS(list(objects = list(zz_ck = 1), rng = NULL, stage = "17", saved = Sys.time(), ...), "results/checkpoints/after_17.rds")
put(); ok("checkpoint without a data version is refused", grepl("older version", try(rt$.load_checkpoint("17"), silent = TRUE)[1]))
put(data_version = rt$.data_version); ok("checkpoint of this version loads", !bad(suppressMessages(rt$.load_checkpoint("17"))) && zz_ck == 1)
setwd(wd)
cat("all expression checks passed\n")
