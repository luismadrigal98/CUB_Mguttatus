##' Write the two tables stage 01 reads next to data/compiled_expression_IM767.txt:
##'   data/expression_libraries.tsv          library, line, tissue, platform
##'   data/expression_transcript_length.tsv  Gene_name, length_nt
##' and check that the CPM matrix is what the Salmon files give.
##'
##' The reads were quantified with Salmon against the IM62 v3 primary transcripts
##' and the names then translated to IM767 (gene_name_dict_stage1/2). The length is
##' therefore that of the IM62 transcript the fragments were counted on (the longest
##' one when several IM62 transcripts share an IM767 name).
##'
##' Usage: Rscript miscellanea_code/make_expression_input_tables.R <dir with *.quant.sf> <dir with gene_name_dict_stage*.csv>
##' Cluster: <quant dir> = /home/l338m483/scratch/RNASEQ_new, <dict dir> = /home/l338m483/scratch/CUB
suppressMessages(library(data.table))
a <- commandArgs(TRUE); stopifnot(length(a) == 2)

## PacBio Iso-Seq libraries, identified from the read headers of the FASTQ files
## (CCS reads, median length 1.0-2.9 kb); the other 19 are Illumina 2 x 151 bp.
iso_seq <- c("IM62_leaf.15", "IM62_leaf.16", "IM62_pool.12", "IM62_pool.13", "IM767_Leaf.17", "IM767_Leaf.18",
             "IM767_Leaf.20", "IM767_Pool.19", "IM767_Pool.21", "IM767_Pool.22")

cpm <- fread("data/compiled_expression_IM767.txt"); setnames(cpm, 1, "Gene_name"); cpm <- unique(cpm, by = "Gene_name")
libs <- data.table(library = setdiff(names(cpm), "Gene_name"))
libs[, line := sub("_.*", "", library)]
libs[, tissue := tolower(sub("[.].*", "", sub("^[^_]*_", "", library)))][tissue == "roots", tissue := "root"]
libs[, platform := fifelse(library %in% iso_seq, "Iso-Seq", "Illumina")]
stopifnot(all(iso_seq %in% libs$library), nrow(libs) == 29L, all(libs$line %in% c("IM62", "IM767")))

q <- rbindlist(lapply(libs$library, function(l) fread(file.path(a[1], paste0(l, ".quant.sf")), select = c("Name", "Length", "NumReads"))[, library := l]))
q[, value := 1e6 * NumReads / sum(NumReads), by = library]
d1 <- fread(file.path(a[2], "gene_name_dict_stage1_IM62_v2_to_IM62.csv"), header = TRUE); setnames(d1, c("im62", "Name"))
d2 <- fread(file.path(a[2], "gene_name_dict_stage2_IM62_to_IM767.csv"), header = TRUE); setnames(d2, c("im62", "Gene_name"))
q <- merge(q, merge(d1, d2, by = "im62")[Gene_name != "", .(Name, Gene_name)], by = "Name")

g <- q[, .(value = sum(value), length_nt = max(Length)), by = .(Gene_name, library)]
m <- merge(g, melt(cpm, id.vars = "Gene_name", variable.name = "library", value.name = "old", variable.factor = FALSE),
           by = c("Gene_name", "library"), all = TRUE)
worst <- m[, max(abs(value - old))]
if (!is.finite(worst) || worst > 1e-6) stop("the CPM matrix does not match the Salmon files (largest difference ", worst, ")")
len <- unique(g[, .(Gene_name, length_nt)])[order(Gene_name)]
stopifnot(!anyDuplicated(len$Gene_name), setequal(len$Gene_name, cpm$Gene_name))
fwrite(libs, "data/expression_libraries.tsv", sep = "\t"); fwrite(len, "data/expression_transcript_length.tsv", sep = "\t")
cat(sprintf("CPM matrix matches the Salmon files (largest difference %.1e); wrote %d libraries and %d transcript lengths\n", worst, nrow(libs), nrow(len)))
