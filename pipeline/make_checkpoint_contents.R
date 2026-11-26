##' Write pipeline/checkpoint_contents.tsv: for each stage boundary, the names
##' that appear in the stages up to it AND in any later stage. The runner saves
##' those of them that exist as objects at the end of the stage (anything else,
##' such as a package function or a local variable, is skipped), which is every
##' object a resumed run can need. Over-inclusive by design: restoring an object
##' a later stage would have overwritten anyway costs only disk.
##'
##' Rerun after adding or editing stages:
##'   Rscript pipeline/make_checkpoint_contents.R
##' ____________________________________________________________________________

stages <- sort(list.files("pipeline/stages", pattern = "^[0-9]{2}_.*\\.R$", full.names = TRUE))
ids <- substr(basename(stages), 1, 2)
names_in <- lapply(stages, function(f) unique(all.names(parse(f))))
rows <- list()
for (i in seq_along(stages)[-length(stages)]) {
  before <- unique(unlist(names_in[seq_len(i)]))
  after  <- unique(unlist(names_in[(i + 1):length(stages)]))
  keep <- sort(intersect(before, after))
  rows[[i]] <- data.frame(after_stage = ids[i], object = keep, stringsAsFactors = FALSE)
}
out <- do.call(rbind, rows)
utils::write.table(out, "pipeline/checkpoint_contents.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("%d stage boundaries, %d names in total\n", length(rows), nrow(out)))
