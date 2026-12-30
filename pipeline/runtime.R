##' Stage runner for the CUB pipeline (pipeline/stages/NN_name.R).
##'
##' Every stage is sourced into the global environment, in order, exactly as the
##' former single script ran (print.eval = TRUE reproduces Rscript's printing of
##' top-level values). The runner adds what a single script could not give:
##'
##'   * per-stage logging, timing and peak memory;
##'   * a run manifest (git commit, R and package versions, input checksums);
##'   * checkpoints, so a run can resume at any stage (--from) or rerun a few
##'     stages (--only) without recomputing everything before them;
##'   * a failure record naming the stage that stopped the run.
##'
##' Options (command line, see main_CUB.R):
##'   --list               print the stages and exit
##'   --from NN            start at stage NN, loading the checkpoint written after NN-1
##'   --to NN              stop after stage NN
##'   --only NN[,MM]       run only these stages (each loads the checkpoint before it)
##'   --no-checkpoints     do not write checkpoints
##'   --snapshot           record the objects alive at every stage boundary
##'                        (development: used to derive the checkpoint contents)
##'   --seed-stream        one random-number stream for the whole run, seeded once
##'                        in stage 00, as the single script did (for comparing
##'                        with it). Default: each stage NN starts from
##'                        set.seed(1998 + NN), so editing one stage does not
##'                        shift the bootstrap draws of every stage after it.
##'
##' Environment: CUB_STRICT=0 lets stages run without a required input (they
##' warn and skip, as the single script did); the default stops the run.
##' ____________________________________________________________________________

cub_seed_base <- 1998L
.cub_setup_objects <- character()

## Strict mode (default): a missing required input stops the run.
cub_strict <- function() !identical(Sys.getenv("CUB_STRICT", "1"), "0")

cub_require <- function(ok, what) {
  if (isTRUE(ok)) return(invisible(TRUE))
  if (cub_strict()) stop("[strict] ", what, " (CUB_STRICT=0 runs without it)", call. = FALSE)
  warning(what, call. = FALSE)
  invisible(FALSE)
}

## Numbers the manuscript cites, one row each, appended to
## results/run/key_numbers.tsv by the stage that computes them.
cub_report <- function(key, value, lo = NA_real_, hi = NA_real_, note = "") {
  f <- file.path("results", "run", "key_numbers.tsv")
  row <- data.frame(stage = Sys.getenv("CUB_STAGE", NA_character_), key = key,
                    value = signif(value, 6), lo = signif(lo, 6), hi = signif(hi, 6),
                    note = note, stringsAsFactors = FALSE)
  utils::write.table(row, f, sep = "\t", quote = FALSE, row.names = FALSE,
                     col.names = !file.exists(f), append = file.exists(f))
  invisible(value)
}

.pipeline_dir   <- "pipeline"
.stage_dir      <- file.path(.pipeline_dir, "stages")
.run_dir        <- file.path("results", "run")
.checkpoint_dir <- file.path("results", "checkpoints")
## Written into every checkpoint and required on loading. Change it when a quantity
## keeps its name but not its meaning, so a resumed run cannot mix two versions
## (2026-12-30: Mean_Log10_Exp, Max_Log10_Exp and Exp_breadth went from CPM over 29
## libraries to FPKM over 19 Illumina libraries and 8 tissues).
.data_version <- "expression 2026-12-30"
.check_data_version <- function(ck, p) {
  if (!identical(ck$data_version, .data_version))
    stop(sprintf("checkpoint %s holds an older version of the data (%s, need '%s'): run every stage from 00", p,
                 if (is.null(ck$data_version)) "no version" else ck$data_version, .data_version))
}

pipeline_stages <- function() {
  f <- sort(list.files(.stage_dir, pattern = "^[0-9]{2}_.*\\.R$", full.names = TRUE))
  data.frame(id = substr(basename(f), 1, 2), name = sub("\\.R$", "", basename(f)),
             file = f, stringsAsFactors = FALSE)
}

.parse_args <- function(args) {
  opt <- list(list = FALSE, from = NULL, to = NULL, only = NULL,
              checkpoints = TRUE, snapshot = FALSE, seed_stream = FALSE)
  i <- 1L
  while (i <= length(args)) {
    a <- args[[i]]
    val <- function() { if (i + 1L > length(args)) stop("missing value after ", a); args[[i + 1L]] }
    switch(a,
      "--list"           = opt$list <- TRUE,
      "--no-checkpoints" = opt$checkpoints <- FALSE,
      "--snapshot"       = opt$snapshot <- TRUE,
      "--seed-stream"    = opt$seed_stream <- TRUE,
      "--from"           = { opt$from <- sprintf("%02d", as.integer(val())); i <- i + 1L },
      "--to"             = { opt$to   <- sprintf("%02d", as.integer(val())); i <- i + 1L },
      "--only"           = { opt$only <- sprintf("%02d", as.integer(strsplit(val(), ",")[[1]])); i <- i + 1L },
      stop("unknown option: ", a))
    i <- i + 1L
  }
  opt
}

.git_commit <- function() {
  out <- tryCatch(system2("git", c("rev-parse", "--short", "HEAD"), stdout = TRUE, stderr = FALSE),
                  error = function(e) NA_character_, warning = function(w) NA_character_)
  dirty <- tryCatch(length(system2("git", c("status", "--porcelain", "--untracked-files=no"),
                                   stdout = TRUE, stderr = FALSE)) > 0,
                    error = function(e) NA, warning = function(w) NA)
  list(commit = if (length(out)) out[1] else NA_character_, dirty = dirty)
}

.write_tsv <- function(x, path) utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)

.input_manifest <- function(root = "data") {
  f <- list.files(root, recursive = TRUE, full.names = TRUE)
  f <- f[!dir.exists(f)]
  info <- file.info(f)
  data.frame(file = f, bytes = info$size, md5 = unname(tools::md5sum(f)), stringsAsFactors = FALSE)
}

.snapshot <- function(stage) {
  nm <- ls(globalenv(), all.names = TRUE)
  nm <- setdiff(nm, c(".Random.seed"))
  if (!length(nm)) return(NULL)
  data.frame(after_stage = stage, object = nm,
             class = vapply(nm, function(n) class(get(n, envir = globalenv()))[1], character(1)),
             mb = vapply(nm, function(n) as.numeric(utils::object.size(get(n, envir = globalenv()))) / 2^20,
                         numeric(1)),
             stringsAsFactors = FALSE, row.names = NULL)
}

.checkpoint_path <- function(id) file.path(.checkpoint_dir, sprintf("after_%s.rds", id))

## Objects a later stage reads that are alive at the end of `id` (pipeline/checkpoint_contents.tsv).
.checkpoint_objects <- function(id) {
  f <- file.path(.pipeline_dir, "checkpoint_contents.tsv")
  if (!file.exists(f)) return(NULL)
  tab <- utils::read.delim(f, stringsAsFactors = FALSE, colClasses = "character")
  tab$object[tab$after_stage == id]
}

.save_checkpoint <- function(id) {
  objs <- .checkpoint_objects(id)
  if (is.null(objs)) return(invisible(NULL))
  objs <- objs[vapply(objs, exists, logical(1), envir = globalenv(), inherits = FALSE)]
  ## Never checkpoint what stage 00 defines (the src/ functions and globals): it
  ## reruns on every resume, and a saved copy would overwrite a fix made to
  ## src/ since the checkpoint was written.
  objs <- setdiff(objs, .cub_setup_objects)
  dir.create(.checkpoint_dir, showWarnings = FALSE, recursive = TRUE)
  env <- mget(objs, envir = globalenv())
  ## The RNG state travels with the checkpoint, so a resumed run continues the
  ## same stream as an uninterrupted one.
  rng <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
  saveRDS(list(objects = env, rng = rng, stage = id, saved = Sys.time(),
               data_version = .data_version), .checkpoint_path(id))
  invisible(objs)
}

.load_checkpoint <- function(id) {
  p <- .checkpoint_path(id)
  if (!file.exists(p))
    stop(sprintf("checkpoint %s not found: run the pipeline up to stage %s first", p, id))
  ck <- readRDS(p)
  .check_data_version(ck, p)
  list2env(ck$objects, envir = globalenv())
  if (!is.null(ck$rng)) assign(".Random.seed", ck$rng, envir = globalenv())
  message(sprintf("[pipeline] loaded checkpoint after stage %s (%d objects, saved %s)",
                  id, length(ck$objects), format(ck$saved)))
  invisible(names(ck$objects))
}

run_pipeline <- function(args = character()) {
  opt <- .parse_args(args)
  st  <- pipeline_stages()
  if (opt$list) { print(st[, c("id", "name")], row.names = FALSE); return(invisible(st)) }

  sel <- st$id
  if (!is.null(opt$only)) sel <- intersect(st$id, opt$only)
  if (!is.null(opt$from)) sel <- sel[sel >= opt$from]
  if (!is.null(opt$to))   sel <- sel[sel <= opt$to]
  if (!length(sel)) stop("no stages selected")
  if (!"00" %in% sel) sel <- c("00", sel)    # setup (packages, functions) always runs

  dir.create(.run_dir, showWarnings = FALSE, recursive = TRUE)
  git <- .git_commit()
  run_id <- format(Sys.time(), "%Y%m%d-%H%M%S")
  ## The records of the run before this one are kept: a partial rerun (--only) would
  ## otherwise replace the commit, inputs and timings behind most of results/.
  old_info <- file.path(.run_dir, "run_info.tsv")
  if (file.exists(old_info)) {
    old_id <- sub("^run_id\t", "", readLines(old_info, n = 1L))
    keep <- file.path(.run_dir, "previous", old_id)
    dir.create(keep, showWarnings = FALSE, recursive = TRUE)
    f <- file.path(.run_dir, c("run_info.tsv", "input_manifest.tsv", "stage_timings.tsv", "sessionInfo.txt"))
    file.copy(f[file.exists(f)], keep, overwrite = TRUE)
  }
  writeLines(c(sprintf("run_id\t%s", run_id), sprintf("git_commit\t%s", git$commit),
               sprintf("git_dirty\t%s", git$dirty), sprintf("args\t%s", paste(args, collapse = " ")),
               sprintf("stages\t%s", paste(sel, collapse = ",")), sprintf("R\t%s", R.version.string),
               sprintf("seeds\t%s", if (opt$seed_stream) "one stream from stage 00" else
                       sprintf("set.seed(%d + stage)", cub_seed_base)),
               sprintf("strict\t%s", cub_strict()),
               sprintf("host\t%s", Sys.info()[["nodename"]]),
               sprintf("slurm_job\t%s", Sys.getenv("SLURM_JOB_ID", "none"))),
             file.path(.run_dir, "run_info.tsv"))
  .write_tsv(.input_manifest(), file.path(.run_dir, "input_manifest.tsv"))
  ## key numbers of the stages run now replace their rows from an earlier run
  kn <- file.path(.run_dir, "key_numbers.tsv")
  if (file.exists(kn)) {
    old <- utils::read.delim(kn, colClasses = c(stage = "character"), stringsAsFactors = FALSE)
    old <- old[!old$stage %in% sel, , drop = FALSE]
    if (nrow(old)) .write_tsv(old, kn) else file.remove(kn)
  }

  timings <- data.frame()
  snaps <- list()
  prev <- NULL
  for (id in sel) {
    row <- st[st$id == id, ]
    ## Resuming: anything but the stage right after the one just run needs the
    ## checkpoint written after the stage before it.
    if (id != "00" && !identical(prev, st$id[match(id, st$id) - 1L]))
      .load_checkpoint(st$id[match(id, st$id) - 1L])
    message(sprintf("\n[pipeline] ==== stage %s: %s ====", id, row$name))
    if (id != "00" && !opt$seed_stream) set.seed(cub_seed_base + as.integer(id))
    Sys.setenv(CUB_STAGE = id)
    t0 <- proc.time()[["elapsed"]]
    gc(reset = TRUE)
    ok <- tryCatch({
      source(row$file, local = globalenv(), echo = FALSE, print.eval = TRUE,
             keep.source = FALSE, encoding = "UTF-8")
      TRUE
    }, error = function(e) {
      writeLines(c(sprintf("stage\t%s", row$name), sprintf("error\t%s", conditionMessage(e)),
                   sprintf("call\t%s", paste(deparse(conditionCall(e)), collapse = " "))),
                 file.path(.run_dir, "FAILED.tsv"))
      message(sprintf("[pipeline] stage %s FAILED: %s", row$name, conditionMessage(e)))
      FALSE
    })
    mem <- sum(gc()[, 6])
    timings <- rbind(timings, data.frame(id = id, stage = row$name, ok = ok,
                                         seconds = round(proc.time()[["elapsed"]] - t0, 1),
                                         peak_mb = round(mem, 0)))
    .write_tsv(timings, file.path(.run_dir, "stage_timings.tsv"))
    if (!ok) stop(sprintf("pipeline stopped at stage %s (see %s)", row$name, file.path(.run_dir, "FAILED.tsv")),
                  call. = FALSE)
    if (opt$snapshot) {
      snaps[[id]] <- .snapshot(id)
      .write_tsv(do.call(rbind, snaps), file.path(.run_dir, "stage_objects.tsv"))
    }
    if (id == "00") .cub_setup_objects <<- ls(globalenv(), all.names = TRUE)
    if (opt$checkpoints && id != "00") .save_checkpoint(id)
    prev <- id
  }
  if (file.exists(file.path(.run_dir, "FAILED.tsv"))) file.remove(file.path(.run_dir, "FAILED.tsv"))
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(.run_dir, "sessionInfo.txt"))
  message(sprintf("[pipeline] done: %d stages in %.1f min", nrow(timings), sum(timings$seconds) / 60))
  invisible(timings)
}
