##' Static pre-flight for the staged pipeline (seconds, no data needed).
##'
##'   1. Every stage file parses.
##'   2. Every function a stage calls exists once stage 00's packages and src/
##'      modules are loaded, or is defined by an earlier stage (catches a module
##'      or package dropped from the lists in 00_setup.R before an hours-long
##'      run finds it).
##'   3. Every required package is installed.
##'   4. No stage sets a figure title or subtitle.
##'   5. The stages concatenate back to the archived single script except where
##'      they were deliberately edited (reported, not failed).
##'
##' Run from the repository root: Rscript tests/test_pipeline_static.R
##' ____________________________________________________________________________

stages <- sort(list.files("pipeline/stages", pattern = "^[0-9]{2}_.*\\.R$", full.names = TRUE))
fail <- character()

## 1. parse
for (f in stages) tryCatch(parse(f), error = function(e) fail <<- c(fail, sprintf("parse %s: %s", f, conditionMessage(e))))

## package and module lists, evaluated from stage 00 without running it
setup <- parse(stages[1])
grab <- function(nm) {
  for (e in setup) if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name(nm)))
    return(eval(e[[3]]))
  stop("not found in 00_setup.R: ", nm)
}
pk <- grab("required_libraries"); ns_only <- grab("namespace_only"); mods <- grab("pipeline_src_files")

## 3. packages installed
miss <- c(pk, ns_only)[!vapply(c(pk, ns_only), requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) fail <- c(fail, paste("packages not installed:", paste(miss, collapse = ", ")))

## 2. every called function resolves
env <- new.env()
for (m in mods) {
  p <- file.path("src", m)
  if (!file.exists(p)) { fail <- c(fail, paste("module missing:", p)); next }
  sys.source(p, envir = env, keep.source = FALSE)
}
known <- c(ls(env, all.names = TRUE),
           unlist(lapply(intersect(c(pk, ns_only, "base", "stats", "utils", "graphics", "grDevices", "methods",
                                     "tools", "parallel", "future", "future.apply", "tibble"),
                                   rownames(installed.packages())), getNamespaceExports)),
           ls(baseenv(), all.names = TRUE),
           "cub_require", "cub_strict", "cub_report", "run_pipeline", ".check_data_version",   # pipeline/runtime.R
           "set_environment",                             # sourced first by stage 00
           ".",                                           # data.table's alias for list()
           "italic", "bold", "plain", "bolditalic", "hat", "bar", "frac", "atop")  # plotmath
defined_by_stages <- character()
for (f in stages) {
  pd <- utils::getParseData(parse(f, keep.source = TRUE))
  term <- pd[pd$terminal, ]
  i <- which(term$token == "SYMBOL_FUNCTION_CALL")
  prev <- c("", term$token)[i]
  calls <- unique(gsub("`", "", term$text[i][!prev %in% c("NS_GET", "NS_GET_INT", "'$'", "'@'")]))
  ## functions a stage defines at top level (e.g. .go_dotplot) or locally
  ex <- parse(f)
  for (e in ex) if (is.call(e) && (identical(e[[1]], as.name("<-")) || identical(e[[1]], as.name("="))) &&
                    is.name(e[[2]]) && is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function")))
    defined_by_stages <- c(defined_by_stages, as.character(e[[2]]))
  ## any name assigned anywhere in the stage (functions defined inside if-blocks or
  ## inside other functions, e.g. get_np, empty_plot)
  nxt <- c(term$token[-1], "")
  local_fun <- unique(term$text[term$token == "SYMBOL" & nxt %in% c("LEFT_ASSIGN", "EQ_ASSIGN")])
  unresolved <- setdiff(calls, c(known, defined_by_stages, local_fun))
  if (length(unresolved)) fail <- c(fail, sprintf("%s calls undefined: %s", basename(f), paste(unresolved, collapse = ", ")))
}

## 4. no titles in stage figures
for (f in stages) {
  l <- readLines(f, warn = FALSE)
  hit <- grep("(^|[^.a-z_])(title|subtitle)[[:space:]]*=[[:space:]]*[^N[:space:]]", l)
  hit <- hit[!grepl("legend|axis|strip|plot\\.title|title *= *title|#", l[hit])]
  if (length(hit)) fail <- c(fail, sprintf("%s sets a figure title at line(s) %s", basename(f), paste(hit, collapse = ",")))
}

## 5. provenance against the archived single script (informative only)
mono <- readLines("archive/main_CUB_monolith_2026-11-26.R", warn = FALSE)
for (f in stages) {
  l <- readLines(f, warn = FALSE)
  shared <- sum(l %in% mono)
  cat(sprintf("%-45s %5d lines, %5.1f%% verbatim from the single script\n", basename(f), length(l),
              100 * shared / max(1, length(l))))
}

if (length(fail)) { cat("\nFAILED:\n", paste0("  ", fail, "\n"), sep = ""); quit(status = 1L) }
cat("\nStatic pipeline checks passed\n")
