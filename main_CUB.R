##' @title CUB in Mimulus guttatus: paper pipeline (driver)
##' @author Luis Javier Madrigal-Roca & John K. Kelly
##'
##' The pipeline lives in pipeline/stages/NN_name.R, one file per Results
##' section, run in order in one R session by pipeline/runtime.R. Until
##' 2026-11-26 it was a single 4,244-line script, preserved verbatim at
##' archive/main_CUB_monolith_2026-11-26.R; the stage files concatenate back to
##' it exactly when first split (tests/test_pipeline_static.R reports how much
##' of each stage is still verbatim). See pipeline/README.md.
##'
##' Usage (from the repository root):
##'   Rscript main_CUB.R                 # every stage
##'   Rscript main_CUB.R --list          # stage ids and names
##'   Rscript main_CUB.R --from 14       # resume at stage 14 from the checkpoint after 13
##'   Rscript main_CUB.R --only 14,15    # rerun selected stages from checkpoints
##'   Rscript main_CUB.R --to 06         # stop after stage 06
##' On the cluster: sbatch Bash_scripts/run_main_CUB.sh [same options]
##'
##' Each run writes results/run/: run_info.tsv (commit, R, host, job),
##' input_manifest.tsv (md5 of every file under data/), stage_timings.tsv,
##' sessionInfo.txt, and FAILED.tsv if a stage stops the run.
##' ____________________________________________________________________________

source("pipeline/runtime.R")
run_pipeline(commandArgs(trailingOnly = TRUE))
