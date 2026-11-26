#!/bin/bash
# Usage: sbatch Bash_scripts/run_main_CUB.sh [main_CUB.R options]
#   sbatch Bash_scripts/run_main_CUB.sh                 # every stage
#   sbatch Bash_scripts/run_main_CUB.sh --from 14       # resume at stage 14
#   sbatch Bash_scripts/run_main_CUB.sh --only 15       # rerun one stage from its checkpoint
#
# Chain it after the intronic tables:
#   JID=$(OUTGROUPS="..." sbatch --parsable Bash_scripts/run_intronic_twostate.sh ...)
#   sbatch --dependency=afterok:$JID Bash_scripts/run_main_CUB.sh
#
# A job script, not `sbatch --wrap`: --wrap runs under /bin/sh, where conda's
# activation fails on a bash-completion file of the PyR environment
# (`_gdal2tiles.py': not a valid identifier) and the job dies at once (jobs
# 33314766 and 33347438, 2026-11-19/20).
#
# Writes results/ (outputs), results/run/ (run_info, input checksums, stage
# timings, sessionInfo, FAILED.tsv on error) and results/checkpoints/.

#SBATCH --job-name=main_CUB
#SBATCH --partition=eeb,kelly,kucg
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=24:00:00
#SBATCH --output=main_CUB_%j.log
#SBATCH --error=main_CUB_%j.log
#SBATCH --mail-user=madrigalrocalj@ku.edu
#SBATCH --mail-type=END,FAIL

set -euo pipefail

if command -v module >/dev/null 2>&1; then
  module load conda
fi
if command -v conda >/dev/null 2>&1; then
  set +u  # conda's activation scripts reference unset variables
  eval "$(conda shell.bash hook)"
  conda activate PyR
  set -u
fi

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO_ROOT=${WORKDIR:-$(cd "$SCRIPT_DIR/.." && pwd)}
[[ -f "$REPO_ROOT/main_CUB.R" ]] || REPO_ROOT=/home/l338m483/scratch/CUB/CUB_Mguttatus
cd "$REPO_ROOT"

echo "Job: ${SLURM_JOB_ID:-local}  host: $(hostname)  cpus: ${SLURM_CPUS_PER_TASK:-?}  repo: $REPO_ROOT"
echo "Commit: $(git rev-parse --short HEAD 2>/dev/null || echo unknown)  R: $(Rscript -e 'cat(R.version.string)')"
echo "Options: $*"

Rscript main_CUB.R "$@"

echo "Finished: $(date)"
