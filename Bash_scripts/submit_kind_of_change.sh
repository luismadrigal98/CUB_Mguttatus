#!/bin/bash
# Usage (login node, from the repo root):  bash Bash_scripts/submit_kind_of_change.sh
#
# Submits what stage 19 of main_CUB.R needs, then stage 19 itself:
#   1. introns, splice-proximal introns and UTRs again, now with the flanking bases of
#      every polarized site (CONTEXT_FASTA). Everything goes to data/context/, so the
#      files that other stages (or a running job) read are not touched.
#   2. main_CUB.R --only 19, once the three have finished.
# AFTER=<job id>   also wait for this job (a main_CUB run still in progress: stage 19 reads
#                  the checkpoints it writes, and both append to results/run/key_numbers.tsv)
# DRY_RUN=1        print the sbatch calls and submit nothing
# SFS_BOOT=<n>     bootstrap replicates of stage 19 (default 500)

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

VCF=${VCF:-/home/l338m483/scratch/VCF_lines/Lines187.to.IM767v2.1.vcf.gz}
GFF=data/Mguttatusvar_IM767_887_v2.1.gene.gff3
FASTA=data/Mguttatusvar_IM767_887_v2.0.fa
INTRON_J=data/divergence/intron_outgroup_JUNG1.fa.gz
INTRON_K=data/divergence/intron_outgroup_KONZA.fa.gz
UTR_J=data/mapping_controls/divergence/utr_outgroup_JUNG1.fa.gz
UTR_K=data/mapping_controls/divergence/utr_outgroup_KONZA.fa.gz
D=data/context

for f in "$VCF" "$GFF" "$FASTA" "$INTRON_J" "$INTRON_K" "$UTR_J" "$UTR_K"; do
  [[ -f "$f" ]] || { echo "ERROR: not found: $f" >&2; exit 1; }
done
if [[ ! -f pipeline/stages/19_sfs_by_kind_of_change.R ]] || ! grep -q -- --context-fasta miscellanea_code/calculate_intronic_twostatepi.py; then
  echo "ERROR: this checkout has no stage 19 or no --context-fasta: git pull first" >&2
  exit 1
fi

# Checked before anything is submitted: a dependency on a job slurm has forgotten is refused.
if [[ -n "${AFTER:-}" && -z "${DRY_RUN:-}" ]] && [[ -z "$(squeue -h -j "$AFTER" 2>/dev/null)" ]]; then
  echo "ERROR: job $AFTER is not in the queue. If it finished well, run this again without AFTER." >&2
  exit 1
fi

submit() {                       # prints the job id; the settings travel in the environment
  if [[ -n "${DRY_RUN:-}" ]]; then
    echo "sbatch $*   [REGION=${REGION:-} JUNCTION_WINDOW=${JUNCTION_WINDOW:-} POLARIZED_OUT=${POLARIZED_OUT:-} OUTGROUPS=${OUTGROUPS:-} CONTEXT_FASTA=${CONTEXT_FASTA:-}]" >&2
    echo DRYRUN
  else
    local id
    id=$(sbatch --parsable "$@")
    echo "${id%%;*}"             # "id;cluster" on federated systems
  fi
}
RUN=Bash_scripts/run_intronic_twostate.sh
[[ -n "${DRY_RUN:-}" ]] || mkdir -p "$D"
unset REGION JUNCTION_WINDOW MASKS POLARIZED_OUT OUTGROUPS CONTEXT_FASTA

INTRON=$(OUTGROUPS="JUNG1=$INTRON_J KONZA=$INTRON_K" CONTEXT_FASTA=$FASTA POLARIZED_OUT=$D/intron_polarized_sfs.csv \
  submit "$RUN" "$VCF" "$GFF" $D/intron_2_allele.csv $D/intron_sfs_by_gene.csv)
JUNCTION=$(JUNCTION_WINDOW=30,150 OUTGROUPS="JUNG1=$INTRON_J KONZA=$INTRON_K" CONTEXT_FASTA=$FASTA \
  POLARIZED_OUT=$D/intron_junction_polarized_sfs.csv \
  submit "$RUN" "$VCF" "$GFF" $D/intron_junction_2_allele.csv $D/intron_junction_sfs_by_gene.csv)
UTR=$(REGION=utr OUTGROUPS="JUNG1=$UTR_J KONZA=$UTR_K" CONTEXT_FASTA=$FASTA POLARIZED_OUT=$D/utr_polarized_sfs.csv \
  submit "$RUN" "$VCF" "$GFF" $D/utr_2_allele.csv $D/utr_sfs_by_gene.csv)
STAGE19=$(submit --dependency="afterok:$INTRON:$JUNCTION:$UTR${AFTER:+:$AFTER}" Bash_scripts/run_main_CUB.sh --only 19)

echo "introns $INTRON   splice-proximal $JUNCTION   UTRs $UTR   stage 19 $STAGE19 (after all of them${AFTER:+ and $AFTER})"
