#!/bin/bash
# Re-simulation of the draws given up: one array task (RERUN_PER_TASK draws).  Do not run by hand; submit_rerun.sh submits it.
# A finished task is skipped, so submitting again only redoes the missing tasks.
#SBATCH --job-name=nn_rerun
#SBATCH --time=12:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/nn_rerun_%x_%A_%a.out
set -e
cd "${SLURM_SUBMIT_DIR:-$PWD}"; source ./config.sh; load_r
model=$1; t=${SLURM_ARRAY_TASK_ID:?this script is an array task}
out=$RUN/rerun/rerun_${model}_$(printf %04d "$t").rds
if [ -s "$out" ]; then echo "$out exists: nothing to do"; exit 0; fi
echo "re-simulation of the draws given up, $model, task $t on $(hostname): limit $RERUN_MAX_LINEAGES lineages, $RERUN_TIME_LIMIT s per draw, started $(date)"
Rscript rerun_task.R $model $RUN/rerun/sample_$model.rds $t $RERUN_PER_TASK "$out.tmp"
mv "$out.tmp" "$out"
echo "finished $(date)"
