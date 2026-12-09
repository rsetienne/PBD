#!/bin/bash
# Step 5 (parallel to the training): maximum likelihood on the check trees of a model, ML_PER_TASK trees per array task:  sbatch --array=0-99 nn_ml.sh equal_b
# Needs only the merged data (check_brts.rds, meta_check.rds).  A finished task is skipped.
#SBATCH --job-name=nn_ml
#SBATCH --time=12:00:00
#SBATCH --mem=3G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/nn_ml_%x_%A_%a.out
set -e
cd "${SLURM_SUBMIT_DIR:-$PWD}"; source ./config.sh; load_r
model=$1; t=${SLURM_ARRAY_TASK_ID:?this script is an array task}
mkdir -p $RUN/ml; out=$RUN/ml/ml_${model}_$(printf %04d "$t").rds
if [ -s "$out" ]; then echo "$out exists: nothing to do"; exit 0; fi
echo "maximum likelihood, $model, task $t on $(hostname), $(date)"
Rscript ml_task.R $model $RUN/data_$model $t $ML_PER_TASK $(n_ml $model) "$out.tmp" ${ML_MAX_SEC:-1800}
mv "$out.tmp" "$out"
echo "finished $(date)"
