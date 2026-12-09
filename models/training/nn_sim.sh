#!/bin/bash
# Step 1: simulate trees.  One array task = one pool file.  Tasks 0..N_TASKS-1: training trees; task N_TASKS: the held-out check trees (with their branching times).
# Do not run by hand; submit_nn.sh submits it:  sbatch --array=0-100 nn_sim.sh full.  A finished task is skipped, so resubmitting only redoes the missing tasks.
#SBATCH --job-name=nn_sim
#SBATCH --time=08:00:00
#SBATCH --mem=3G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/nn_sim_%x_%A_%a.out
set -e
cd "${SLURM_SUBMIT_DIR:-$PWD}"; source ./config.sh; load_r
model=$1; t=${SLURM_ARRAY_TASK_ID:?this script is an array task}
if [ "$t" -ge "$N_TASKS" ]; then n=$N_CHECK; keep=1; else n=$N_PER_TASK; keep=0; fi
mkdir -p $RUN/pools; out=$RUN/pools/pool_${model}_$(printf %03d "$t").rds
if [ -s "$out" ]; then echo "$out exists: nothing to do"; exit 0; fi
seed0=$(( $(seed_base $model) + t * SEEDS_PER_TASK ))
echo "task $t of $model on $(hostname): $n trees, seeds from $seed0, started $(date)"
Rscript sim_task.R $model $n $seed0 "$out.tmp" $keep
mv "$out.tmp" "$out"
echo "finished $(date)"
