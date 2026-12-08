#!/bin/bash
# Step 2: merge the pool files into the binary training files.  submit_nn.sh submits it after the simulation tasks:  sbatch nn_merge.sh full
#SBATCH --job-name=nn_merge
#SBATCH --time=01:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/nn_merge_%x_%j.out
set -e
cd "${SLURM_SUBMIT_DIR:-$PWD}"; source ./config.sh; load_r
model=$1
if [ -f $RUN/data_$model/dims.txt ]; then echo "$RUN/data_$model is already merged: nothing to do"; exit 0; fi
Rscript merge_stream.R $model $RUN/pools $RUN/data_$model.tmp $N_TASKS
rm -rf $RUN/data_$model; mv $RUN/data_$model.tmp $RUN/data_$model
echo "finished $(date)"
