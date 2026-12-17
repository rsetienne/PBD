#!/bin/bash
# Re-simulation of the draws given up: the summary (after all tasks).  submit_rerun.sh submits it; it can also be run by hand at any time:
#   sbatch --mem=24G nn_rerun_summary.sh      (or, for a look at the tasks finished so far:  bash nn_rerun_summary.sh  on an interactive node)
#SBATCH --job-name=nn_rerun_summary
#SBATCH --time=01:00:00
#SBATCH --mem=24G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/nn_rerun_summary_%j.out
set -e
cd "${SLURM_SUBMIT_DIR:-$PWD}"; source ./config.sh; load_r
Rscript rerun_summary.R $RUN $MODELS
echo "written: $RUN/rerun/rerun_summary.txt"
