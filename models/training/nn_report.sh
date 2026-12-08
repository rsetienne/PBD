#!/bin/bash
# Step 6: tables and figures (validation of both networks, comparison with maximum likelihood) and one results tarball:  sbatch nn_report.sh
#SBATCH --job-name=nn_report
#SBATCH --time=02:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/nn_report_%j.out
set -eo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"; source ./config.sh; load_r
Rscript report_prod.R $RUN $RUN/report PBD_NN_full_$MODE.rds PBD_NN_equal_b_$MODE.rds 2>&1 | tee $RUN/report.log
bash collect_results.sh $MODE
echo "finished $(date)"
