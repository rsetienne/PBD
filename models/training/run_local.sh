#!/bin/bash
# Runs the whole chain WITHOUT Slurm, on one computer: for a test of the scripts (trial) or a medium test (pilot).
#   NO_MODULES=1 PBD_LIB=/path/to/R/library PYTHON=/path/to/python [MODE=trial|pilot] [JOBS=2] bash run_local.sh
# JOBS simulation and maximum likelihood tasks run at the same time.  The same scripts as the Slurm jobs run.
set -e
cd "$(dirname "$0")"; export MODE=${MODE:-trial} NO_MODULES=${NO_MODULES:-1}; source ./config.sh
[ "$MODE" = production ] && { echo "the production run is far too big for one computer"; exit 1; }
export SLURM_SUBMIT_DIR=$PWD; mkdir -p logs $RUN/pools; J=${JOBS:-1}
for model in $MODELS; do
  seq 0 $N_TASKS | xargs -P $J -I{} env SLURM_ARRAY_TASK_ID={} bash -c "bash nn_sim.sh $model > logs/nn_sim_local_${model}_{}.out 2>&1"
  bash nn_merge.sh $model
  seq 0 $(( $(n_ml_tasks $model) - 1 )) | xargs -P $J -I{} env SLURM_ARRAY_TASK_ID={} bash -c "bash nn_ml.sh $model > logs/nn_ml_local_${model}_{}.out 2>&1"
  for k in $(seq 0 $((N_MEMBERS - 1))); do SLURM_ARRAY_TASK_ID=$k bash nn_train.sh $model; done
  bash nn_validate.sh $model
done
bash nn_report.sh
echo "ALL DONE $(date)"
