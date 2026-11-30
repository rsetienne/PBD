#!/bin/bash
# Step 4: build the model file and check it on the held-out check trees:  sbatch nn_validate.sh full
# Result: PBD_NN_<model>_<mode>.rds (the model file for PBD_NN), $RUN/val_<model>_val.rds (all results), $RUN/val_<model>.log
#SBATCH --job-name=nn_val
#SBATCH --time=04:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/nn_val_%x_%j.out
set -eo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"; source ./config.sh; load_r
model=$1
nm=$(grep -l '"finished": true' $RUN/models_$model/member*/history.json 2>/dev/null | wc -l || true); echo "finished members: $nm (expected $N_MEMBERS)"
if [ "$nm" -ne "$N_MEMBERS" ]; then
  np=$(grep -l '"paused": true' $RUN/models_$model/member*/history.json 2>/dev/null | wc -l || true)
  echo "ERROR: not all members have finished ($np paused at the time limit of their job). Cancel the jobs that still wait (bash cancel_nn.sh) and run"
  echo "       bash submit_nn.sh $MODE   again: finished steps are skipped and a paused member continues after its last finished pass."; exit 1
fi
nt=$(grep -l '"stopped_by": "time limit"' $RUN/models_$model/member*/history.json 2>/dev/null | wc -l || true); [ "$nt" -eq 0 ] || echo "WARNING: $nt member(s) stopped at the time limit before the learning rate reached zero"
Rscript check_r_vs_torch.R $RUN/models_$model 2>&1 | tee $RUN/check_r_vs_torch_$model.log
Rscript validate_prod.R $RUN/data_$model $model $RUN/models_$model $RUN/val_$model $NDRAWS 2>&1 | tee $RUN/val_$model.log
cp $RUN/val_${model}_model.rds PBD_NN_${model}_$MODE.rds
echo "model file: PBD_NN_${model}_$MODE.rds"; echo "finished $(date)"
