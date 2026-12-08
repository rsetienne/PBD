#!/bin/bash
# Step 3: train one member of the ensemble per array task:  sbatch --array=0-4 nn_train.sh full     (trial: --array=0-0)
# The member writes its state after every pass (train_mdn.py --resume).  If it has not finished after TRAIN_MAX_MIN minutes (config.sh), it PAUSES:
# the job ends with exit code 3 and the next submission of the same member continues after the last finished pass (bash submit_nn.sh production again).
# A member that has finished is skipped.
#SBATCH --job-name=nn_train
#SBATCH --time=23:50:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4
#SBATCH --output=logs/nn_train_%x_%A_%a.out
set -e
cd "${SLURM_SUBMIT_DIR:-$PWD}"; source ./config.sh; load_py
model=$1; k=${SLURM_ARRAY_TASK_ID:?this script is an array task}
if grep -q '"finished": true' $RUN/models_$model/member$k/history.json 2>/dev/null; then echo "member $k of $model is already finished: nothing to do"; exit 0; fi
echo "member $k of $model on $(hostname), $(date)"; $PYTHON -c "import torch, numpy; print('torch', torch.__version__, 'numpy', numpy.__version__)"
[ -f $RUN/models_$model/member$k/checkpoint.pt ] && echo "a checkpoint exists: the training continues where it stopped"
NTRAIN=$(awk '{print $4}' $RUN/data_$model/dims.txt)
$PYTHON train_mdn.py --data $RUN/data_$model --ntrain $NTRAIN --out $RUN/models_$model --first $k --nmembers 1 \
        --epochs $EPOCHS --patience $PATIENCE --threads ${SLURM_CPUS_PER_TASK:-4} --max-minutes $TRAIN_MAX_MIN --resume
echo "finished $(date)"
