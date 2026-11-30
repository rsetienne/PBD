#!/bin/bash
# What is done so far:  bash status_nn.sh [trial|production]
cd "$(dirname "$0")"; export MODE=${1:-production}; source ./config.sh
for model in $MODELS; do
  np=$(ls $RUN/pools/pool_${model}_*.rds 2>/dev/null | wc -l || true); nm=$(ls -d $RUN/models_$model/member* 2>/dev/null | wc -l || true)
  nd=$(grep -l '"finished": true' $RUN/models_$model/member*/history.json 2>/dev/null | wc -l || true); npz=$(grep -l '"paused": true' $RUN/models_$model/member*/history.json 2>/dev/null | wc -l || true)
  nml=$(ls $RUN/ml/ml_${model}_*.rds 2>/dev/null | wc -l || true)
  echo "$model: pools $np of $((N_TASKS + 1)); merged: $([ -f $RUN/data_$model/dims.txt ] && cat $RUN/data_$model/dims.txt || echo no); members started $nm, finished $nd of $N_MEMBERS, paused $npz; validation: $([ -f $RUN/val_${model}_val.rds ] && echo done || echo no); maximum likelihood tasks $nml of $(n_ml_tasks $model)"
  [ "$npz" -gt 0 ] && echo "   $npz member(s) PAUSED at the time limit of their job: when no pbdtrain job of $model runs any more, cancel the waiting jobs (bash cancel_nn.sh) and run bash submit_nn.sh $MODE again"
done
echo "report: $([ -f $RUN/report/report.md ] && echo done || echo no);  results tarball: $([ -f $RESULTS_NAME.tar.gz ] && echo yes || echo no)"
echo "--- jobs in the queue (id, name, state, time used, reason or node):"
if command -v squeue > /dev/null 2>&1; then squeue --me -h -o "%i %j %T %M %R" 2>/dev/null | grep -E ' pbd' | sort -k2,2 -k1,1 | head -60; else echo "(squeue not found here)"; fi
echo "--- last line of the newest training logs:"
for model in $MODELS; do
  for f in $(ls -t logs/nn_train_pbdtrain_${model}_*.out 2>/dev/null | head -$N_MEMBERS); do echo "$model: $(basename $f): $(grep -E 'pass [0-9]+:|stopped by|PAUSED' $f | tail -n 1 | cut -c1-150)"; done
done
