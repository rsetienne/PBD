#!/bin/bash
# Submits the whole PBD_NN chain for both models, with job dependencies:
#   simulation (array) -> merge -> training (array of members) -> validation ---------\
#                               \-> maximum likelihood on check trees (array) ---------> report (+ one results tarball)
#   bash submit_nn.sh trial          tiny sizes, folder trial_v2/ (run this first and look at the result)
#   bash submit_nn.sh production     the real run, folder run_v2/
# Run it from this folder, which must be on /scratch.  A step starts only if the step before it finished without error (afterok); the report also starts
# when some maximum likelihood tasks failed (afterany) and reports what is there.  Submitting again after a failure (or after a member paused at the time
# limit of its job) is safe: finished pool files, merges, members and maximum likelihood tasks are skipped, and a paused member continues.
set -e
cd "$(dirname "$0")"
export MODE=${1:-trial}; source ./config.sh
if command -v squeue > /dev/null 2>&1 && [ -z "$FORCE" ]; then
  nq=$(squeue --me -h -o %j 2>/dev/null | grep -cE '^pbd(sim|merge|train|val|ml|report)' || true)
  if [ "$nq" -gt 0 ]; then
    echo "STOP: $nq job(s) of a PBD_NN run are still in the queue (look with: squeue --me)."
    echo "Submitting again would start a second chain that writes into the same folder. Wait until they have finished, or cancel them first: bash cancel_nn.sh"
    echo "Only if you are sure:  FORCE=1 bash submit_nn.sh $MODE"; exit 1
  fi
fi
if [ ! -d $RUN ] && [ -d logs ] && [ -n "$(ls -A logs 2>/dev/null)" ]; then mv logs logs_before_$(date +%Y%m%d_%H%M%S); echo "the logs of earlier runs were moved to logs_before_*"; fi
mkdir -p logs $RUN
ex="--export=ALL,MODE=$MODE,R_MODULE=$R_MODULE,PY_MODULE=$PY_MODULE,PBD_LIB=$PBD_LIB"
jv=""; jmlall=""
for model in $MODELS; do
  thr=""; [ "${SIM_THROTTLE:-0}" -gt 0 ] && thr="%$SIM_THROTTLE"
  js=$(sbatch --parsable --array=0-$N_TASKS$thr --time=$T_SIM --mem=$MEM_SIM $ex --job-name=pbdsim_$model nn_sim.sh $model)
  jm=$(sbatch --parsable --dependency=afterok:$js --time=$T_MERGE --mem=$MEM_MERGE $ex --job-name=pbdmerge_$model nn_merge.sh $model)
  jt=$(sbatch --parsable --dependency=afterok:$jm --array=0-$((N_MEMBERS - 1)) --time=$T_TRAIN --mem=$MEM_TRAIN --cpus-per-task=$CPUS_TRAIN $ex --job-name=pbdtrain_$model nn_train.sh $model)
  jx=$(sbatch --parsable --dependency=afterok:$jt --time=$T_VAL --mem=$MEM_VAL $ex --job-name=pbdval_$model nn_validate.sh $model)
  jml=$(sbatch --parsable --dependency=afterok:$jm --array=0-$(( $(n_ml_tasks $model) - 1 )) --time=$T_ML --mem=$MEM_ML $ex --job-name=pbdml_$model nn_ml.sh $model)
  echo "$model: simulation $js -> merge $jm -> training $jt -> validation $jx;   maximum likelihood $jml (after the merge)"
  jv="$jv:$jx"; jmlall="$jmlall:$jml"
done
jr=$(sbatch --parsable --dependency=afterok$jv,afterany$jmlall --time=$T_REPORT $ex --job-name=pbdreport nn_report.sh)
echo "report $jr"
echo "follow with:  squeue --me      and      bash status_nn.sh $MODE"
