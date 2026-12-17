#!/bin/bash
# Re-simulates the draws that the production run gave up at the emergency brake (and at the time limit), from their stored seeds, with a much higher
# limit on the living lineages (RERUN_MAX_LINEAGES, config.sh), to find out how many trees of the window they would have given:
#   bash submit_rerun.sh [production]
# Needs the merged data of the run (run_v2/data_<model>/bad_draws.rds and meta_train.rds).  RERUN_N draws per model (a fixed random sample; RERUN_N=all
# for all of them), RERUN_PER_TASK per array task, MEM_RERUN memory per task.  Results: run_v2/rerun/rerun_summary.txt (and rerun_results_<model>.rds).
# Submitting again is safe: the sample is kept and finished tasks are skipped.  To start a new sample (e.g. a larger one), remove run_v2/rerun first.
set -e
cd "$(dirname "$0")"
export MODE=${1:-production}; source ./config.sh
mkdir -p logs $RUN/rerun
ex="--export=ALL,MODE=$MODE,R_MODULE=$R_MODULE,PBD_LIB=$PBD_LIB,RERUN_N=$RERUN_N,RERUN_PER_TASK=$RERUN_PER_TASK,RERUN_MAX_LINEAGES=$RERUN_MAX_LINEAGES,RERUN_TIME_LIMIT=$RERUN_TIME_LIMIT"
load_r
dep=""
for model in $MODELS; do
  [ -f $RUN/data_$model/bad_draws.rds ] || { echo "$RUN/data_$model/bad_draws.rds is missing: the run has not been merged"; exit 1; }
  s=$RUN/rerun/sample_$model.rds
  if [ -f $s ]; then echo "$s exists: the same draws are used"; else Rscript rerun_setup.R $model $RUN/data_$model $s $RERUN_N; fi
  nd=$(Rscript -e "cat(nrow(readRDS('$s')\$draws))"); nt=$(( (nd + RERUN_PER_TASK - 1) / RERUN_PER_TASK ))
  j=$(sbatch --parsable --array=0-$((nt - 1)) --time=$T_RERUN --mem=$MEM_RERUN $ex --job-name=pbdrerun_$model nn_rerun.sh $model)
  echo "$model: $nd draws in $nt tasks: job $j"; dep="$dep:$j"
done
js=$(sbatch --parsable --dependency=afterany$dep --time=$T_RERUN_SUMMARY --mem=$MEM_RERUN_SUMMARY $ex --job-name=pbdrerunsum nn_rerun_summary.sh)
echo "summary $js (after all tasks): $RUN/rerun/rerun_summary.txt"
echo "follow with:  squeue --me"
