#!/bin/bash
# Submits ONLY the validation of both networks and the report (not simulation, merge, training or maximum likelihood), e.g. when the training has
# finished but the validation or the report failed, or after a correction of nn_validate.sh / validate_prod.R / report_prod.R:
#   bash submit_validation.sh trial|production
# A validation job waits for the training job of its model if that is still in the queue; the report waits for both validations and for the maximum
# likelihood jobs that are still in the queue.
set -e
cd "$(dirname "$0")"
export MODE=${1:-trial}; source ./config.sh
mkdir -p logs
ex="--export=ALL,MODE=$MODE,R_MODULE=$R_MODULE,PY_MODULE=$PY_MODULE,PBD_LIB=$PBD_LIB"
jv=""; jml=""
for model in $MODELS; do
  tj=""; mj=""
  if command -v squeue > /dev/null 2>&1; then tj=$(squeue --me -h --name=pbdtrain_$model -o %F 2>/dev/null | sort -u | head -n 1); mj=$(squeue --me -h --name=pbdml_$model -o %F 2>/dev/null | sort -u | head -n 1); fi
  dep=""; [ -n "$tj" ] && dep="--dependency=afterok:$tj"
  jx=$(sbatch --parsable $dep --time=$T_VAL --mem=$MEM_VAL $ex --job-name=pbdval_$model nn_validate.sh $model)
  echo "$model: validation $jx $([ -n "$tj" ] && echo "(waits for the training job $tj)")"; jv="$jv:$jx"; [ -n "$mj" ] && jml="$jml:$mj"
done
dep="--dependency=afterok$jv"; [ -n "$jml" ] && dep="$dep,afterany$jml"
jr=$(sbatch --parsable $dep --time=$T_REPORT $ex --job-name=pbdreport nn_report.sh)
echo "report $jr"
