#!/bin/bash
# Puts everything worth keeping from a run into ONE file:  bash collect_results.sh [trial|production]   ->  pbd_nn_<mode>_results.tar.gz
# (the two model files, validation results, maximum likelihood results, training histories, the draws given up, the report, the logs and a table of their run times and memory;
#  NOT the simulated trees and NOT the checkpoints).  The nnreport job runs it at the end; you can also run it by hand at any time (it only copies).
cd "$(dirname "$0")"; export MODE=${1:-production}; source ./config.sh
d=$RESULTS_NAME
[ -e $d ] && mv $d ${d}.old_$(date +%Y%m%d_%H%M%S)
mkdir -p $d/logs $d/ml
for model in $MODELS; do
  cp PBD_NN_${model}_$MODE.rds $d/ 2>/dev/null
  cp $RUN/val_${model}_val.rds $RUN/val_$model.log $RUN/check_r_vs_torch_$model.log $d/ 2>/dev/null
  cp $RUN/data_$model/data_summary.txt $d/data_summary_$model.txt 2>/dev/null; cp $RUN/data_$model/sim_summary.rds $d/sim_summary_$model.rds 2>/dev/null
  cp $RUN/data_$model/meta_check.rds $d/meta_check_$model.rds 2>/dev/null; cp $RUN/data_$model/check_brts.rds $d/check_brts_$model.rds 2>/dev/null; cp $RUN/data_$model/prior.rds $d/prior_$model.rds 2>/dev/null
  cp $RUN/data_$model/bad_draws.rds $d/bad_draws_$model.rds 2>/dev/null       # the draws given up (seed, rates, reason; since PBD 1.8.2)
  for f in $RUN/models_$model/summary*.json; do cp $f $d/$(basename $f .json)_$model.json 2>/dev/null; done
  for m in $RUN/models_$model/member*; do b=$(basename $m)
    cp $m/history.json $d/history_${model}_$b.json 2>/dev/null; cp $m/check_nll.txt $d/check_nll_${model}_$b.txt 2>/dev/null; cp $m/pass_seconds.txt $d/pass_seconds_${model}_$b.txt 2>/dev/null
  done
done
cp $RUN/ml/*.rds $d/ml/ 2>/dev/null
cp -r $RUN/report $d/ 2>/dev/null; cp $RUN/report.log $d/ 2>/dev/null
cp logs/*.out $d/logs/ 2>/dev/null
{ printf "log\tstate\tnode\tcores\treserved_time\tused_time\tmemory_reserved\tmemory_used\n"
  awk 'function val(l) { sub(/^[^:]*: */, "", l); sub(/ +$/, "", l); return l }
       function out() { printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n", f, st, no, co, rt, ut, mr, mu }
       FNR==1 { if (NR>1) out(); f=FILENAME; sub(/.*\//, "", f); st=no=co=rt=ut=mr=mu="" }
       /^Nodes /{no=val($0)} /^Cores /{co=val($0)} /^State /{st=val($0)} /^Reserved walltime/{rt=val($0)} /^Used walltime/{ut=val($0)} /^Total memory reserved/{mr=val($0)} /^Maximum memory used/{mu=val($0)}
       END { if (NR>0) out() }' logs/*.out 2>/dev/null | sort
} > $d/slurm_summary.tsv
command -v sacct > /dev/null 2>&1 && sacct -S $(date -d '10 days ago' +%F) --format=JobID,JobName%22,State,Elapsed,MaxRSS,ExitCode -X > $d/sacct.txt 2>/dev/null
{
  echo "collected $(date) from $(pwd), MODE=$MODE, run folder $RUN"
  for model in $MODELS; do
    nh=$(ls $d/history_${model}_member*.json 2>/dev/null | wc -l); nf=$(grep -l '"finished": true' $d/history_${model}_member*.json 2>/dev/null | wc -l)
    echo "$model: model file $([ -f $d/PBD_NN_${model}_$MODE.rds ] && echo yes || echo MISSING); validation $([ -f $d/val_${model}_val.rds ] && echo yes || echo MISSING); members finished $nf of $N_MEMBERS; ML results $(ls $d/ml/ml_${model}_*.rds 2>/dev/null | wc -l) of $(n_ml_tasks $model) tasks"
  done
  echo "report: $([ -f $d/report/report.md ] && echo yes || echo MISSING); logs: $(ls $d/logs/*.out 2>/dev/null | wc -l)"
  echo "jobs that did not end COMPLETED (from the Slurm reports): $(awk -F'\t' 'NR>1 && $2!="" && $2!="COMPLETED"' $d/slurm_summary.tsv | wc -l)"
} | tee $d/contents.txt
tar czf $d.tar.gz $d && echo "written: $d.tar.gz ($(du -h $d.tar.gz | cut -f1))"
