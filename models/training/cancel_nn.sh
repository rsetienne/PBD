#!/bin/bash
# Cancels ALL jobs of this PBD_NN run that are still in the queue (names pbdsim_, pbdmerge_, pbdtrain_, pbdval_, pbdml_, pbdreport) and nothing else.
#   bash cancel_nn.sh          shows the jobs and asks first
#   bash cancel_nn.sh yes      cancels without asking
# Finished work stays on disk, and bash submit_nn.sh production continues from there.
ids=$(squeue --me -h -o "%F %j" 2>/dev/null | awk '$2 ~ /^pbd(sim|merge|train|val|ml|report)/ {print $1}' | sort -u)
if [ -z "$ids" ]; then echo "no jobs of a PBD_NN run in the queue"; exit 0; fi
squeue --me -h -o "%i %j %T %M %R" | awk '$2 ~ /^pbd(sim|merge|train|val|ml|report)/'
if [ "$1" != yes ]; then read -r -p "cancel these jobs? (yes/no) " ans; [ "$ans" = yes ] || { echo "nothing cancelled"; exit 0; }; fi
echo $ids | xargs scancel && sleep 5 && echo "cancelled; still in the queue:" && squeue --me -h -o "%i %j %T" | awk '$2 ~ /^pbd/'
