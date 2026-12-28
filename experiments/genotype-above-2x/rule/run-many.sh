#!/usr/bin/env bash
# run.sh for several tests at the same time, PROCESSES each: run-many.sh PROCESSES TAG REGIONS.txt|all "INPUTS" TEST...
set -euxo pipefail
n=$1; g=$2; r=$3; i=$4; shift 4; p=()
for t in "$@"; do SLURM_CPUS_PER_TASK=$n bash run.sh "$g" "$r" "$i" "$t" & p+=($!); done
for x in "${p[@]}"; do wait "$x"; done
