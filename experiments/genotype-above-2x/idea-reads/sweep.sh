#!/usr/bin/env bash
# TILE=1: also the virtual pairs, KEEP=1: the fits stay on disk
# One fit after the other with other parameters, each with the same grid of rules, on one node: sweep.sh NAME INPUT GRID SETTING...   SETTING = TAG:name=value,name=value
#   octopus01: sweep.sh submit NAME INPUT GRID CPUS "sbatch options" SETTING...   tables/sweep.TAG.INPUT.tsv, done/sweep.NAME.done
set -euo pipefail
G=/moosefs/guarracino/impg-paper/genotype-above-2x; D=$G/ideas/reads; S=$(cd "$(dirname "$0")" && pwd); export PYTHONDONTWRITEBYTECODE=1 NUMBA_CACHE_DIR=/tmp/numba.above2x.reads TESTS="cmrg-hprc cmrg-5X cmrg-2X cmrg-1X"
if [ "$1" = submit ]; then n=$2; i=$3; g=$4; c=$5; o=$6; shift 6; rm -f "$D/done/sweep.$n.done"; X=$D/run/sweep.$n.$(date +%s); mkdir -p "$X"; cp "$S"/* "$X/"; sbatch --parsable -D /tmp -c "$c" -J "above2x.reads.sweep" -t 1-00:00:00 -o "$D/logs/sweep.$n.log" $o --wrap "bash $X/sweep.sh $n $i $g $*; echo \$? > $D/done/sweep.$n.done"; exit; fi
n=$1; i=$2; g=$3; shift 3
for x in "$@"; do t=${x%%:*}; p=$(echo "${x#*:}" | tr ',' ' '); echo "[$(date '+%F %T %Z')] $t $i on $(hostname -s): $p"
  bash "$S/fit.sh" run "$t" "$i" tune $p | tail -1; if [ -n "${TILE:-}" ]; then TESTS=tile bash "$S/fit.sh" run "$t" "$i" tune $p | tail -1; fi; $G/env/bin/python "$S/tune.py" "$i" "$t" "$SLURM_CPUS_PER_TASK" "$D/tables/sweep.$t.$i.tsv" "$g"; [ -n "${KEEP:-}" ] || rm -r "${D:?}/fit/${t:?}/$i"; done
echo "[$(date '+%F %T %Z')] end"
