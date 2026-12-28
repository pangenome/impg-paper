#!/usr/bin/env bash
# From the read files to the calls of the two fixed rules, in calls/RULE.INPUT.TEST.PART.tsv.
#   make.sh submit INPUT PART CPUS "sbatch options" TEST...   octopus01, exit code in done/make.INPUT.PART.done, log in logs/make.INPUT.PART.log
#   make.sh INPUT PART TEST...                                in a job. INPUT = impgd, impgw or syng, PART = tune, hold or all (hold and all need HOLD=yes)
set -euo pipefail
G=/moosefs/guarracino/impg-paper/genotype-above-2x; D=$G/ideas/reads; S=$(cd "$(dirname "$0")" && pwd); export PYTHONDONTWRITEBYTECODE=1 NUMBA_CACHE_DIR=/tmp/numba.above2x.reads
if [ "$1" = submit ]; then i=$2; p=$3; c=$4; o=$5; shift 5; n=make.$i.$p; echo running > "$D/done/$n.done"; X=$D/run/$n.$(date +%s); mkdir -p "$X"; cp "$S"/* "$X/"; sbatch --parsable -D /tmp -c "$c" -J "above2x.reads.$n" -t 1-00:00:00 -o "$D/logs/$n.log" $o --wrap "HOLD=${HOLD:-} bash $X/make.sh $i $p $*; echo \$? > $D/done/$n.done"; exit; fi
i=$1; p=$2; shift 2; case $i in impgd|impgw) f="sd=0 edit=2";; syng) f="sd=0";; esac; tag=fixed
v=""; for t in "$@"; do case $t in cmrg-hprc|cmrg-?X) [[ " $v " == *" tile "* ]] || v="$v tile";; *) v="$v tile.$t";; esac; done   # the panels of these tests
echo "[$(date '+%F %T %Z')] $i $p: tests $*, virtual pairs $v, fit $f"
TESTS="$*" bash "$S/fit.sh" run "$tag" "$i" "$p" $f; TESTS="${v# }" bash "$S/fit.sh" run "$tag" "$i" "$p" $f
"$G/env/bin/python" "$S/calls.py" "$i" "$tag" "$SLURM_CPUS_PER_TASK" "$p" "$@"; echo "[$(date '+%F %T %Z')] end"
