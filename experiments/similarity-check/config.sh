# impg similarity against programs that are not impg. Work directory on moosefs, node octopus02.
W=/moosefs/guarracino/tmp/impg-paper/similarity-check
L=/scratch/guarracino/tmp/impg-paper/similarity-check
IN=/moosefs/guarracino/tmp/impg-paper/night-recheck/input
FA=$IN/sub48.fa
PAF=$IN/sub48.paf
GENES=$IN/y12.candidates.bed
SPECIES=/moosefs/guarracino/tmp/impg-paper/sub48-y3/input/sub48.species.tsv
IDX=$W/index/sub48.impg
IMPG0=/moosefs/guarracino/tools/impg-main-46ffa18/impg
BUILD=/moosefs/guarracino/tmp/impg-paper/hprc-index/build-46ffa18/target/release  # impg runs the gfaffix next to its own binary
IMPG=$W/bin/impg
GFAFFIX=$W/bin/gfaffix
PROF=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin
PY="/moosefs/guarracino/tools/env-numpy/bin/python3 -I"
TIME=/moosefs/guarracino/tmp/impg-paper/hprc-index/shredtools-env/bin/time
D=25k
export TZ=CET-1 PATH=$PROF:$PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1  # numpy takes every CPU of the node otherwise
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
timed() { # label, then the command: wall, user, sys seconds and peak memory in time.tsv
  local n=$1 rc=0; shift; $TIME -f '%e\t%U\t%S\t%M' -o $W/logs/$n.time "$@" || rc=$?
  echo -e "$n\t$rc\t$(tail -1 $W/logs/$n.time)" >> $W/time.tsv; log "$n exit $rc $(tail -1 $W/logs/$n.time | tr '\t' ' ')"; return $rc; }
