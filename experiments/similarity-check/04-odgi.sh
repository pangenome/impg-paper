#!/usr/bin/env bash
# odgi similarity on three graphs of every region: impg (impg query -o gfa), raw (maf2gfa.py, no gfaffix), fixed (raw after the gfaffix of impg).
# Usage: sbatch -c 24 ... "bash $W/scripts/04-odgi.sh THREADS"; one region: 04-odgi.sh one REGION
set -euxo pipefail
[ "$1" != one ] || set +x
source /moosefs/guarracino/tmp/impg-paper/similarity-check/scripts/config.sh
if [ "$1" = one ]; then
  o=$L/impg/$2; cd $o
  $PY $W/scripts/maf2gfa.py maf raw.gfa; $GFAFFIX raw.gfa -o fixed.gfa > gfaffix.out 2> gfaffix.log; cp graph.gfa impg.gfa
  for g in impg raw fixed; do
    odgi build -g $g.gfa -o $g.og 2> $g.build.log; odgi similarity -i $g.og > $g.ind; odgi similarity -i $g.og -D '#' -p 2 > $g.hap; rm $g.og
  done
  exit
fi
rm -f $W/04.done $W/04.failed; trap 'touch $W/04.failed' ERR
log "start on $(hostname), $(odgi version), $(cut -f4 $W/bed/genes.bed $W/bed/windows.bed | wc -l) regions"
timed odgi bash -c "cat $W/bed/genes.bed $W/bed/windows.bed | cut -f4 | xargs -P $1 -I{} bash $W/scripts/04-odgi.sh one {}" 2> $W/logs/odgi.log
for g in impg raw fixed; do for m in ind hap; do log "$g $m: $(ls $L/impg/*/$g.$m | wc -l) tables"; done; done
touch $W/04.done; log done
