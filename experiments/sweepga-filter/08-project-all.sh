#!/usr/bin/env bash
# Project the 129 tiles on every alignment set given and on three syng settings, then classify the rows. Writes $W/proj-all.done.
# Usage: PAR=N 08-project-all.sh LABEL...
set -euxo pipefail
W=/tmp/impg-paper/sweepga-filter
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
rm -f $W/proj-all.done
mkdir -p $W/class
cls() { python3 -I $W/scripts/classify_rows.py $W/input/windows.tsv $W/annot/yeast11_repeats.bed $W/annot/saccharomyces_cerevisiae.gff.gz \
          $W/annot/s288c0_vs_r64.paf $W/proj/$1 $1 $W/class/$1.tsv; }
for lb in "$@"; do
  if [ -f "$W/class/$lb.tsv" ]; then log "skip $lb"; continue; fi
  case $lb in
    syng.default) $W/scripts/05-project.sh $lb ;;
    syng.drop0) $W/scripts/05-project.sh $lb --syng-seed-drop-top-fraction 0 ;;
    syng.drop0.gap3000) $W/scripts/05-project.sh $lb --syng-seed-drop-top-fraction 0 --syng-max-chain-gap 3000 ;;
    *) $W/scripts/05-project.sh $lb ;;
  esac
  cls $lb
done
log "projected and classified $# settings"
touch $W/proj-all.done
