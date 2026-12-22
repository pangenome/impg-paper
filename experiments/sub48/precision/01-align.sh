#!/usr/bin/env bash
# Precision per transitive depth: every target base that any set (none, giant:0.99, tree:5:2:0.05) projects from a 100 kb S288C#0 tile at depth 1, 2 or 3 is aligned
# directly to that tile with minimap2 (all chains, no primary filter), independent of the alignments impg used. Control: the same bases against the tile 64 places further.
# Usage: 01-align.sh sub43|sub48 JOBS   (octopus node; writes $W/{pieces.tsv,tile.paf,control.paf,done})
set -euxo pipefail
SUB=$1; J=$2; export TZ=CET-1; D=$(cd "$(dirname "$0")" && pwd)
export I=/moosefs/guarracino/tmp/impg-paper/$SUB-y3 MM2=/gnu/store/rsmc9kvv071g67513m76pxxqvsvc8p4n-minimap2-2.28/bin/minimap2
export W=/scratch/guarracino/tmp/impg-paper/precision/$SUB; mkdir -p $W/fa $W/paf; cd $W; rm -f done
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
log "start $SUB, $($MM2 --version), $(hostname)"
python3 -I $D/01-pieces.py $I $I/input/$SUB.fa $W
one() { for k in tile control; do t=$1; [ $k = control ] && t=$(( ($1 + 64) % $(ls fa/t.*.fa | wc -l) ))
  $MM2 -x asm20 -k 13 -w 5 -P -c -t 1 fa/t.$t.fa fa/q.$1.fa 2> paf/$k.$1.err | cut -f1-12 > paf/$k.$1.paf; done; }
export -f one
seq 0 $(( $(ls fa/t.*.fa | wc -l) - 1 )) | xargs -P $J -I{} bash -euo pipefail -c 'one {}'
for k in tile control; do cat paf/$k.*.paf > $k.paf; done
log "end: $(wc -l < pieces.tsv) pieces, $(wc -l < tile.paf) alignments to the tile, $(wc -l < control.paf) to the control tile"
echo 0 > done
