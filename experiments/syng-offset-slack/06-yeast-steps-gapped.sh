#!/usr/bin/env bash
# Syncmer dump of yeast11 (syncmers.c, same selection as impg), consecutive-start distances, and the gapped-seed ceiling on the yeast diag seeds.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
R=$W/build/main
[ -x $W/syncmers ] || gcc -O3 -o $W/syncmers $S/syncmers.c $R/vendor/syng/seqhash.c $R/vendor/syng/utils.c -I$R/vendor/syng -lz -lpthread -lm
mkdir -p $W/dump
log "start dump yeast11"
[ -s $W/dump/yeast11.tsv ] || $W/syncmers 8 63 7 < $D/yeast11.fa > $W/dump/yeast11.tsv
log "end dump yeast11: $(wc -l < $W/dump/yeast11.tsv) syncmers"
python3 $S/steps.py $D/yeast11.fa $W/dump/yeast11.tsv $W/tables/yeast11.steps
python3 $S/gapped.py $D/windows.tsv $W/out/diag $S/yeast11-diag.groups $W/dump/yeast11.tsv $W/tables/yeast11.gapped
log "end 06"
