#!/usr/bin/env bash
# Stage inputs on octopus07 local disk: 466 HPRC r2 TPA files (copy), Shredtools HPRC r2 index (bumbl, bumbl.bi, lengths from s3://genome-idx), file lists
set -euxo pipefail
source $(dirname $0)/config.sh
mkdir -p $R/tpa $R/shred $R/lists
log "copy TPA from $TPA_DIR"
cp $TPA_DIR/*.tpa $R/tpa/
n=$(ls $R/tpa/*.tpa | wc -l); b=$(cat $R/tpa/*.tpa | wc -c)
log "TPA files $n, bytes $b"; [ "$n" -eq 466 ]
ls $R/tpa/*.tpa > $R/lists/tpa.txt
ls $PAF_DIR/*.merged.paf.gz > $R/lists/paf.txt; [ $(wc -l < $R/lists/paf.txt) -eq 466 ]
ls $FA_DIR/*.fa.gz > $R/lists/fa.txt; [ $(wc -l < $R/lists/fa.txt) -eq 466 ]
for f in $BUMBL.bumbl $BUMBL.bumbl.bi hprcv2.lengths; do
  log "download $S3/$f"
  $ENV/bin/curl -sS --fail --retry 5 -o $R/shred/$f $S3/$f
  ls -l $R/shred/$f
done
log done
