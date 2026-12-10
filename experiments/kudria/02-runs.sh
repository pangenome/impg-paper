#!/usr/bin/env bash
# Run every setting of runs.tsv (LABEL<TAB>TOOL<TAB>ARGS) on the 4 targets, one after the other, skipping finished ones;
# then filter each setting's 4 PAFs (concatenated) with the sweepga CLI at impg align's defaults (--num-mappings many:many).
# Output: $W/raw/LABEL/{TARGET.paf,TARGET.time}, $W/raw/LABEL/all.paf, $W/filt/LABEL/{all.paf,filter.time,filter.log}; $W/runs.done at the end.
set -euxo pipefail
W=/tmp/impg-paper/kudria
SG=$W/sweepga-c512e41/target/release/sweepga
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
export LD_LIBRARY_PATH=/tmp/impg-paper/impg-2c123bf/deps/prefix/lib XDG_CACHE_HOME=$W/xdg-cache-sweepga
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
rm -f $W/runs.done
log "sweepga $($SG --version), $(wc -l < $W/scripts/runs.tsv) settings"
while IFS=$'\t' read -r label tool args; do
  for t in CR85 IFO1802 ZP591 CBS432; do
    if [ -s "$W/raw/$label/$t.time" ]; then log "skip $label $t (done)"; continue; fi
    # shellcheck disable=SC2086
    bash $W/scripts/01-align.sh "$label" "$tool" "$t" $args > "$W/logs/$label.$t.log" 2>&1
  done
  cat $W/raw/$label/{CR85,IFO1802,ZP591,CBS432}.paf > $W/raw/$label/all.paf
  F=$W/filt/$label; mkdir -p $F
  $TIME -v -o $F/filter.time $SG $W/raw/$label/all.paf --num-mappings many:many --output-file $F/all.paf -t 48 > $F/filter.log 2>&1
  log "$label: raw $(wc -l < $W/raw/$label/all.paf) records, filtered $(wc -l < $F/all.paf)"
done < $W/scripts/runs.tsv
touch $W/runs.done
log "all done"
