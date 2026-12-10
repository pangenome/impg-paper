#!/usr/bin/env bash
# syng queries of the 129 S288C#0 tiles and the allele regions at each --syng-max-chain-gap, default mode (BiWFA boundary realignment) and --syng-raw.
# All other options at their defaults (seed filter 0.0005). -d 0, -t 1 per query, $P queries in parallel on cores 0-31.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
log "start 02-syng: impg $IMPG_COMMIT, gaps $GAPS, modes $MODES, $P parallel queries"
for m in $MODES; do
  extra=""; [ $m = raw ] && extra="--syng-raw"
  for g in $GAPS; do
    O=$W/out/syng/$m/gap$g; rm -rf $O; mkdir -p $O/tiles $O/regions
    log "start $m gap $g"
    t0=$(date +%s.%N)
    { awk -F'\t' '$5=="tile"{print "tiles\t"NR-1"\t"$1}' $WIN; tail -n +2 $W/regions.tsv | cut -f1,2 | sed 's/^/regions\t/'; } | \
      $TS xargs -P $P -L 1 bash -c "python3 $S/timed.py $O/stats.tsv \$0:\$1 $O/\$0/\$1.bed $O/\$0/\$1.err $IMPG query -a $SYNG -r \"\$2\" -o bed -d 0 --sequence-files $FA -t 1 --syng-max-chain-gap $g $extra"
    t1=$(date +%s.%N)
    printf '%s\t%s\t%s\n' $m $g $(echo "$t1 - $t0" | bc) >> $W/out/syng/setting_wall.tsv
    log "end $m gap $g: $(ls $O/tiles/*.bed | wc -l) tile files, $(cat $O/tiles/*.bed | wc -l) tile rows, $(cat $O/regions/*.bed | wc -l) region rows, failed $(awk -F'\t' '$2!=0' $O/stats.tsv | wc -l), wall $(echo "$t1 - $t0" | bc) s"
  done
done
log "end 02-syng"
