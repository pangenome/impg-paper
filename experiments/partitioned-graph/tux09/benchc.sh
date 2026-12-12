#!/usr/bin/env bash
# One partitioned-pipeline run (--deterministic, yeast12 wfmash none) of W/bin-C on tux09 cores CORES, plus CPU seconds and average busy cores.
# Usage: benchc.sh C THREADS CORES TAG. Prints: wall, RSS, CPU, partition phase, final phase, md5, path check.
set -euxo pipefail
source /scratch/guarracino/tmp/impg-paper/part432/scripts/env.sh
C=$1; TH=$2; CORES=$3; TAG=$4; D=$W/data
O=$W/run/$C.t$TH.$TAG; rm -rf $O; mkdir -p $O/out $O/tmp; cd $O/tmp
log "start $C t$TH $TAG cores $CORES load $(cut -d' ' -f1-3 /proc/loadavg)"
rc=0; /usr/bin/time -f '%e %M %U %S' -o $O/time taskset -c $CORES $W/bin-$C/bin/impg partition -a $D/alignments.paf --sequence-files $D/yeast12.fa \
  -w 100000 -d 20k -o gfa --gfa-engine pggb:100000 --output-folder $O/out --deterministic -t $TH > $O/partition.log 2>&1 || rc=$?
if [ $rc -ne 0 ]; then echo "RUNFAIL $C t$TH $TAG exit $rc: $(grep -a -m3 -E 'ERROR|panicked|error' $O/partition.log | cut -c1-300 | tr '\n' ' ')"; touch $W/done/run.$C.t$TH.$TAG.fail; exit 1; fi
t0=$(date -d "$(head -1 $O/partition.log | cut -c2-21)" +%s); tl=$(date -d "$(grep -a 'Lacing [0-9]* partition GFAs' $O/partition.log | cut -c2-21)" +%s)
te=$(date -d "$(grep -a 'Wrote partitioned GFA' $O/partition.log | cut -c2-21)" +%s)
python3 -I $D/gfa_check.py $O/out/partitions.gfa $D/yeast12.fa > $O/check.tsv 2> $O/check.log
read -r wall rss usr sys < $O/time
echo "BENCH $C t$TH $TAG wall_s $wall rss_kib $rss cpu_s $(echo "$usr + $sys" | bc) avg_cores $(echo "scale=2; ($usr + $sys) / $wall" | bc) partitions_s $((tl - t0)) final_s $((te - tl)) md5 $(md5sum < $O/out/partitions.gfa | cut -c1-12) check $(tail -1 $O/check.tsv | cut -f5-9)"
touch $W/done/run.$C.t$TH.$TAG.ok
