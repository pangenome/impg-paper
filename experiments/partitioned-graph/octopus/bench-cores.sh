#!/usr/bin/env bash
# Partitioned pipeline runs back to back on octopus01 (yeast12 wfmash none, --deterministic), each pinned to its own cores.
# RUNS="COMMIT:THREADS:CORES:TAG ..." (CORES like 0-7). Prints wall, RSS, CPU seconds, average busy cores, partition and final phase, md5, path check.
set -euxo pipefail
W=/tmp/impg-paper/partbench; D=$W/data; cd $W
for r in $RUNS; do
  IFS=: read -r c t cores g <<< "$r"
  O=$W/run/$c.t$t.$g; rm -rf $O; mkdir -p $O/out $O/tmp; cd $O/tmp
  echo "[$(TZ=MST7 date '+%F %T MST')] start $c t$t cores $cores $g load $(cut -d' ' -f1-3 /proc/loadavg)"
  rc=0; python3 -I $W/timecpu.py $O/time taskset -c $cores $W/bin-$c/bin/impg partition -a $D/alignments.paf --sequence-files $D/yeast12.fa \
    -w 100000 -d 20k -o gfa --gfa-engine pggb:100000 --output-folder $O/out --deterministic -t $t > $O/partition.log 2>&1 || rc=$?
  if [ $rc -ne 0 ]; then echo "RUNFAIL $c t$t $g exit $rc: $(grep -a -m3 -E 'ERROR|panicked|error' $O/partition.log | cut -c1-300 | tr '\n' ' ')"; exit 1; fi
  t0=$(date -d "$(head -1 $O/partition.log | cut -c2-21)" +%s); tl=$(date -d "$(grep -a 'Lacing [0-9]* partition GFAs' $O/partition.log | cut -c2-21)" +%s)
  te=$(date -d "$(grep -a 'Wrote partitioned GFA' $O/partition.log | cut -c2-21)" +%s)
  python3 -I $D/gfa_check.py $O/out/partitions.gfa $D/yeast12.fa > $O/check.tsv 2> $O/check.log
  read -r wall rss cpu < $O/time
  echo "BENCH $c t$t cores $cores $g wall_s $wall rss_kib $rss cpu_s $cpu avg_cores $(echo "scale=2; $cpu / $wall" | bc) partitions_s $((tl - t0)) final_s $((te - tl)) md5 $(md5sum < $O/out/partitions.gfa | cut -c1-12) check $(tail -1 $O/check.tsv | cut -f5-9) load_end $(cut -d' ' -f1 /proc/loadavg)"
  cd $W
done
echo "[$(TZ=MST7 date '+%F %T MST')] runs end"
