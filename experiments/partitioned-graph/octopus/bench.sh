#!/usr/bin/env bash
# #417 (34be92a) vs #424 (b710780) back to back on octopus01 cores 0-31, single-file partitioned pipeline with --deterministic,
# wfmash none yeast12. Two rounds, the second in reverse order. Prints per run: wall, RSS, partition phase, final phase, md5, path check.
set -euxo pipefail
W=/tmp/impg-paper/partbench; D=$W/data; cd $W
[ -e $D/alignments.paf.impg ] || $W/bin-34be92a/bin/impg index -a $D/alignments.paf -t 32
run() {  # COMMIT THREADS TAG
  O=$W/run/$1.t$2.$3; rm -rf $O; mkdir -p $O/out $O/tmp; cd $O/tmp
  echo "$(date -Is) start $1 t$2 $3 load $(cut -d' ' -f1-3 /proc/loadavg)"
  rc=0; python3 -I $W/timerss.py $O/time taskset -c 0-31 $W/bin-$1/bin/impg partition -a $D/alignments.paf --sequence-files $D/yeast12.fa \
    -w 100000 -d 20k -o gfa --gfa-engine pggb:100000 --output-folder $O/out --deterministic -t $2 > $O/partition.log 2>&1 || rc=$?
  if [ $rc -ne 0 ]; then echo "RUNFAIL $1 t$2 $3 exit $rc: $(grep -a -m3 -E 'ERROR|panicked|error' $O/partition.log | cut -c1-300 | tr '\n' ' ')"; exit 1; fi
  t0=$(date -d "$(head -1 $O/partition.log | cut -c2-21)" +%s); tl=$(date -d "$(grep -a 'Lacing [0-9]* partition GFAs' $O/partition.log | cut -c2-21)" +%s)
  te=$(date -d "$(grep -a 'Wrote partitioned GFA' $O/partition.log | cut -c2-21)" +%s)
  python3 -I $D/gfa_check.py $O/out/partitions.gfa $D/yeast12.fa > $O/check.tsv 2> $O/check.log
  echo "BENCH $1 t$2 $3 wall_s,rss_kib $(cat $O/time) partitions_s $((tl - t0)) final_s $((te - tl)) md5 $(md5sum < $O/out/partitions.gfa | cut -c1-12) check $(tail -1 $O/check.tsv | cut -f5-9) load_end $(cut -d' ' -f1 /proc/loadavg)"
  cd $W
}
if [ -n "${RUNS:-}" ]; then  # RUNS="COMMIT:THREADS:TAG ...", e.g. "3f6a862:32:r1 3f6a862:8:r1"
  for r in $RUNS; do IFS=: read -r c t g <<< "$r"; run $c $t $g; done
  echo "$(date -Is) runs end"; touch $W/runs.${RUNS// /_}.done; exit 0
fi
for t in 32 8; do run 34be92a $t r1; run b710780 $t r1; done
for t in 32 8; do run b710780 $t r2; run 34be92a $t r2; done
echo "$(date -Is) bench end"; touch $W/bench.done
