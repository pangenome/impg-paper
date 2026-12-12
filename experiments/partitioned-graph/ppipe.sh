#!/usr/bin/env bash
# Single-file partitioned pipeline (partition -o gfa, no --separate-files, --gfa-engine pggb:100000) on yeast12.
# A watchdog kills the run if for 600 s neither its log grows nor its CPU time grows (a deadlock, not a long silent step).
# Usage: ppipe.sh TREE LABEL [THREADS] [TAG]   output in ppipe-run/TREE/LABEL[.TAG]
# NODET=" " runs without --deterministic (Hogwild SGD)
set -euxo pipefail
Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235
S=$Y/ci-tmp/partfix; T=$1; L=$2; TH=${3:-32}; TAG=${4:-}
IMPG=$S/target-$T/release/impg
read -r _ file idx < <(awk -F'\t' -v l="$L" '$1 == l' $Y/analysis/yeast12/graph/inputs.tsv)
if [ "$L" = syng ]; then src=(-a "$file" --sequence-files $Y/input/yeast12-cer.fa); FA=$Y/input/yeast12-cer.fa
else src=(-a "$file" -i "$idx" --sequence-files $Y/input/yeast12.fa); FA=$Y/input/yeast12.fa; fi
O=$S/ppipe-run/$T/$L${TAG:+.$TAG}; rm -rf $O; mkdir -p $O/out $O/tmp; cd $O/tmp
echo "$(date -Is) start $T $L threads $TH: $IMPG"
/usr/bin/time -f '%e %M' -o $O/time taskset -c 0-31 $IMPG partition "${src[@]}" -w 100000 -d 20k -o gfa --gfa-engine pggb:100000 --output-folder $O/out ${NODET:---deterministic} -t $TH > $O/partition.log 2>&1 &
tp=$!; last=-1; lastcpu=-1; idle=0; maxthr=0
while kill -0 $tp 2>/dev/null; do
  if p=$(pgrep -P $tp); then p=${p%%$'\n'*}; else p=; fi  # the child can exit between kill -0 and pgrep
  cpu=0
  # The child can exit while we read /proc: a failed read leaves the counters as they are
  if [ -n "$p" ] && st=$(cat /proc/$p/status 2>/dev/null) && ss=$(cat /proc/$p/stat 2>/dev/null); then
    t=$(awk '/^Threads/{print $2}' <<< "$st"); if [ "$t" -gt $maxthr ]; then maxthr=$t; fi
    cpu=$(awk '{print $14 + $15 + $16 + $17}' <<< "$ss")
    echo "$(date -Is) $(awk '/^VmRSS/{print $2}' <<< "$st") $t $(grep -ac 'Completed partition' $O/partition.log)" >> $O/rss.tsv  # time, RSS KiB, threads, partitions done
  fi
  sz=$(stat -c %s $O/partition.log)
  if [ "$sz" = "$last" ] && [ "$cpu" -le $((lastcpu + 100)) ]; then idle=$((idle + 10)); else idle=0; fi; last=$sz; lastcpu=$cpu
  if [ $idle -ge 600 ]; then echo "$(date -Is) no log line and under 1 CPU s per 10 s for 600 s: killing $p"; kill $p; fi
  sleep 10
done
rc=0; wait $tp || rc=$?
echo "RESULT $T $L threads $TH exit $rc wall_s,maxrss_kib $(cat $O/time) max_threads $maxthr"
if [ $rc -eq 0 ]; then
  echo "MD5 $T $L threads $TH $(md5sum < $O/out/partitions.gfa | cut -c1-32)"
  crc=0; python3 -I $Y/scripts/gfa_check.py $O/out/partitions.gfa $FA > $O/check.tsv 2> $O/check.log || crc=$?
  echo "CHECK $T $L exit $crc $(tail -1 $O/check.tsv | cut -f2-)"
fi
touch $O/done
