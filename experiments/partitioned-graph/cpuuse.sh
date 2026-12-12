#!/usr/bin/env bash
# CPU use of the single-file partitioned pipeline (yeast12 wfmash.none, --deterministic) on lambda01 cores CORES:
# wall, peak RSS, user+sys CPU seconds and average busy cores = CPU / wall. Also samples threads alive every 5 s.
# Usage: cpuuse.sh TREE THREADS CORES   (binary in target-TREE), output in cpuuse/TREE.tTHREADS
set -euxo pipefail
Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235; S=$Y/ci-tmp/partfix; T=$1; TH=$2; C=$3
IMPG=$S/target-$T/release/impg
read -r _ file idx < <(awk -F'\t' '$1 == "wfmash.none.paf"' $Y/analysis/yeast12/graph/inputs.tsv)
O=$S/cpuuse/$T.t$TH; rm -rf $O; mkdir -p $O/out $O/tmp; cd $O/tmp
echo "$(TZ=MST7 date '+%F %T MST') start $T t$TH cores $C: $IMPG"
/usr/bin/time -f '%e %M %U %S' -o $O/time taskset -c $C $IMPG partition -a "$file" -i "$idx" --sequence-files $Y/input/yeast12.fa \
  -w 100000 -d 20k -o gfa --gfa-engine pggb:100000 --output-folder $O/out --deterministic -t $TH > $O/partition.log 2>&1 &
tp=$!
while kill -0 $tp 2>/dev/null; do
  if p=$(pgrep -P $tp); then p=${p%%$'\n'*}; else p=; fi
  if [ -n "$p" ] && st=$(cat /proc/$p/status 2>/dev/null); then
    echo "$(date +%s) $(awk '/^VmRSS/{print $2}' <<< "$st") $(awk '/^Threads/{print $2}' <<< "$st") $(ps --ppid $p -o pid= | wc -l) $(grep -ac 'Completed partition' $O/partition.log)" >> $O/samples.tsv  # epoch, RSS KiB, threads, child processes, partitions done
  fi
  sleep 5
done
rc=0; wait $tp || rc=$?
read -r wall rss usr sys < $O/time
echo "CPUUSE $T t$TH exit $rc wall_s $wall rss_kib $rss cpu_s $(echo "$usr + $sys" | bc) avg_cores $(echo "scale=2; ($usr + $sys) / $wall" | bc) max_threads $(sort -k3,3n $O/samples.tsv | tail -1 | cut -d' ' -f3) md5 $(md5sum < $O/out/partitions.gfa | cut -c1-12)"
touch $O/done
