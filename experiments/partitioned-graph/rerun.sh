#!/usr/bin/env bash
# Re-run 06-graph.sh part a (partition -o gfa, lace, gfa_check.py) on yeast12 with impg IMPG into OUT.
# Usage: rerun.sh IMPG OUT [LABEL...]   (labels from analysis/yeast12/graph/inputs.tsv; default all 5)
set -euxo pipefail
Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235
IMPG=$1; OUT=$2; shift 2
G=$Y/analysis/yeast12/graph
FA=$Y/input/yeast12.fa; SFA=$Y/input/yeast12-cer.fa
mkdir -p $OUT
labels=("$@"); [ ${#labels[@]} -gt 0 ] || labels=($(cut -f1 $G/inputs.tsv))
echo "$(date -Is) impg $IMPG ($($IMPG --version)), labels ${labels[*]}"
timed() {  # timed NAME CMD... : wall, peak RSS, peak thread count
  local name=$1; shift
  echo "$(date -Is) start $name: $*"
  /usr/bin/time -f '%e %M' -o $OUT/$name.time taskset -c 0-31 "$@" &
  local tp=$! maxthr=0 p t
  sleep 1
  while kill -0 $tp 2>/dev/null; do
    if p=$(pgrep -P $tp); then p=${p%%$'\n'*}; else p=; fi  # the child can exit between kill -0 and pgrep
    if [ -n "$p" ]; then t=$(awk '/^Threads/{print $2}' /proc/$p/status 2>/dev/null || echo 0); [ "${t:-0}" -gt $maxthr ] && maxthr=$t; fi
    sleep 2
  done
  local rc=0; wait $tp || rc=$?
  echo "$name $rc $(cat $OUT/$name.time) $maxthr" >> $OUT/steps.txt
  echo "$(date -Is) end $name: exit $rc wall_s,maxrss_kib $(cat $OUT/$name.time) max_threads $maxthr"
  return $rc
}
for label in "${labels[@]}"; do
  read -r _ file idx < <(awk -F'\t' -v l="$label" '$1 == l' $G/inputs.tsv)
  O=$OUT/$label; rm -rf $O; mkdir -p $O/gfa $O/tmp
  if [ "$label" = syng ]; then src=(-a "$file" --sequence-files "$SFA"); seqs=$SFA
  else src=(-a "$file" -i "$idx" --sequence-files "$FA"); seqs=$FA; fi
  cd $O/tmp
  set +e
  (
    set -e
    timed $label.partition.gfa $IMPG partition "${src[@]}" -w 100000 -d 20k -o gfa --separate-files --output-folder $O/gfa --deterministic -t 32 > $O/partition.gfa.log 2>&1
    find $O/gfa -name '*.gfa' | sort -V > $O/gfa.list
    echo "$label: $(wc -l < $O/gfa.list) partition graphs"
    timed $label.lace $IMPG lace -l $O/gfa.list -o $O/laced.gfa --compress none --sequence-files $seqs --fill-gaps 2 --deterministic -t 32 > $O/lace.log 2>&1
    timed $label.check python3 -I $Y/scripts/gfa_check.py $O/laced.gfa $seqs > $O/laced.check.tsv 2> $O/laced.check.log
    echo "CHECK $label $(tail -1 $O/laced.check.tsv)"
  )
  rc=$?
  set -e
  echo "SET $label exit $rc"
done
touch $OUT/done
