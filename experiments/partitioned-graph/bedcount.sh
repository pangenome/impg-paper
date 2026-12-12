#!/usr/bin/env bash
# Count partitions of partition -o bed in 3 modes (single file, --separate-files, single file --no-rehome-singletons) on the 5 yeast12 sets.
# Usage: bedcount.sh IMPG OUT
set -euxo pipefail
Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235
IMPG=$1; OUT=$2
G=$Y/analysis/yeast12/graph; FA=$Y/input/yeast12.fa; SFA=$Y/input/yeast12-cer.fa
mkdir -p $OUT; : > $OUT/counts.tsv
echo "$(date -Is) impg $IMPG ($($IMPG --version))"
for label in $(cut -f1 $G/inputs.tsv); do
  read -r _ file idx < <(awk -F'\t' -v l="$label" '$1 == l' $G/inputs.tsv)
  if [ "$label" = syng ]; then src=(-a "$file" --sequence-files "$SFA"); else src=(-a "$file" -i "$idx" --sequence-files "$FA"); fi
  for mode in single separate norehome; do
    O=$OUT/$label/$mode; rm -rf $O; mkdir -p $O/out
    extra=(); [ $mode = separate ] && extra=(--separate-files); [ $mode = norehome ] && extra=(--no-rehome-singletons)
    echo "$(date -Is) start $label $mode"
    (cd $O && taskset -c 1-31 $IMPG partition "${src[@]}" -w 100000 -d 20k -o bed "${extra[@]}" --output-folder $O/out --deterministic -t 31 > $O/log 2>&1)
    if [ $mode = separate ]; then n=$(ls $O/out | grep -c '^partition.*\.bed$'); bp=$(cat $O/out/partition*.bed | awk '{s+=$3-$2} END{print s}')
    else n=$(cut -f4 $O/out/partitions.bed | sort -u | wc -l); bp=$(awk '{s+=$3-$2} END{print s}' $O/out/partitions.bed); fi
    echo -e "$label\t$mode\t$n\t$bp" | tee -a $OUT/counts.tsv
  done
done
touch $OUT/done
