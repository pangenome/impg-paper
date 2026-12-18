#!/usr/bin/env bash
# FastGA alone on the chr16_70701860_71230722 input with impg's arguments (-H -f2, .1aln) at 1, 4 and 24 threads:
# wall, CPU and peak RSS (GNU time) and the number of seed-sort parts (FastGA -v), into $GC/fastga-threads.tsv.
# Runs on $CORES after 03-all.sh (an earlier run on cores 90-113 overlapped another timing run and was discarded).
set -euxo pipefail
S=$(cd "$(dirname "$0")" && pwd); source "$S/config.sh"
r=chr16_70701860_71230722; D=$GC/$r/fastga-threads; mkdir -p "$D"; cd "$D"
zcat "$GC/$r/input/combined.fa.gz" > in.fa
for t in 1 4 24; do
  mkdir -p tmp$t
  /usr/bin/time -f '%e\t%U\t%S\t%M' -o time$t.tsv taskset -c "$CORES" "$(dirname "$IMPG")/FastGA" -v -1:out$t.1aln -Ptmp$t -T$t -H -f2 in.fa 2> fastga$t.log
  printf '%s\t%s\t%s\n' "$t" "$(cat time$t.tsv)" "$(grep -o 'Starting seed sort and alignment search, [0-9]* parts' fastga$t.log)" >> "$GC/fastga-threads.tsv"
  rm -rf tmp$t out$t.1aln
done
rm -f in.fa in.1gdb in.gix .in.*
echo 0 > "$GC/fastga-threads.done"
