#!/usr/bin/env bash
# Query the 129 S288C#0 100 kb tiles of yeast11 against one syng index with extra impg query options (seed frequency filter off, as in experiments/window-offtarget).
# Usage: 04-query.sh WORK NAME INDEX_PREFIX [impg query options...]  -> WORK/out/NAME/<tile>.bed, <tile>.err (with /usr/bin/time), WORK/out/NAME.done
set -euxo pipefail
W=$1; N=$2; X=$3; shift 3
I=$W/impg-2c123bf/target/release/impg
FA=/mnt/nvme3n1/guarracino/impg-paper/yeast235/input/yeast11.fa
WIN=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/window-offtarget/windows.tsv
O=$W/out/$N; mkdir -p "$O"; rm -f "$W/out/$N.done"
export TMPDIR=$W/tmp
echo "[$(date -Is)] start $N: index $X, options: $*"
t0=$(date +%s.%N)
awk -F'\t' '$5=="tile"{print NR-1"\t"$1}' "$WIN" | xargs -P 16 -L 1 bash -c \
  "/usr/bin/time -f 'TIME elapsed_s %e user_s %U max_rss_kb %M' $I query -a $X -r \"\$1\" -o bed -d 0 --sequence-files $FA -t 1 --syng-seed-drop-top-fraction 0 $* > $O/\$0.bed 2> $O/\$0.err"
t1=$(date +%s.%N)
nerr=0; for f in "$O"/*.err; do grep -q '^TIME' "$f" || nerr=$((nerr+1)); done
[ "$nerr" -eq 0 ] || { echo "ERROR: $nerr queries without a TIME line"; exit 1; }
echo -e "name\t$N\nwall_s\t$(echo "$t1 - $t0" | bc)\nsum_elapsed_s\t$(grep -h '^TIME' "$O"/*.err | awk '{s+=$3} END{print s}')\nmax_rss_kb\t$(grep -h '^TIME' "$O"/*.err | awk '$7>m{m=$7} END{print m}')\nrows\t$(cat "$O"/*.bed | wc -l)\noptions\t$*\nindex\t$X" > "$W/out/$N.done"
echo "[$(date -Is)] end $N: $(cat "$O"/*.bed | wc -l) rows"
