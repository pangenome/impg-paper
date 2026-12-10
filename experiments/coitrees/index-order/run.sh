#!/usr/bin/env bash
# impg index-order fix (branch index-fixed-order): reproduce with the test alone on 4c02c5c, pass with the fix,
# full impg suite on the fix, then profile: 4c02c5c and the fix, both with timers around serialize_with_forest_map,
# REPS paired runs of `impg index` on yeast50 (tuned) and yeast11 (holdout). Output: $W/index-order/, done file.
set -euxo pipefail
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/coitrees
S=$W/scripts/index-order
O=$W/index-order
reps=$1
source "$W/../env.sh"
mkdir -p "$O"; rm -f "$O/done"
if [ ! -d "$W/impg-src" ]; then
  git clone https://github.com/pangenome/impg.git "$W/impg-src"
  git -C "$W/impg-src" checkout --detach 4c02c5c
  git -C "$W/impg-src" submodule update --init --recursive
fi
[ "$(git -C "$W/impg-src" rev-parse --short=7 HEAD)" = 4c02c5c ]
mk() { rm -rf "$W/impg-$1"; cp -a "$W/impg-src" "$W/impg-$1"; }
mk testonly; git -C "$W/impg-testonly" apply "$S/test-only.diff"
mk fix; git -C "$W/impg-fix" am -q "$S"/0001-*.patch; git -C "$W/impg-fix" log --oneline -1
T=serialized_index_writes_trees_in_target_id_order
for b in testonly fix; do
  rc=0; (cd "$W/impg-$b" && cargo test -j 32 --release --lib "$T" 2>&1) > "$O/test.$b.log" || rc=$?
  echo "[$(date -Is)] $T on $b: exit $rc, $(grep -E '^test result' "$O/test.$b.log")"
done
rc=0; (cd "$W/impg-fix" && cargo test -j 32 --release 2>&1) > "$O/test.fix-full-suite.log" || rc=$?
echo "[$(date -Is)] full suite on fix: exit $rc, $(grep '^test result' "$O/test.fix-full-suite.log" | awk '{p+=$4; f+=$6; i+=$8} END{print p" passed, "f" failed, "i" ignored"}')"
[ "$rc" = 0 ]
mk tmain; python3 "$S/timer.py" "$W/impg-tmain"
mk tfix; git -C "$W/impg-tfix" am -q "$S"/0001-*.patch; python3 "$S/timer.py" "$W/impg-tfix"
for b in tmain tfix; do (cd "$W/impg-$b" && cargo build -j 32 --release 2>&1 | tail -1); done
f=$O/profile.tsv
echo -e "dataset\tbuild\trep\twall_s\tuser_s\tsys_s\tmaxrss_kib\tserialize_s\tsort_s\ttrees\tmd5" > "$f"
for ds in yeast50 yeast11; do
  paf=$W/align/yeast50/aln/alignments.paf
  [ "$ds" = yeast11 ] && paf=/mnt/nvme3n1/guarracino/impg-paper/yeast235/align/yeast11/fastga/none/paf/aln/alignments.paf
  for r in $(seq 1 "$reps"); do
    order=(tmain tfix); (( r % 2 == 0 )) && order=(tfix tmain)
    for b in "${order[@]}"; do
      idx=$O/$ds.$b.impg; rm -f "$idx"
      /usr/bin/time -f '%e\t%U\t%S\t%M' -o "$O/t" "$W/impg-$b/target/release/impg" index -a "$paf" -i "$idx" -t 16 -v 1 > /dev/null 2> "$O/err"
      ser=$(awk -F'\t' '$1 == "[serialize-timer]" {print $2}' "$O/err")
      srt=$(awk -F'\t' '$1 == "[sort-timer]" {print $2"\t"$3}' "$O/err"); [ -n "$srt" ] || srt="NA\tNA"
      [ -n "$ser" ] || { echo "no serialize timer in $b output"; cat "$O/err"; exit 1; }
      echo -e "$ds\t$b\t$r\t$(cat "$O/t")\t$ser\t$srt\t$(md5sum < "$idx" | cut -c1-32)" | tee -a "$f"
      rm -f "$idx"
    done
  done
done
echo "[$(date -Is)] end index-order run"
touch "$O/done"
