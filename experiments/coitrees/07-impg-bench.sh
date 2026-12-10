#!/usr/bin/env bash
# Paired impg benchmark: `impg index` then a fixed set of `impg query` runs, for each build, REPS times,
# with the build order reversed every other rep. Records wall, user, sys, peak RSS (GNU time) and the md5
# of each output, raw and sorted (sorted tells an order-only difference from a content difference;
# for the index, the second md5 is canonical: trees ordered by target id).
# Usage: 07-impg-bench.sh DATASET REPS THREADS BUILD...   (BUILD = name of $W/impg-NAME)
# Output: $W/bench-impg/DATASET/results.tsv, per-run logs, done file DATASET.done
set -euxo pipefail
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/coitrees
R=/mnt/nvme3n1/guarracino/impg-paper/yeast235
ds=$1; reps=$2; th=$3; shift 3; builds=("$@")
case "$ds" in
  yeast11) paf=$R/align/yeast11/fastga/none/paf/aln/alignments.paf; fai=$R/input/yeast11.fa.fai ;;
  yeast50) paf=$W/align/yeast50/aln/alignments.paf; fai=$R/input/yeast50.fa.fai ;;
  *) echo "unknown dataset $ds" >&2; exit 1 ;;
esac
out=$W/bench-impg/$ds${TAG:-}   # env TAG keeps repeated campaigns apart
mkdir -p "$out"
rm -f "$out/done"
# 20 kb windows every 200 kb on every S288C#0 chromosome
awk -v OFS='\t' '$1 ~ /^S288C#0#/ {for (s = 0; s + 20000 <= $2; s += 200000) print $1, s, s + 20000}' "$fai" > "$out/windows.bed"
echo "[$(date -Is)] dataset=$ds paf=$paf ($(stat -c %s "$paf") bytes, md5 $(md5sum < "$paf" | cut -c1-32)) reps=$reps threads=$th builds=${builds[*]} windows=$(wc -l < "$out/windows.bed")"
for b in "${builds[@]}"; do echo "build $b: $(md5sum < "$W/impg-$b/target/release/impg" | cut -c1-32)"; done
qnames=(q1_chrV_bed q2_chrV_transitive_bed q3_chrIV_paf q4_windows_bed q5_windows_transitive_bed)
qargs=(
  "-r S288C#0#chrV:100000-150000 --no-merge -o bed"
  "-r S288C#0#chrV:100000-150000 -x --no-merge -o bed"
  "-r S288C#0#chrIV:500000-600000 --no-merge -o paf"
  "-b $out/windows.bed --no-merge -o bed"
  "-b $out/windows.bed -x -m 2 --no-merge -o bed"
)
[ -f "$out/results.tsv" ] || echo -e "dataset\tbuild\trep\tstep\twall_s\tuser_s\tsys_s\tmaxrss_kib\texit\tbytes\tmd5\tmd5_sorted" > "$out/results.tsv"
run() {  # run STEP BUILD REP OUTFILE CMD... ; output goes to OUTFILE (index: the index file is OUTFILE)
  local step=$1 b=$2 r=$3 of=$4; shift 4
  local t=$out/$b.rep$r.$step.time
  echo "[$(date -Is)] start $ds $b rep$r $step: $*"
  local rc=0
  /usr/bin/time -v -o "$t" "$@" > "$out/$b.rep$r.$step.stdout" 2> "$out/$b.rep$r.$step.stderr" || rc=$?
  [ "$rc" = 0 ] || { echo "FAILED $ds $b rep$r $step exit $rc"; tail -20 "$out/$b.rep$r.$step.stderr"; exit 1; }
  local wall user sys rss
  wall=$(awk -F': ' '/Elapsed \(wall clock\)/ {n=split($2,a,":"); s=0; for(i=1;i<=n;i++) s=s*60+a[i]; print s}' "$t")
  user=$(awk -F': ' '/User time/ {print $2}' "$t"); sys=$(awk -F': ' '/System time/ {print $2}' "$t")
  rss=$(awk -F': ' '/Maximum resident set size/ {print $2}' "$t")
  local m ms
  m=$(md5sum < "$of" | cut -c1-32)
  # index: tree order in the file follows hash-map iteration and changes between runs, so the second md5
  # is the canonical one (trees ordered by target id, 10-index-canon.py); queries: md5 of the sorted lines
  if [ "$step" = index ]; then ms=$(python3 "$W/scripts/10-index-canon.py" "$of" | cut -f3); else ms=$(LC_ALL=C sort "$of" | md5sum | cut -c1-32); fi
  echo -e "$ds\t$b\t$r\t$step\t$wall\t$user\t$sys\t$rss\t$rc\t$(stat -c %s "$of")\t$m\t$ms" | tee -a "$out/results.tsv"
  echo "[$(date -Is)] end $ds $b rep$r $step wall=${wall}s maxrss=${rss}KiB md5=$m"
}
for r in $(seq 1 "$reps"); do
  order=("${builds[@]}")
  if (( r % 2 == 0 )); then order=(); for (( i=${#builds[@]}-1; i>=0; i-- )); do order+=("${builds[$i]}"); done; fi
  for b in "${order[@]}"; do
    B=$W/impg-$b/target/release/impg
    idx=$out/$b.rep$r.impg
    rm -f "$idx"
    run index "$b" "$r" "$idx" "$B" index -a "$paf" -i "$idx" -t "$th" -v 1
    for k in "${!qnames[@]}"; do
      # shellcheck disable=SC2086
      run "${qnames[$k]}" "$b" "$r" "$out/$b.rep$r.${qnames[$k]}.stdout" "$B" query -a "$paf" -i "$idx" -t "$th" ${qargs[$k]}
    done
    # keep the rep-1 index for inspection, drop later ones (their md5 is in results.tsv)
    if [ "$r" != 1 ]; then rm -f "$idx"; fi
  done
done
echo "[$(date -Is)] end $ds"
touch "$out/done"
