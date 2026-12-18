#!/usr/bin/env bash
# Validation of impg untangle + phr_count.py / phr_entropy.py on synthetic flanks
# with planted PHRs (see make_test_set.py).
# usage: run_validation.sh IMPG_NEW_BINARY IMPG_F773342_BIN_DIR THREADS
#   IMPG_F773342_BIN_DIR: directory with the impg built at f773342, the commit of
#   guix impg-0.4.1-1.f773342 that the 2026 PHR calls used (the v0.4.1 tag 8dca5b6
#   requires -d and has no query --min-identity, so the 2026 caller cannot run on it)
set -euxo pipefail
cd "$(dirname "$0")"
new=$1; old_dir=$2; t=$3
caller=${CALLER:-/home/guarracino/git/phrs/scripts/phr-detection/find-multichr-regions-incremental.py}  # CALLER overrides it on another host
echo "run_validation start $(date '+%F %T %Z'): new impg $new ($($new --version)), old impg dir $old_dir, threads $t"
echo "caller $caller md5 $(md5sum < "$caller" | cut -c1-32)"
mkdir -p data out out/ground

# 1. synthetic flanks and all-vs-all alignments
python3 make_test_set.py --prefix data/flanks
samtools faidx data/flanks.fa
./align.sh data/flanks.fa aln "$t" > aln.log 2>&1

# 2. the 2026 caller with impg f773342 first in PATH
PATH=$old_dir:$PATH impg --version
PATH=$old_dir:$PATH impg index --alignment-list aln/paf.list -i out/idx_f773342.impg -f -t "$t" 2> out/idx_f773342.log
PATH=$old_dir:$PATH python3 "$caller" --paf-list aln/paf.list -i out/idx_f773342.impg --fai data/flanks.fa.fai \
  --window 5000 --step 5000 --max 500000 --min-identity 0.95 --min-output-length 3000 --min-diff-chrs 2 \
  --min-count 5 --min-consecutive-stop 4 --per-window-output out/caller2026.per_window.tsv --threads "$t" --verbose \
  > out/caller2026.tsv 2> out/caller2026.log

# 3. impg untangle (5 kb windows, every target interval) + phr_count.py
$new index --alignment-list aln/paf.list -i out/idx_untangle.impg -f -t "$t" 2> out/idx_untangle.log
$new untangle --alignment-list aln/paf.list -i out/idx_untangle.impg -w 5000 -n 0 -j 0 --min-result-identity 0.95 \
  -l 3000 --cut-points-output out/untangle_w5k.cuts.tsv -t "$t" > out/untangle_w5k.bedpe 2> out/untangle_w5k.log
python3 phr_count.py --bedpe out/untangle_w5k.bedpe --cut-points out/untangle_w5k.cuts.tsv --window 5000 --max 500000 \
  --min-count 5 --min-diff-chrs 2 --min-consecutive-stop 4 --per-window-output out/untangle2026.per_window.tsv \
  > out/untangle2026.tsv 2> out/untangle2026.log

# 4. comparisons: calls, per-window table, planted design, per-window per-target counts
diff out/caller2026.tsv out/untangle2026.tsv > out/diff_calls.txt
diff out/caller2026.per_window.tsv out/untangle2026.per_window.tsv > out/diff_per_window.txt
diff <(cut -f 1-6 out/caller2026.tsv) data/flanks.expected_2026.tsv > out/diff_expected_2026.txt
PATH=$old_dir:$PATH python3 compare_counts.py out/untangle_w5k.bedpe out/untangle_w5k.cuts.tsv aln/paf.list \
  out/idx_f773342.impg 0.95 3000 > out/compare_counts.tsv 2> out/compare_counts.log
[ "$(wc -l < out/compare_counts.tsv)" -eq 1 ]

# 5. 2023 entropy: contigs S2-S6 against references S1, -n 5, auto cut points, then one
#    grounding run per reference (-r, -n 1) on the same cut points, as in 2023
$new untangle --alignment-list aln/paf.list -i out/idx_untangle.impg -Q data/flanks.queries.txt \
  -R data/flanks.references.txt -w auto -m 1000 -n 5 --cut-points-output out/untangle_auto.cuts.tsv -t "$t" \
  > out/untangle_auto.bedpe 2> out/untangle_auto.log
while read -r r; do
  $new untangle --alignment-list aln/paf.list -i out/idx_untangle.impg -Q data/flanks.queries.txt -r "$r" \
    --cut-points-input out/untangle_auto.cuts.tsv -n 1 -t "$t" > "out/ground/${r//#/_}.bedpe" 2>> out/ground.log
done < data/flanks.references.txt
python3 phr_entropy.py --bedpe out/untangle_auto.bedpe --anchors data/flanks.anchors.tsv --grounding out/ground/*.bedpe \
  --entropy-output out/entropy2023.pieces.tsv > out/entropy2023.bed 2> out/entropy2023.log

# 6. thread-count determinism of impg untangle (both segmentation modes, BEDPE and PAF)
for n in 1 8; do
  $new untangle --alignment-list aln/paf.list -i out/idx_untangle.impg -w 5000 -n 0 -l 3000 -t $n -v 0 > out/det_w5k.t$n.bedpe
  $new untangle --alignment-list aln/paf.list -i out/idx_untangle.impg -w auto -m 1000 -n 3 -o paf -t $n -v 0 > out/det_auto.t$n.paf
done
cmp out/det_w5k.t1.bedpe out/det_w5k.t8.bedpe
cmp out/det_auto.t1.paf out/det_auto.t8.paf
echo "run_validation end $(date '+%F %T %Z'): calls identical, per-window identical, counts identical in all windows"
