#!/usr/bin/env bash
# Which TPA setting makes impg on TPA reproduce impg on PAF exactly? Rewrite the yeast11 FastGA PAF (the y_paf input) as Standard TPA with
# max complexity 32 (impg align's setting, control) and 0 (every mismatch its own segment, indels kept as pure I/D segments, so the decoder has no choice),
# with the same tpa crate rev impg uses (tpa-write); index, query the 129 tiles, compare with y_paf; file sizes.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
source $B/ci-tmp/env.sh
AL=$B/align/yeast11/fastga/none/paf/aln/alignments.paf
T=$W/tpa-settings; mkdir -p $T
log "start 07-tpa-settings: input $AL ($(stat -c %s $AL) bytes)"
(cd $W/tpa-write && cargo build --release -q)
for mc in 32 0; do
  f=$T/yeast11.mc$mc.tpa
  [ -s $f ] || python3 $S/timed.py $T/write.stats mc$mc $T/write.mc$mc.out $T/write.mc$mc.err $W/tpa-write/target/release/tpa-write $AL $f standard $mc
  [ -s $T/yeast11.mc$mc.impg ] || python3 $S/timed.py $T/index.stats mc$mc $T/index.mc$mc.out $T/index.mc$mc.err $IMPG_MAIN index -a $f -i $T/yeast11.mc$mc.impg -t 8
  log "mc$mc: tpa $(stat -c %s $f) bytes, idx $(stat -c %s $f.idx 2>/dev/null || echo none), impg index $(stat -c %s $T/yeast11.mc$mc.impg) bytes"
  [ -e $W/out/y_tpa_mc$mc.done ] || bash $S/query.sh y_tpa_mc$mc $IMPG_MAIN $D/yeast11.fa -a $f -i $T/yeast11.mc$mc.impg
  python3 $S/compare.py $WIN $W/out y_paf y_tpa_mc$mc $W/tables/yeast.paf_vs_tpa_mc$mc.tsv 10
done
cat $T/write.stats $T/index.stats
log "end 07-tpa-settings"
