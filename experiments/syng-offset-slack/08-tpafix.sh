#!/usr/bin/env bash
# Test the impg fix fix/tpa-paf-projection (local, never pushed): (a) a pure-indel tracepoint segment at a range end now belongs to the range, as in
# CIGAR projection; (b) among records with the same edge and edit count, PAF ranking prefers the canonical record first, as TPA ranking does.
# Build from $W/impg-tpafix.bundle, run its lib tests, re-index the yeast11 PAF, default TPA and max-complexity-0 TPA and the human5 PAF and TPA,
# query the tiles, and compare each TPA run with its PAF run (and the new PAF runs with the old ones).
set -euxo pipefail
source "$(dirname "$0")/config.sh"
source $B/ci-tmp/env.sh
R=$W/build/tpafix; I=$R/target/release/impg; X=$W/idx/tpafix; mkdir -p $X
log "start 08-tpafix"
[ -d $R ] || cp -a $W/build/main $R
git -C $R fetch -q origin
git -C $R fetch -q $W/impg-tpafix.bundle +refs/heads/fix/tpa-paf-projection:refs/heads/tpafix
git -C $R checkout -q --detach tpafix
git -C $R submodule update -q --init --recursive
log "tpafix at $(git -C $R log --oneline -1)"
(cd $R && cargo build --release -j 32) > $W/logs/build-tpafix.log 2>&1
(cd $R && cargo test --release -j 32 --lib) > $W/logs/test-tpafix.log 2>&1 || { grep -E "FAILED|panicked|test result" $W/logs/test-tpafix.log; log "ERROR tpafix lib tests failed"; exit 1; }
grep "test result" $W/logs/test-tpafix.log
AY=$B/align/yeast11/fastga/none
idx() { [ -s $X/$1.impg ] || python3 $S/timed.py $X/index.stats $1 $X/$1.out $X/$1.err $I index -a $2 -i $X/$1.impg -t 8; }
idx yeast_paf $AY/paf/aln/alignments.paf; idx yeast_tpa $AY/tpa/aln/alignments.tpa; idx yeast_tpa_mc0 $W/tpa-settings/yeast11.mc0.tpa
idx human_paf $W/align/human5/paf/aln/alignments.paf; idx human_tpa $W/align/human5/tpa/aln/alignments.tpa
q() { local n=$1 win=$2 fa=$3; shift 3; [ -e $W/out/$n.done ] || WIN=$win bash $S/query.sh $n $I $fa "$@"; }
q yf_paf $W/data/windows.tsv $D/yeast11.fa -a $AY/paf/aln/alignments.paf -i $X/yeast_paf.impg
q yf_tpa $W/data/windows.tsv $D/yeast11.fa -a $AY/tpa/aln/alignments.tpa -i $X/yeast_tpa.impg
q yf_tpa_mc0 $W/data/windows.tsv $D/yeast11.fa -a $W/tpa-settings/yeast11.mc0.tpa -i $X/yeast_tpa_mc0.impg
q hf_paf $W/data/human-windows.tsv $D/human5.fa -a $W/align/human5/paf/aln/alignments.paf -i $X/human_paf.impg
q hf_tpa $W/data/human-windows.tsv $D/human5.fa -a $W/align/human5/tpa/aln/alignments.tpa -i $X/human_tpa.impg
for p in yf_paf:yf_tpa yf_paf:yf_tpa_mc0 y_paf:yf_paf; do WIN=$W/data/windows.tsv python3 $S/compare.py $W/data/windows.tsv $W/out ${p%:*} ${p#*:} $W/tables/fix.${p%:*}_vs_${p#*:}.tsv 10; done
for p in hf_paf:hf_tpa h_paf:hf_paf h_tpa:hf_tpa; do python3 $S/compare.py $W/data/human-windows.tsv $W/out ${p%:*} ${p#*:} $W/tables/fix.${p%:*}_vs_${p#*:}.tsv 10; done
for f in $W/tables/fix.*.tsv; do echo "$(basename $f) $(grep -E '^(rows_same|rows_only_a|rows_only_b|tiles_differing|bp_only_a|bp_only_b)' $f | cut -f2 | paste -sd' ')"; done
log "end 08-tpafix"
