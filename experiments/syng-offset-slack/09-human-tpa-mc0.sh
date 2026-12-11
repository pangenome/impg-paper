#!/usr/bin/env bash
# Human size cost and check of exact TPA: rewrite the human5 FastGA PAF (the h_paf input) as Standard TPA with max complexity 0 (tpa-write),
# index it with the fix/tpa-paf-projection build, query the 40 tiles, compare with impg on PAF from the same build (hf_paf); sizes vs the impg align TPA (max complexity 32).
set -euxo pipefail
source "$(dirname "$0")/config.sh"
AL=$W/align/human5/paf/aln/alignments.paf; T=$W/tpa-settings; X=$W/build/tpafix/target/release/impg; mkdir -p $T
log "start 09-human-tpa-mc0: input $AL ($(stat -c %s $AL) bytes)"
f=$T/human5.mc0.tpa
[ -s $f ] || python3 $S/timed.py $T/write.stats human_mc0 $T/write.human_mc0.out $T/write.human_mc0.err $W/tpa-write/target/release/tpa-write $AL $f standard 0
[ -s $T/human5.mc0.impg ] || python3 $S/timed.py $T/index.stats human_mc0 $T/index.human_mc0.out $T/index.human_mc0.err $X index -a $f -i $T/human5.mc0.impg -t 8
log "human mc0: tpa $(stat -c %s $f) bytes, idx $(stat -c %s $f.idx), impg index $(stat -c %s $T/human5.mc0.impg) bytes; mc32 tpa $(stat -c %s $W/align/human5/tpa/aln/alignments.tpa) bytes, idx $(stat -c %s $W/align/human5/tpa/aln/alignments.tpa.idx)"
[ -e $W/out/hf_tpa_mc0.done ] || WIN=$D/human-windows.tsv P=40 CORES=64-103 bash $S/query.sh hf_tpa_mc0 $X $D/human5.fa -a $f -i $T/human5.mc0.impg
python3 $S/compare.py $D/human-windows.tsv $W/out hf_paf hf_tpa_mc0 $W/tables/fix.hf_paf_vs_hf_tpa_mc0.tsv 10
log "end 09-human-tpa-mc0"
