#!/usr/bin/env bash
# impg on PAF vs impg on default TPA (impg align, max complexity 32) and TPA max complexity 0, with one impg commit, on the 129 yeast11 and
# 40 human tiles; impg on PAF compared with main a37c3ee runs (y_paf, h_paf); tpa_vs_paf.py causes and shift distribution of the differing ends.
# Usage: [SETS="human yeast"] 13-tpa-check.sh NAME REF   (REF: a commit of pangenome/impg, or of the bundle tpafix4.bundle) -> $W/tables/NAME.*.tsv
set -euxo pipefail
source "$(dirname "$0")/config.sh"
source $B/ci-tmp/env.sh
N=$1; REF=$2; R=$W/build/$N; X=$W/idx/$N; AY=$B/align/yeast11/fastga/none; AH=$W/align/human5
SETS=${SETS:-human yeast}
log "start 13-tpa-check $N at $REF, sets: $SETS"
for s in $SETS; do case $s in yeast) A=$AY/paf/aln/alignments.paf ;; human) A=$AH/paf/aln/alignments.paf ;; *) log "ERROR unknown set $s"; exit 1 ;; esac
  [ -s $A ] || { log "ERROR $s: $A is missing"; exit 1; }; done
[ -d $R ] || cp -a $W/build/tpafix $R
git -C $R fetch -q origin; git -C $R fetch -q $W/tpafix4.bundle "+refs/heads/tmp/scan-only:refs/heads/scan"
git -C $R checkout -q --detach $REF; git -C $R submodule update -q --init --recursive
log "$N at $(git -C $R log --oneline -1)"
(cd $R && cargo build --release -j 32 > $W/logs/13-$N.build.log 2>&1); I=$R/target/release/impg; $I --version
mkdir -p $X
idx() { [ -s $X/$1.impg ] || python3 $S/timed.py $X/index.stats $1 $X/$1.out $X/$1.err $I index -a $2 -i $X/$1.impg -t 8; }
[[ " $SETS " == *" yeast "* ]] && { idx yeast_paf $AY/paf/aln/alignments.paf; idx yeast_tpa $AY/tpa/aln/alignments.tpa; idx yeast_tpa_mc0 $W/tpa-settings/yeast11.mc0.tpa; }
[[ " $SETS " == *" human "* ]] && { idx human_paf $AH/paf/aln/alignments.paf; idx human_tpa $AH/tpa/aln/alignments.tpa; idx human_tpa_mc0 $W/tpa-settings/human5.mc0.tpa; }
YW=$W/data/windows.tsv; HW=$W/data/human-windows.tsv
q() { local n=$1 win=$2 fa=$3; shift 3; [ -e $W/out/$n.done ] || WIN=$win P=40 CORES=64-103 bash $S/query.sh $n $I $fa "$@"; }
[[ " $SETS " == *" yeast "* ]] && { q ${N}_y_paf $YW $D/yeast11.fa -a $AY/paf/aln/alignments.paf -i $X/yeast_paf.impg; }
[[ " $SETS " == *" yeast "* ]] && { q ${N}_y_tpa $YW $D/yeast11.fa -a $AY/tpa/aln/alignments.tpa -i $X/yeast_tpa.impg; }
[[ " $SETS " == *" yeast "* ]] && { q ${N}_y_tpa_mc0 $YW $D/yeast11.fa -a $W/tpa-settings/yeast11.mc0.tpa -i $X/yeast_tpa_mc0.impg; }
[[ " $SETS " == *" human "* ]] && { q ${N}_h_paf $HW $D/human5.fa -a $AH/paf/aln/alignments.paf -i $X/human_paf.impg; }
[[ " $SETS " == *" human "* ]] && { q ${N}_h_tpa $HW $D/human5.fa -a $AH/tpa/aln/alignments.tpa -i $X/human_tpa.impg; }
[[ " $SETS " == *" human "* ]] && { q ${N}_h_tpa_mc0 $HW $D/human5.fa -a $W/tpa-settings/human5.mc0.tpa -i $X/human_tpa_mc0.impg; }
[[ " $SETS " == *" yeast "* ]] && { for p in y_paf:${N}_y_paf ${N}_y_paf:${N}_y_tpa ${N}_y_paf:${N}_y_tpa_mc0; do python3 $S/compare.py $YW $W/out ${p%:*} ${p#*:} $W/tables/$N.${p%:*}_vs_${p#*:}.tsv 10; done; }
[[ " $SETS " == *" human "* ]] && { for p in h_paf:${N}_h_paf ${N}_h_paf:${N}_h_tpa ${N}_h_paf:${N}_h_tpa_mc0; do python3 $S/compare.py $HW $W/out ${p%:*} ${p#*:} $W/tables/$N.${p%:*}_vs_${p#*:}.tsv 10; done; }
for f in $W/tables/$N.*_vs_*.tsv; do log "$(basename $f): $(grep -E '^(rows_a|rows_b|rows_same|rows_only_a|rows_only_b|tiles_differing|bp_only_a|bp_only_b)\b' $f | cut -f1,2 | tr '\t\n' '= ')"; done
[[ " $SETS " == *" yeast "* ]] && { python3 $S/tpa_vs_paf.py $YW $W/out ${N}_y_paf ${N}_y_tpa $I $D/yeast11.fa $AY/paf/aln/alignments.paf "-a $AY/paf/aln/alignments.paf -i $X/yeast_paf.impg" "-a $AY/tpa/aln/alignments.tpa -i $X/yeast_tpa.impg" $W/tables/$N.yeast.tpa_vs_paf.tsv > $W/logs/13-$N.yeast.tpa_vs_paf.log 2>&1; }
[[ " $SETS " == *" human "* ]] && { python3 $S/tpa_vs_paf.py $HW $W/out ${N}_h_paf ${N}_h_tpa $I $D/human5.fa $AH/paf/aln/alignments.paf "-a $AH/paf/aln/alignments.paf -i $X/human_paf.impg" "-a $AH/tpa/aln/alignments.tpa -i $X/human_tpa.impg" $W/tables/$N.human.tpa_vs_paf.tsv > $W/logs/13-$N.human.tpa_vs_paf.log 2>&1; }
for s in $SETS; do
  log "$N $s: $(tail -1 $W/logs/13-$N.$s.tpa_vs_paf.log | cut -d']' -f2-)"
  log "$N $s shift bp (|bed_paf - bed_tpa|: ends): $(awk -F'\t' 'NR>1{d=$5-$6; if(d<0)d=-d; print d}' $W/tables/$N.$s.tpa_vs_paf.tsv | sort -n | uniq -c | awk '{printf "%s:%s ", $2, $1}')"
done
log "end 13-tpa-check $N"
