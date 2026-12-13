#!/bin/bash
# Rebuild the FastGA CIGARs of the graph's alignments from FastGA's own tracepoints, with edit distance and with
# gap-affine costs, and count gap-pair indels in each (cigarstats.py). Then rerun gapsource.py with each PAF.
# Needs 06-gap-source.sh outputs in $D/gap, the impg 14b4840 binaries in $B, and tp-realign built in $D/tp/tp-realign.
set -euxo pipefail
D=${D:-/scratch/guarracino/tmp/impg-paper/indels}; B=${B:-$D/bin/impg14}; X=$D/scripts; REFP='S288C#0#chrV'
mkdir -p $D/tp && cd $D/tp
echo "start $(TZ=MST7 date)"
# The filtered .1aln the graph uses; its ALNtoPAF -x PAF must equal the graph's PAF (CIGARs included).
$B/impg align --sequence-files $D/in/chrV.fa.gz --format 1aln -o aln.1aln -t 24 > align.log 2>&1
(cd aln.1aln && $B/ALNtoPAF -x -T8 alignments.1aln) > alntopaf.paf
cmp <(cut -f1-12 alntopaf.paf | sort) <(cut -f1-12 $D/gap/aln/alignments.paf | sort)
cmp <(paste <(cut -f1-9 alntopaf.paf) <(grep -o 'cg:Z:[^	]*' alntopaf.paf) | sort) \
    <(paste <(cut -f1-9 $D/gap/aln/alignments.paf) <(grep -o 'cg:Z:[^	]*' $D/gap/aln/alignments.paf) | sort)
$B/ONEview aln.1aln/alignments.1aln > aln.txt
for m in edit affine:4,6,2; do
  n=${m%%:*}
  tp-realign/target/release/tp-realign aln.txt $D/in/chrV.fa.gz alntopaf.paf $m > tp.$n.paf 2> tp.$n.log
  tail -1 tp.$n.log
done
python3 -I $X/cigarstats.py $REFP alntopaf=alntopaf.paf edit=tp.edit.paf affine=tp.affine.paf > cigarstats.tsv
cat cigarstats.tsv
PH=$(grep '^P' $D/gap/seqwish.gfa | cut -f2 | awk -F'#' '{p[$1] = p[$1] (p[$1] ? "," : "") $1 "#" $2} END {for (s in p) printf "%s=%s;", s, p[s]}')
for n in edit affine; do
  (cd $D/gap && python3 -I $X/gapsource.py $D/cls/impg_only.tsv $D/hap hap cov $D/tp/tp.$n.paf $REFP seqwish.strict.vcf "$PH") > gapsource.$n.tsv
done
echo "end $(TZ=MST7 date)"
