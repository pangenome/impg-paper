#!/usr/bin/env bash
# Analyses behind the full inversion fix (octopus01, THREADS threads, outputs in $W):
# (1) PGGB 0.7.4 rerun on yeast12nd chrV with the Fig. 3 parameters (-n 12 -p 75, same hash d43b9fa as the Fig. 3 graph) to get its
#     wfmash PAF and seqwish graph; per SyRI INV call the PAF records (pafcall.py) and the state in the seqwish and final graphs.
# (2) Bridge node classes (bridgeclass.py) of the 33/34 graphs (base, fix, base_flank2k, fix_flank2k) and PGGB.
# (3) The 37 kb CR85 inversion in fix_flank2k: CR85 walk against S288C (walkruns.py), vg snarls on the whole graph and on the
#     S288C 300-520 kb subgraph (odgi extract), vg deconstruct -a of the subgraph (invvcf.py).
# Usage: 37-invfix-analysis.sh SCRIPTDIR THREADS
set -euxo pipefail
S=$(readlink -f "$1"); T=$2
W=/moosefs/guarracino/tmp/impg-paper/invfix; FA=/tmp/impg-paper/filter-paths/in/chrV.fa.gz; I=/tmp/impg-paper/invsteps
G=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin; PY="$G/python3 -I"; IC=$S/indel-concordance; TRUTH=$IC/results/filter-paths/invtruth/truth.tsv
REFP=S288C#0#chrV; PO=$W/pggb-orig/chrV.fa.gz.d43b9fa.11fba48.719d4a5.smooth.final   # Fig. 3 PGGB graph, from octopus07 fig3-32933b8/in
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
cd $W; mkdir -p q1 bclass snarls walk sub
log "start 37-invfix-analysis.sh: host $(hostname), scripts $S ($(cat "$S/COMMIT")), threads $T"
echo "0697a49b18a2063053b81a545f5c1651  $FA" | md5sum -c
# (1) PGGB
if [ ! -s pggb.exit ]; then
  PATH=$G:$PATH pggb -i $FA -o pggb -n 12 -p 75 -t $T -V S288C -D $W/pggb-tmp > pggb.run.log 2>&1; echo $? > pggb.exit
fi
P=pggb/chrV.fa.gz.d43b9fa; PF=$P.11fba48.719d4a5.smooth.final; SQ=q1/pggb.seqwish.gfa
# pggb deletes its seqwish graph: rebuild it with the seqwish command of the PGGB log
[ -s $SQ ] || $G/seqwish -s $FA -p $P.alignments.wfmash.paf -k 23 -f 0 -g $SQ -B 10M -t $T --temp-dir $W/q1 -P > q1/seqwish.log 2>&1
log "PGGB rerun: $(grep -c . $P.alignments.wfmash.paf) wfmash records, commands: $(grep -E '^(wfmash|seqwish|smoothxg) ' pggb/*.log | tr '\n' ';')"
for g in "pggb_orig=$PO.gfa" "pggb_rerun=$PF.gfa" "pggb_seqwish=$SQ"; do
  n=${g%%=*}; $PY $IC/invgraph.py ${g#*=} $PO.S288C.vcf $TRUTH $n > q1/$n.invgraph.tsv 2> q1/$n.invgraph.log
  $PY $IC/pafcall.py $P.alignments.wfmash.paf $TRUTH q1/$n.invgraph.tsv > q1/$n.pafcall.tsv 2> q1/$n.pafcall.log
  log "$n: $(cat q1/$n.invgraph.log); $(cat q1/$n.pafcall.log)"
done
$PY $IC/invvcf.py 397454 432920 $PO.S288C.vcf $PF.S288C.vcf > q1/pggb.invvcf.tsv
# (2) bridge classes
for g in base fix base_flank2k fix_flank2k "pggb=$PO.gfa"; do
  n=${g%%=*}; f=$I/$n/impg.gfa; [ "$n" = pggb ] && f=${g#*=}
  $PY $IC/bridgeclass.py $f $REFP 5000 $TRUTH 1000 $n > bclass/$n.tsv 2> bclass/$n.log; log "$(cat bclass/$n.log | tr '\n' ' ')"
  awk -F'\t' -v n=$n 'NR > 1 {a = $5; b = $6; r = (a < 30000 && b > 550000) ? "chromosome_ends" : (a >= 430000 && b <= 510000) ? "Ty_430-510k" : "other"
    c[r "\t" $9]++; if ($8 > 5000) d[r]++} END {for (x in c) print n "\t" x "\t" c[x]; for (x in d) print n "\t" x "\ttwo-sided\t" d[x]}' bclass/$n.tsv | sort
done > bclass/regions.tsv
# (3) the 37 kb inversion in fix_flank2k
for g in fix_flank2k base_flank2k; do $PY $IC/walkruns.py $I/$g/impg.gfa $REFP CR85#0#chrV 340000 460000 3000 > walk/$g.CR85.tsv; done
$G/vg snarls -t $T $I/fix_flank2k/impg.gfa | $G/vg view -R - > snarls/fix_flank2k.json
$G/vg snarls -t $T $PO.gfa | $G/vg view -R - > snarls/pggb.json
$PY $IC/snarlwin.py $I/fix_flank2k/impg.gfa snarls/fix_flank2k.json $REFP 380000 445000 > snarls/fix_flank2k.win.tsv
$PY $IC/snarlwin.py $PO.gfa snarls/pggb.json $REFP 380000 460000 > snarls/pggb.win.tsv
$G/odgi build -t $T -g $I/fix_flank2k/impg.gfa -o sub/fix_flank2k.og
$G/odgi extract -t $T -i sub/fix_flank2k.og -r $REFP:300000-520000 -d 0 -E -o sub/sub.og
$G/odgi view -i sub/sub.og -g > sub/sub.gfa
$G/vg snarls -t $T sub/sub.gfa | $G/vg view -R - > sub/sub.snarls.json
$PY $IC/snarlwin.py sub/sub.gfa sub/sub.snarls.json $REFP:299993-520015 80000 145000 > sub/sub.win.tsv
$G/vg deconstruct -P S288C -a -t $T sub/sub.gfa > sub/sub.vg.vcf 2> sub/sub.vg.log
$PY $IC/invvcf.py 97000 133000 sub/sub.vg.vcf > sub/sub.invvcf.tsv
for f in snarls/fix_flank2k.win.tsv snarls/pggb.win.tsv sub/sub.win.tsv sub/sub.invvcf.tsv; do log "$f: $(grep -v '^count' $f | tr '\n' ';')"; done
log "end 37-invfix-analysis.sh"
