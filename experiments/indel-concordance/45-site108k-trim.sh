#!/usr/bin/env bash
# Does trimming the overlapping ends of records of one sequence pair (paftrim.py) shrink the 108,235 bp site? The kept PAF of run AB
# (= impg 69a9964), trimmed, then impg 69a9964 graph (pggb engine, --no-filter), gfa2vcf, sitewin.py, cutleak.py, and the 380-500 kb
# evaluation (44-site108k-eval.sh, LV=0, default vcfwave). octopus07. Usage: 45-site108k-trim.sh THREADS MAXOV (largest overlap trimmed, bp)
set -euxo pipefail
T=$1; MAXOV=$2; W=/scratch/guarracino/tmp/impg-paper/site108k; I=/moosefs/guarracino/tools/impg-main-69a9964/impg; export PATH=$(dirname $I):$PATH
F=/scratch/guarracino/tmp/impg-paper/fig3-69a9964; AB=/moosefs/guarracino/tmp/impg-paper/invpr/runs/AB/debug/final.paf; FA=$F/in/chrV.fa.gz
G=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin; PY="$G/python3 -I"; X=$(dirname "$(readlink -f "$0")"); REFP=S288C#0#chrV
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p $W/trim$MAXOV; cd $W/trim$MAXOV
log "start 45: impg $I, threads $T, PAF $AB ($(wc -l < $AB) records)"
$PY $X/paftrim.py $AB $MAXOV > trim.paf 2> paftrim.log; log "$(cat paftrim.log)"
$TIME -v $I graph --sequence-files $FA -a trim.paf --no-filter -g trim.gfa --temp-dir $W/trim$MAXOV --deterministic -t $T > graph.log 2>&1
log "trim graph: $(grep -c '^S' trim.gfa) nodes, md5 $(md5sum < trim.gfa | cut -c1-8), $(grep 'Elapsed' graph.log | tr -s ' ')"
$I gfa2vcf -g trim.gfa -r $REFP -o trim.vcf -t $T > gfa2vcf.log 2>&1
$PY $X/sitewin.py 386530 494764 trim.vcf > sitewin.tsv; log "sitewin: $(tail -1 sitewin.tsv)"
awk -F'\t' '!/^#/ && $8 ~ /(^|;)LV=0(;|$)/ && length($4) > 5000 {print $2 "\t" length($4)}' trim.vcf > lv0.over5kb.tsv; log "LV=0 REF > 5 kb (POS, REF): $(tr '\n\t' '; ' < lv0.over5kb.tsv)"
$PY $X/cutleak.py trim.gfa $REFP 386530 $(seq -s, 433000 1000 494000),494700,494764 > cutleak.txt
log "cutleak: $(grep '^##' cutleak.txt | sed 's/.*RIGHT \([0-9]*\) .*: /\1 /' | awk '{k = $0; sub(/^[0-9]+ /, "", k); if (k != p) printf "%s: %s; ", $1, k; p = k}')"
bash $X/44-site108k-eval.sh trim$MAXOV.default trim.vcf trim.gfa wave "-p 0,19,39,3,39,3" $T > eval.log 2>&1
log "end 45"
