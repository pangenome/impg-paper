#!/usr/bin/env bash
# Fig. 3d strict step with vcfbub -l 0 -a 10000 on both raw VCFs (STRICT_POP=vcfbub of 01-normalize.sh) instead of LV=0 only:
# same inputs as run.sh STEPS=chrV (impg 69a9964 chrV graph md5 6086fd2f and VCF, PGGB -p 75 VCF and GFA), vcfwave -t 24 as
# the LV=0 run, timed per call; then hapwin.py on the old (strict/) and new (strict-vcfbub/) rtg vcfeval directories.
# Usage: strict-vcfbub.sh SCRIPTS   (on octopus07, SCRIPTS = a copy of experiments/)
set -euxo pipefail
export TZ=CET-1   # the laptop's zone (CET, UTC+1); octopus lacks the tzdata zone files
S=$1; W=/scratch/guarracino/tmp/impg-paper/fig3-69a9964; C=$W/chrV; O=$C/strict-vcfbub
P=chrV.fa.gz.d43b9fa.11fba48.719d4a5.smooth.final
export PATH=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin:$PATH TMPDIR=$W/tmp T=24 STRICT_POP=vcfbub
export VCFBUB=/moosefs/guarracino/git/vcfbub/target/release/vcfbub VCFBUB_OPTS='-l 0 -a 10000'
export VW_REAL=/moosefs/guarracino/tools/vcflib-b6f022c/vcfwave VCFWAVE=/moosefs/guarracino/tmp/impg-paper/gfa2vcf-nested/vcfwave-timed.sh VCFWAVE_OPTS='-p 0,19,39,3,39,3'
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
log "start strict-vcfbub: host $(hostname), scripts $S ($(cat "$S/COMMIT")), vcfbub $VCFBUB ($($VCFBUB -V)) $VCFBUB_OPTS, vcfwave $VW_REAL -t $T"
[ "$(md5sum < "$C/impg.gfa" | cut -c1-8)" = 6086fd2f ] || { log "impg.gfa md5 is not 6086fd2f"; exit 1; }
REFP=$(awk -F'\t' '$1 == "P" && index($2, "S288C#0#chrV") == 1 {print $2; exit}' "$C/impg.gfa")
rm -rf "$O"; mkdir -p "$O"; export VW_LOG=$O/vcfwave.tsv
bash "$S/indel-concordance/strict-compare.sh" "$C/impg.vcf" "$C/impg.gfa" "$W/in/$P.S288C.vcf" "$W/in/$P.gfa" "$W/in/chrV.fa.gz" "$REFP" "$O" > "$O.log" 2>&1
log "vcfwave calls (seconds, max RSS kB, exit, input): $(tr '\n' ';' < "$VW_LOG")"
for v in impg pggb; do log "$v: $(grep -vc '^#' $O/norm/$v.raw.vcf) raw, $(grep -vc '^#' $O/norm/$v.lv0.raw.vcf) after vcfbub, md5 $(md5sum < $O/norm/$v.lv0.raw.vcf | cut -c1-8)"; done
{ python3 -I "$S/fig3-impg-main/hapwin.py" "$C/strict/hap" lv0; python3 -I "$S/fig3-impg-main/hapwin.py" "$O/hap" vcfbub | tail -n +2; } > "$O/hapwin.tsv"
mkdir -p "$W/out/strict-vcfbub"; cp "$O/strict.tsv" "$O/hapwin.tsv" "$VW_LOG" "$W/out/strict-vcfbub/"
cp /scratch/guarracino/tmp/impg-paper/gfa2vcf-nested/L0/vcfwave.tsv "$W/out/strict-vcfbub/vcfwave.lv0.tsv"   # the timed LV=0 run, same inputs and -t 24
log "end strict-vcfbub"
