#!/usr/bin/env bash
# Fig. 3d strict step (vcfbub -l 0 -a 10000 on both VCFs, as fig3-impg-main/strict-vcfbub.sh) with two vcfwave builds, one
# after the other on the same host, -t 24: vcflib b118a9b (guix) and b6f022c (11-build-vcflib.sh). Same inputs as the Fig. 3d
# run (impg 69a9964 chrV graph md5 6086fd2f and VCF, PGGB -p 75 VCF and GFA). Writes OUT/LABEL/strict.tsv, vcfwave.tsv,
# OUT/strict.diff.txt (old vs new) and OUT/calls.md5.tsv (md5 of CHROM POS REF ALT GT of every strict VCF).
# Usage: 46-vcflib-fig3d.sh SCRIPTS OUT OLD_VCFWAVE NEW_VCFWAVE   (on octopus07, SCRIPTS = a copy of experiments/)
set -euxo pipefail
export TZ=CET-1   # the laptop's zone (CET, UTC+1); octopus lacks the tzdata zone files
S=$1; O=$2; OLD=$3; NEW=$4; W=/scratch/guarracino/tmp/impg-paper/fig3-69a9964; C=$W/chrV
P=chrV.fa.gz.d43b9fa.11fba48.719d4a5.smooth.final
export PATH=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin:$PATH TMPDIR=$O/tmp T=24 STRICT_POP=vcfbub
export VCFBUB=/moosefs/guarracino/git/vcfbub/target/release/vcfbub VCFBUB_OPTS='-l 0 -a 10000'
export VCFWAVE=/moosefs/guarracino/tmp/impg-paper/gfa2vcf-nested/vcfwave-timed.sh VCFWAVE_OPTS='-p 0,19,39,3,39,3'
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p "$O/tmp"
log "start 46-vcflib-fig3d: host $(hostname), scripts $S ($(cat "$S/COMMIT")), old $OLD (md5 $(md5sum < "$OLD" | cut -c1-12)), new $NEW (md5 $(md5sum < "$NEW" | cut -c1-12)), vcfbub $VCFBUB_OPTS, -t $T"
[ "$(md5sum < "$C/impg.gfa" | cut -c1-8)" = 6086fd2f ] || { log "impg.gfa md5 is not 6086fd2f"; exit 1; }
REFP=$(awk -F'\t' '$1 == "P" && index($2, "S288C#0#chrV") == 1 {print $2; exit}' "$C/impg.gfa")
for l in b118a9b:$OLD b6f022c:$NEW; do
  L=${l%%:*}; export VW_REAL=${l#*:} VW_LOG=$O/$L/vcfwave.tsv
  [ ! -e "$O/$L" ] || { log "$O/$L exists, not overwritten"; exit 1; }
  mkdir -p "$O/$L"; log "start $L: $VW_REAL"
  bash "$S/indel-concordance/strict-compare.sh" "$C/impg.vcf" "$C/impg.gfa" "$W/in/$P.S288C.vcf" "$W/in/$P.gfa" "$W/in/chrV.fa.gz" "$REFP" "$O/$L" > "$O/$L.log" 2>&1
  log "end $L: vcfwave calls (s, max RSS kB, exit, input): $(tr '\n' ';' < "$VW_LOG")"
done
# calls without ID and INFO: md5 of CHROM POS REF ALT and the sample columns, per tool and level
for L in b118a9b b6f022c; do for v in impg pggb.lv0; do for s in wave strict; do
  printf '%s\t%s\t%s\t%s\t%s\n' $L $v $s "$(grep -vc '^#' $O/$L/norm/$v.$s.vcf)" "$(grep -v '^#' $O/$L/norm/$v.$s.vcf | cut -f1,2,4,5,10- | sort | md5sum | cut -c1-12)"
done; done; done | tee "$O/calls.md5.tsv"
diff "$O/b118a9b/strict.tsv" "$O/b6f022c/strict.tsv" > "$O/strict.diff.txt" && log "strict.tsv identical" || log "strict.tsv differs: $(grep -c '^<' "$O/strict.diff.txt") rows"
diff -q "$O/b6f022c/strict.tsv" "$C/strict-vcfbub/strict.tsv" && log "b6f022c strict.tsv = Fig. 3d strict-vcfbub/strict.tsv" || log "b6f022c strict.tsv differs from Fig. 3d strict-vcfbub/strict.tsv"
log "end 46-vcflib-fig3d"
