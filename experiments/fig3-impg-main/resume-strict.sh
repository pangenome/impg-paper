#!/usr/bin/env bash
# Finish the chrV strict comparison of run.sh from the impg vcfwave output it already wrote (vcfwave took 11.6 h on the
# 170,402 bp LV=0 site at chrV:80,768), with bcftools sort temporary files on /scratch: the first try put 13 GB of
# temporary files in octopus07 /tmp (16 GB root disk), and we stopped it. The commands are those of indel-concordance/
# 01-normalize.sh after the impg vcfwave line, then 02-truth.sh, 03-hapeval.sh and the strict.tsv of strict-compare.sh.
# Usage: resume-strict.sh SCRIPTS [THREADS]   (on octopus07, in /scratch/guarracino/tmp/impg-paper/fig3-SHA7)
set -euxo pipefail
export TZ=MST7   # as 01-normalize.sh
S=$1; export T=${2:-24}
W=$(pwd); export D=$W/chrV/strict X=$S/indel-concordance REFP=S288C#0#chrV
TOOLS=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin; export PATH=$TOOLS:$PATH
VCFWAVE=/moosefs/guarracino/tools/vcflib-b6f022c/vcfwave; VCFWAVE_OPTS='-p 0,19,39,3,39,3'
export TMPDIR=$W/tmp; mkdir -p "$TMPDIR"
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
N=$D/norm; cd "$N"
log "start resume-strict: $N, impg.wave.vcf $(stat -c %s impg.wave.vcf) bytes, TMPDIR $TMPDIR, vcfwave $VCFWAVE (md5 $(md5sum < "$VCFWAVE" | cut -c1-12)), options '$VCFWAVE_OPTS'"
bcftools norm -c w -f ref.fa -m -any impg.wave.vcf -Ou 2> impg.strict.log | bcftools sort -T "$TMPDIR/sort.XXXXXX" -Ov -o impg.strict.vcf
for l in split trim strict; do log "impg $l: $(grep -vc '^#' impg.$l.vcf) records; $(tail -1 impg.$l.log 2>/dev/null)"; done
for v in pggb pggb.lv0; do
  log "$v: $(grep -vc '^#' $v.raw.vcf) records"
  bcftools norm -c w -f ref.fa $v.raw.vcf -Ov -o /dev/null 2> $v.refcheck.log
  log "$v REF check: $(awk '/REF_MISMATCH|mismatch/ {n++} END {print n + 0}' $v.refcheck.log) REF mismatches"
  grep -q 'REF_MISMATCH\|mismatch' $v.refcheck.log && { log "$v: REF mismatches, see $N/$v.refcheck.log"; exit 1; }
  bcftools norm -m -any $v.raw.vcf -Ov -o $v.split.vcf 2> $v.split.log
  bcftools norm -c w -f ref.fa -m -any $v.raw.vcf -Ou 2> $v.trim.log | bcftools sort -T "$TMPDIR/sort.XXXXXX" -Ov -o $v.trim.vcf
  ls=(split trim)
  if [ $v != pggb ]; then
    "$VCFWAVE" -t $T --quiet $VCFWAVE_OPTS $v.raw.vcf > $v.wave.vcf 2> $v.wave.log
    bcftools norm -c w -f ref.fa -m -any $v.wave.vcf -Ou 2> $v.strict.log | bcftools sort -T "$TMPDIR/sort.XXXXXX" -Ov -o $v.strict.vcf
    ls+=(strict)
  fi
  for l in "${ls[@]}"; do log "$v $l: $(grep -vc '^#' $v.$l.vcf) records; $(tail -1 $v.$l.log 2>/dev/null)"; done
done
for l in split trim strict; do
  p=pggb; [ $l = strict ] && p=pggb.lv0
  log "compare $l: impg.$l vs $p.$l"
  python3 -I "$X/compare.py" impg.$l.vcf $p.$l.vcf cmp.$l
done
python3 -I "$X/../yeast235/vcf_compare.py" impg.split.vcf pggb.split.vcf > cmp.split.vcf_compare.tsv
log "end 01-normalize part"
for s in 02-truth 03-hapeval; do bash "$X/$s.sh" > "$D/logs/$s.log" 2>&1 || { log "$s failed, see $D/logs/$s.log"; exit 1; }; done
O=$D
{ printf 'level\ttype\timpg\tpggb\tshared\tonly_impg\tonly_pggb\tshared_of_impg\tshared_of_pggb\n'
  for l in split trim strict; do tail -n +2 "$O/norm/cmp.$l.tsv" | sed "s/^/$l\t/"; done
  printf 'level\ttype\tbase_tp\tcall_tp\tfp\tfn\tprecision\trecall\n'
  tail -n +2 "$O/hap/eval.summary.tsv" | grep -v '^ti[fp]\|^tpf'; } > "$O/strict.tsv"
cp "$O/strict.tsv" "$W/out/strict.tsv"
cat "$O/strict.tsv" >&2
log "end resume-strict"
