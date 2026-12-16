#!/usr/bin/env bash
# Resume the chrIV holdout row 5,4,6,2,24,1 after its 01-normalize failed on a full disk (bcftools sort could not write
# impg.strict.vcf, octopus02 2026-12-14). impg.wave.vcf is complete (vcfwave exited 0 at 07:07 MST, before the disk filled),
# so we redo only the steps after it, with the same commands as ic2/01-normalize.sh (lines 41-52) and strict-compare.sh.
# PGGB files are copied from the finished 2,4,6,2,24,1 row: same PGGB input (pggb.raw.vcf and ref.fa md5 checked below).
# Usage: resume-chrIV.sh   (on octopus02, detached)
set -euxo pipefail
export TZ=MST7
R=/scratch/guarracino/tmp/impg-paper/indels/poa-scores; X=$(cd "$(dirname "$0")" && pwd)
O=$R/chrIV/5_4_6_2_24_1/povu-b9ac5d6-wave; S=$O/strict; N=$S/norm; DONE=$R/chrIV/2_4_6_2_24_1/povu-b9ac5d6-wave/strict/norm
export PATH=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin:$PATH D=$S REFP=S288C#0#chrIV T=16
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
log "start resume-chrIV.sh: $O, PGGB files from $DONE"
for f in pggb.raw.vcf ref.fa; do [ "$(md5sum < $N/$f)" = "$(md5sum < $DONE/$f)" ] || { log "$f differs from $DONE"; exit 1; }; done
grep -q '^\[merge_blocks\] Error: cannot write to impg.strict.vcf' $S/logs/01-normalize.log || { log "unexpected failure in 01-normalize.log"; exit 1; }
cd $N; rm -f impg.strict.vcf; mkdir -p sort-tmp
bcftools norm -c w -f ref.fa -m -any impg.wave.vcf -Ou 2> impg.strict.log | bcftools sort -T sort-tmp -Ov -o impg.strict.vcf
rmdir sort-tmp
for l in split trim strict; do log "impg $l: $(grep -vc '^#' impg.$l.vcf) records"; done
for f in pggb.refcheck.log pggb.split.log pggb.split.vcf pggb.trim.log pggb.trim.vcf pggb.lv0.raw.vcf pggb.lv0.refcheck.log pggb.lv0.split.log pggb.lv0.split.vcf pggb.lv0.trim.log pggb.lv0.trim.vcf pggb.lv0.wave.log pggb.lv0.wave.vcf pggb.lv0.strict.log pggb.lv0.strict.vcf; do cp $DONE/$f .; done
for l in split trim strict; do p=pggb; [ $l = strict ] && p=pggb.lv0; python3 -I $R/ic2/compare.py impg.$l.vcf $p.$l.vcf cmp.$l; done
python3 -I $R/ic2/../yeast235/vcf_compare.py impg.split.vcf pggb.split.vcf > cmp.split.vcf_compare.tsv
for s in 02-truth 03-hapeval; do bash $R/ic2/$s.sh > $S/logs/$s.log 2>&1 || { log "$s failed, see $S/logs/$s.log"; exit 1; }; done
{ printf 'level\ttype\timpg\tpggb\tshared\tonly_impg\tonly_pggb\tshared_of_impg\tshared_of_pggb\n'
  for l in split trim strict; do tail -n +2 "$N/cmp.$l.tsv" | sed "s/^/$l\t/"; done
  printf 'level\ttype\tbase_tp\tcall_tp\tfp\tfn\tprecision\trecall\n'
  tail -n +2 "$S/hap/eval.summary.tsv" | grep -v '^ti[fp]\|^tpf'; } > "$S/strict.tsv"
D=$S bash $R/ic2/04-classify.sh > $O/classify.log 2>&1
SUB=povu-b9ac5d6-wave python3 $X/table.py $R/chrIV 5,4,6,2,24,1 2,4,6,2,24,1 > $R/chrIV.povu-b9ac5d6-wave.tsv
cat $R/chrIV.povu-b9ac5d6-wave.tsv >&2
log "end resume-chrIV.sh"
