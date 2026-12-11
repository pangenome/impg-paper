#!/usr/bin/env bash
# Inputs: yeast11 and yeast11-cer FASTA (lambda01 input/), the 129-tile windows file (window-offtarget), the 2026-12-08 yeast11 FastGA PAF (octopus01 copy,
# the one used in experiments/syng-chain-gap) and its 6-haplotype S. cerevisiae subset; syng indexes (impg main 600729c, default s=8, L=63);
# truth = impg main on the FastGA PAF for the 129 tiles, -d 0 (as syng-chain-gap/01-paf.sh).
set -euxo pipefail
source "$(dirname "$0")/config.sh"
log "start 01-setup: impg main $($IMPG_MAIN --version)"
mkdir -p $D/paf $W/idx/yeast11 $W/idx/yeast11-cer
ln -sf $B/input/yeast11.fa $B/input/yeast11.fa.fai $B/input/yeast11-cer.fa $B/input/yeast11-cer.fa.fai $B/input/yeast11-cer.haplotypes.txt $D/
cp $B/ci-tmp/window-offtarget/windows.tsv $WIN
[ -s $D/paf/fastga.paf ] || rsync -a octopus01:/tmp/impg-paper/syng-chain-gap/data/paf/fastga.paf $D/paf/fastga.paf
sha256sum -c - <<SHA
df34016720866bbce8e967baab516a830c5fe9479e8f9f92cda190f36a02705e  $D/yeast11.fa
fda4ccd778963790f2af6a3ea7928413abc5f05ba60d18e3a3cb3387fcc181b9  $D/yeast11-cer.fa
280bbc197d5ef532c5daaeff5948ff46cd20260021c01700a102cb0a79c89f00  $WIN
f5d35c9614c766119965107834fab5412a0dd17ccdd596da3b719abd11f2e619  $D/paf/fastga.paf
SHA
awk -F'\t' 'NR==FNR {keep[$1]; next} {split($1, q, "#"); split($6, t, "#"); if ((q[1] "#" q[2]) in keep && (t[1] "#" t[2]) in keep) print}' $D/yeast11-cer.haplotypes.txt $D/paf/fastga.paf > $D/paf/fastga-cer.paf
echo "17b1331e568942b3a4da7ce5c2550773b0f73365b6646719ecafa882648bfea3  $D/paf/fastga-cer.paf" | sha256sum -c
log "fastga-cer.paf: kept $(wc -l < $D/paf/fastga-cer.paf) of $(wc -l < $D/paf/fastga.paf) records (dropped: query or target not S. cerevisiae)"
[ "$(awk -F'\t' '$5=="tile"' $WIN | wc -l)" -eq 129 ]
for set in yeast11 yeast11-cer; do
  log "start syng index $set"
  python3 $S/timed.py $W/logs/index.stats $set $W/logs/index-$set.out $W/logs/index-$set.err $TS $IMPG_MAIN syng -f $D/$set.fa -o $W/idx/$set/$set.syng -t 32 -v 1
  log "end syng index $set: $(du -cb $W/idx/$set/$set.syng.* | tail -1 | cut -f1) bytes"
done
for t in yeast11:fastga yeast11-cer:fastga-cer; do
  set=${t%%:*}; paf=${t#*:}; O=$W/out/truth/$set; mkdir -p $O
  log "start truth $set from $paf.paf"
  $IMPG_MAIN index -a $D/paf/$paf.paf -i $O/aln.impg -t 8 2> $O/index.err
  awk -F'\t' '$5=="tile"{print NR-1"\t"$1}' $WIN | while IFS=$'\t' read -r i win; do
    $IMPG_MAIN query -a $D/paf/$paf.paf -i $O/aln.impg -r "$win" -o bed -d 0 --sequence-files $D/$set.fa -t 1 > $O/$i.bed 2> $O/$i.err
  done
  log "end truth $set: $(ls $O/*.bed | wc -l) tiles, $(cat $O/*.bed | wc -l) rows"
done
sha256sum $W/idx/*/*.syng.* $D/paf/*.paf | tee $W/logs/inputs.sha256
log "end 01-setup"
