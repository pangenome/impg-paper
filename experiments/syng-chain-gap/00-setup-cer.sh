#!/usr/bin/env bash
# yeast11-cer inputs on octopus01: yeast11-cer.fa from lambda01; the 2026-12-08 yeast11 FastGA and wfmash PAFs (sha256 checked) filtered to records whose
# query and target are both among the 6 S. cerevisiae haplotypes; the same tiles, Fig. 2 regions, SVs and large SVs as yeast11; a new syng index (impg ea6c6e2).
set -euxo pipefail
export SET=yeast11-cer
source "$(dirname "$0")/config.sh"
OLD=/tmp/impg-paper/syng-chain-gap
L=lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/input
log "start 00-setup-cer: impg $IMPG_COMMIT ($($IMPG --version))"
mkdir -p $D/paf $D/syng
rsync -a $L/yeast11-cer.fa $L/yeast11-cer.fa.fai $L/yeast11-cer.haplotypes.txt $D/
echo "fda4ccd778963790f2af6a3ea7928413abc5f05ba60d18e3a3cb3387fcc181b9  $FA" | sha256sum -c
cp $OLD/data/windows.tsv $WIN
cp $OLD/scripts/copies.yeast11.tsv $S/
cp $OLD/regions.tsv $OLD/regions_large.tsv $W/
grep -F -e fastga.paf -e wfmash.paf $OLD/inputs.sha256 | sha256sum -c
sha256sum $OLD/data/windows.tsv
for al in fastga wfmash; do
  awk -F'\t' 'NR==FNR {keep[$1]; next} {split($1, q, "#"); split($6, t, "#"); if ((q[1] "#" q[2]) in keep && (t[1] "#" t[2]) in keep) print}' $D/yeast11-cer.haplotypes.txt $OLD/data/paf/$al.paf > $D/paf/$al.paf
  log "$al: kept $(wc -l < $D/paf/$al.paf) of $(wc -l < $OLD/data/paf/$al.paf) records (dropped: query or target not in yeast11-cer)"
  cut -f1,6 $D/paf/$al.paf | tr '\t' '\n' | cut -d'#' -f1,2 | sort | uniq -c
done
log "syng index start: $IMPG syng -f $FA -t 32 -v 2"
python3 $S/timed.py $W/syng_build.stats syng_build $W/syng_build.out $W/syng_build.err $TS $IMPG syng -f $FA -o $SYNG -t 32 -v 2
cat $W/syng_build.stats
log "syng index end"
sha256sum $D/syng/* $FA $D/paf/*.paf $WIN | tee $W/inputs.sha256
[ "$(awk -F'\t' '$5=="tile"' $WIN | wc -l)" -eq 129 ]
[ "$(tail -n +2 $W/regions.tsv | wc -l)" -eq 14 ]
[ "$(tail -n +2 $W/regions_large.tsv | wc -l)" -eq 10 ]
log "end 00-setup-cer"
