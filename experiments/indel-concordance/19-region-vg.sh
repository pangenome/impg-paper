#!/usr/bin/env bash
# Fig. 3e region graphs (FastGA PAF, 5 regions): is the drop in impg gfa2vcf SNV/indel counts from a39d01a to 32933b8 in the graphs
# or in how povu groups sites? On both graph sets: impg 4c9ab4f (povu b9ac5d6) and 32933b8 (povu 8178a33) gfa2vcf, vg deconstruct
# (top-level and -a). Usage: 19-region-vg.sh SCRIPTDIR [THREADS]   (on octopus11). Output: $W/regions/types.tsv
set -euxo pipefail
export TZ=CET-1
S=$(readlink -f "$1"); T=${2:-8}
W=/scratch/guarracino/tmp/impg-paper/site170k/regions; G=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p "$W/a39d01a" "$W/32933b8" "$W/vcf"; cd "$W"
rsync -a 'lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/analysis/yeast12nd/region/fastga.none.paf/*.{gfa,vcf}' a39d01a/
rsync -a 'octopus07:/scratch/guarracino/tmp/impg-paper/fig3-32933b8/region/*.{gfa,vcf}' 32933b8/
md5sum a39d01a/* 32933b8/* >&2
for r in ACT1 CUP1 ENA MAL1 ASP3; do
  for g in a39d01a 32933b8; do
    log "$r $g graph: $(grep -c '^S' $g/$r.gfa) S, $(awk '$1 == "S" {l += length($3)} END {print l}' $g/$r.gfa) bp, $(grep -c '^P' $g/$r.gfa) P"
    cp $g/$r.vcf vcf/$r.g$g.orig.vcf
    rp=$(awk -F'\t' '$1 == "P" && index($2, "S288C#") == 1 {print $2; exit}' $g/$r.gfa)
    for v in 4c9ab4f 32933b8; do /moosefs/guarracino/tools/impg-main-$v/impg gfa2vcf -g $g/$r.gfa -r "$rp" -o vcf/$r.g$g.povu$v.vcf -t "$T" 2> vcf/$r.g$g.povu$v.log; done
    $G/vg deconstruct -P S288C -t "$T" $g/$r.gfa > vcf/$r.g$g.vg-top.vcf 2> vcf/$r.g$g.vg-top.log
    $G/vg deconstruct -P S288C -a -t "$T" $g/$r.gfa > vcf/$r.g$g.vg-all.vcf 2> vcf/$r.g$g.vg-all.log
  done
done
python3 -I "$S/vcftypes.py" vcf/*.vcf | sed 's#vcf/##' > types.tsv
column -t types.tsv >&2
log end
