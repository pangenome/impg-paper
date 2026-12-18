#!/usr/bin/env bash
# Why is the yeast12nd chrV LV=0 site of impg 32933b8 at S288C chrV:80,768 170 kb long? Same three chrV graphs through
# impg gfa2vcf (povu) and vg deconstruct (top-level and -a), then a table of the largest LV=0 REF span, the LV=0 count and the
# records in the window 80,768-251,170. Graphs: impg 32933b8 (octopus07 fig3-32933b8), impg 4c9ab4f (octopus02 fig3d-4c9ab4f),
# PGGB -p 75 (a39d01a figure run). Usage: 17-site170k.sh SCRIPTDIR [THREADS]   (on octopus11). Output: $W/vcf/*.vcf, $W/site170k.tsv
set -euxo pipefail
export TZ=CET-1
S=$(readlink -f "$1"); T=${2:-16}
W=/scratch/guarracino/tmp/impg-paper/site170k
G=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin; TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
P=chrV.fa.gz.d43b9fa.11fba48.719d4a5.smooth.final
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p "$W/in" "$W/vcf"; cd "$W"
log "start 17-site170k.sh on $(hostname), vg $($G/vg version | head -1), threads $T"
[ -s in/impg32933b8.gfa ] || rsync -a octopus07:/scratch/guarracino/tmp/impg-paper/fig3-32933b8/chrV/impg.gfa in/impg32933b8.gfa
[ -s in/impg4c9ab4f.gfa ] || rsync -a octopus02:/scratch/guarracino/tmp/impg-paper/fig3d-4c9ab4f/impg.gfa in/impg4c9ab4f.gfa
[ -s in/pggb.gfa ] || rsync -a octopus07:/scratch/guarracino/tmp/impg-paper/fig3-32933b8/in/$P.gfa in/pggb.gfa
[ -s in/pggb.vcf ] || rsync -a octopus07:/scratch/guarracino/tmp/impg-paper/fig3-32933b8/in/$P.S288C.vcf in/pggb.vcf
md5sum in/*.gfa in/pggb.vcf >&2
for v in 32933b8 4c9ab4f; do
  B=/moosefs/guarracino/tools/impg-main-$v/impg
  log "impg $v: $($B --version), $(cat /moosefs/guarracino/tools/impg-main-$v/BUILD.txt)"
  $B gfa2vcf -g in/impg$v.gfa -r S288C#0#chrV -o vcf/impg$v.povu.vcf -t "$T"
  log "impg$v povu: $(grep -vc '^#' vcf/impg$v.povu.vcf) records"
done
cp in/pggb.vcf vcf/pggb.vgdeconstruct-PGGB.vcf   # vg deconstruct -P S288C -H # -e -a as run by PGGB 0.7.2
for g in impg32933b8 impg4c9ab4f pggb; do
  for m in top all; do
    o=vcf/$g.vg-$m.vcf; f=(); [ $m = all ] && f=(-a)
    $TIME -v $G/vg deconstruct -P S288C "${f[@]}" -t "$T" in/$g.gfa > "$o" 2> "$o.log"
    log "$g vg $m: $(grep -vc '^#' "$o") records, $(grep 'Maximum resident' "$o.log"), $(grep 'Elapsed' "$o.log")"
  done
done
python3 -I "$S/sitewin.py" 80768 251170 vcf/*.vcf > site170k.tsv
cat site170k.tsv >&2
log "end 17-site170k.sh"
