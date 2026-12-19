#!/usr/bin/env bash
# Where the 108,235 bp LV=0 site of the impg 69a9964 chrV graph (S288C 386,530-494,764) comes from. octopus07, THREADS threads.
# (1) graphs from the kept PAF of run AB (invpr, = 69a9964, GFA md5 6086fd2f) with impg 69a9964: pggb engine (smoothed, as Fig. 3)
#     and seqwish engine (no smoothing), the seqwish engine with --repeat-max 1, and the default pipeline with --repeat-max 1; impg gfa2vcf and sitewin.py on each.
# (2) cutleak.py on every graph and on PGGB's: can a site run from 386,530 to RIGHT, RIGHT every 1 kb from 433 kb, and what leaks.
# (3) refmulti.py: nodes S288C steps more than once in 430-500 kb; vg snarls (vg 1.71.0) and snarlspan.py: the smallest snarls whose S288C span contains the SyRI inversion 397,453-432,920.
# (4) pafsite.py: reverse records of CR85, IFO1802, ZP591 in their 350-520 kb, and records over the S288C LTR windows.
# Usage: 43-site108k-graph.sh THREADS
set -euxo pipefail
T=$1; W=/scratch/guarracino/tmp/impg-paper/site108k; I=/moosefs/guarracino/tools/impg-main-69a9964/impg
F=/scratch/guarracino/tmp/impg-paper/fig3-69a9964; AB=/moosefs/guarracino/tmp/impg-paper/invpr/runs; FA=$F/in/chrV.fa.gz
export PATH=$(dirname $I):$PATH   # impg helper binaries (ALNtoPAF, FastGA)
G=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin; PY="$G/python3 -I"; X=$(dirname "$(readlink -f "$0")"); REFP=S288C#0#chrV
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p $W/graph; cd $W/graph
log "start 43: impg $I ($($I --version)), threads $T, final PAF $AB/AB/debug/final.paf ($(wc -l < $AB/AB/debug/final.paf) records)"
echo "0697a49b18a2063053b81a545f5c1651  $FA" | md5sum -c
build() {  # NAME, impg graph options
  local n=$1; shift
  [ -s $n.gfa ] || $TIME -v $I graph --sequence-files $FA -g $n.gfa --temp-dir $W/graph --deterministic -t $T "$@" > $n.graph.log 2>&1
  log "$n: $(grep -c '^S' $n.gfa) nodes, md5 $(md5sum < $n.gfa | cut -c1-8), $(grep 'Elapsed' $n.graph.log | tr -s ' ')"
  if $I gfa2vcf -g $n.gfa -r $REFP -o $n.vcf -t $T > $n.gfa2vcf.log 2>&1; then
    $PY $X/sitewin.py 386530 494764 $n.vcf > $n.sitewin.tsv; log "$n sitewin: $(tail -1 $n.sitewin.tsv)"
  else log "$n: gfa2vcf failed: $(tail -2 $n.gfa2vcf.log | tr '\n' ' ')"; fi
}
build ab_pggb -a $AB/AB/debug/final.paf --no-filter
build ab_seqwish -a $AB/AB/debug/final.paf --no-filter --gfa-engine seqwish
build ab_seqwish_rmax1 -a $AB/AB/debug/final.paf --no-filter --gfa-engine seqwish --repeat-max 1
build rmax1 --repeat-max 1
R=$(seq -s, 433000 1000 494000),494700,494760,494764
# LEFT: the first S288C base after the node that holds 386,508, the left boundary of the vg snarl in the impg graphs
for g in ab_seqwish=ab_seqwish.gfa ab_seqwish_rmax1=ab_seqwish_rmax1.gfa rmax1=rmax1.gfa fig3_69a9964=$F/chrV/impg.gfa A=$AB/A/impg.gfa main=$AB/main/impg.gfa; do
  lb=$(awk -F'\t' -v r=$REFP '$1 == "S" {l[$2] = length($3)} $1 == "P" && $2 == r {n = split($3, s, ","); o = 0; for (i = 1; i <= n; i++) {id = substr(s[i], 1, length(s[i]) - 1); if (o + 1 <= 386508 && o + l[id] >= 386508) {print o + l[id] + 1; exit} o += l[id]}}' ${g#*=})
  $PY $X/cutleak.py ${g#*=} $REFP $lb $R > cutleak.${g%%=*}.txt
  log "cutleak ${g%%=*}: $(grep '^##' cutleak.${g%%=*}.txt | sed 's/.*RIGHT \([0-9]*\) .*: /\1 /' | awk '{k = $0; sub(/^[0-9]+ /, "", k); if (k != p) printf "%s: %s; ", $1, k; p = k}')"
done
P=$(ls $F/in/*.final.gfa); $PY $X/cutleak.py $P $REFP 386135 $(seq -s, 433000 1000 456000),456380 > cutleak.pggb.txt
log "cutleak pggb: $(grep '^##' cutleak.pggb.txt | sed 's/.*RIGHT \([0-9]*\) .*: /\1 /' | awk '{k = $0; sub(/^[0-9]+ /, "", k); if (k != p) printf "%s: %s; ", $1, k; p = k}')"
for g in fig3_69a9964=$F/chrV/impg.gfa ab_seqwish=ab_seqwish.gfa ab_seqwish_rmax1=ab_seqwish_rmax1.gfa rmax1=rmax1.gfa A=$AB/A/impg.gfa main=$AB/main/impg.gfa pggb=$P; do
  n=${g%%=*}; $PY $X/refmulti.py ${g#*=} $REFP 430000 500000 > refmulti.$n.tsv; log "refmulti $n: $(head -1 refmulti.$n.tsv)"
  $G/vg snarls -t $T ${g#*=} 2> $n.snarls.log | $G/vg view -R - > $n.snarls.json
  $PY $X/snarlspan.py ${g#*=} $n.snarls.json $REFP 397453 432920 > $n.snarlspan.tsv; log "snarlspan $n: $(sed -n 2p $n.snarlspan.tsv)"
done
$PY $X/pafsite.py $AB/AB/debug/final.paf $REFP CR85,IFO1802,ZP591 350000 520000 436100-436600,449100-449600,454700-455500,493600-494000 > pafsite.AB.tsv
log "pafsite: $(grep -c '^rev' pafsite.AB.tsv) reverse records of CR85, IFO1802, ZP591; $(grep -c '^ref' pafsite.AB.tsv) records over the S288C LTR windows"
log "end 43"
