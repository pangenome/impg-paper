#!/usr/bin/env bash
# Homologs SYNG reports, against the FastGA PAF, on the 20 regions of experiments/refine-syng (impg query -d 100), and the costs of
# the downstream commands: similarity of ASP3 and LEU2, depth and untangle -w auto of S288C#0#chrIII. Same options as 05, 07, 12.
# Usage: 15-homologs.sh <build name>   (writes $W/homologs/<build>)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
U=$W/bin/$1.impg; O=$W/homologs/$1; mkdir -p $O
BED=$B/ci-tmp/refine-syng/out/regions.bed
log "start: $U ($($U --version)), $THREADS threads on cores $CORES"
SY=(-a $SYNG --syng-max-chain-gap $GAP --sequence-files $SFA); PA=(-a $PAF -i $PAF.impg --sequence-files $SFA --subset-sequence-list $CER)
[ -s $O/regions.tsv ] || while read -r c s e n; do
  $U query "${SY[@]}" -r $c:$s-$e -d 100 -o bed -t $THREADS > $O/$n.syng.bed 2> $O/$n.syng.qlog
  $U query "${PA[@]}" -r $c:$s-$e -d 100 -o bed -t $THREADS > $O/$n.paf.bed 2> $O/$n.paf.qlog
done < $BED
[ -s $O/regions.tsv ] || /usr/bin/python3 -I $W/scripts/15-overlap.py $BED $O > $O/regions.tsv
cat $O/regions.tsv >&2
t() { # name, then the command (stdout to $O/<name>.out); appends name, wall s, peak RSS kB
  local n=$1; shift
  taskset -c $CORES /usr/bin/time -f "%e %M" -o $O/$n.time "$@" > $O/$n.out 2> $O/$n.log
  printf "%s\t%s\t%s\n" $n $(cat $O/$n.time) >> $O/costs.tsv; log "$n: $(cat $O/$n.time) (s, kB)"
}
: > $O/costs.tsv
for r in ASP3 LEU2; do
  read -r c s e n < <(awk -v r=$r '$4==r' $BED)
  t sim.$r $U similarity "${SY[@]}" --subset-sequence-list $CER -r $c:$s-$e --gfa-engine poa -d 100 -t $THREADS
  log "sim.$r: $(($(wc -l < $O/sim.$r.out) - 1)) pairs"
done
printf "S288C#0#chrIII\t0\t341580\n" > $O/chrIII.bed
cut -d'#' -f1 $CER | sort -u | paste -sd, > $O/samples.txt
for i in syng paf; do
  A=("${SY[@]}"); [ $i = paf ] && A=(-a $PAF -i $PAF.impg --sequence-files $SFA)
  t depth.chrIII.$i $U depth "${A[@]}" -b $O/chrIII.bed --samples $(cat $O/samples.txt) -O $O/depth.chrIII.$i -t $THREADS
done
/usr/bin/python3 -I $W/scripts/05-depth-compare.py $O/chrIII.bed $O/depth.chrIII.syng.depth.tsv $O/depth.chrIII.paf.depth.tsv > $O/depth.chrIII.compare.tsv 2> $O/depth.chrIII.compare.log
log "depth chrIII: $(head -1 $O/depth.chrIII.compare.tsv)"
grep -v '^S288C#' $CER > $O/r.txt
t auto.chrIII $U untangle "${SY[@]}" -q S288C#0#chrIII -R $O/r.txt -w auto -m 1k -n 5 -t $THREADS
log "auto chrIII: $(grep -vc '^#' $O/auto.chrIII.out) rows"
log end
