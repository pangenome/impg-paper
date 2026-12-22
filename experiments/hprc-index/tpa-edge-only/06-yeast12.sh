#!/usr/bin/env bash
# octopus: yeast12, TPA and .1aln of FastGA and wfmash: every output of the full-CIGAR build (impg-tpaoff) against the border-only build (BUILD, default impg-tpaedge).
# Outputs that need no CIGAR (bed, transitive bed, partition, refine) and that do (paf, bedpe, identity filter). Usage: 06-yeast12.sh [BUILD]
set -euo pipefail
N=${1:-tpaedge}
T=/moosefs/guarracino/tmp/impg-paper; W=/scratch/guarracino/tmp/impg-paper/tpaedge-y12; I=$T/night-recheck/input; mkdir -p $W/in; cd $W
export TMPDIR=$W/tmp; mkdir -p $TMPDIR
cp -u $I/yeast12.fa $I/yeast12.fa.fai $I/y12.fastga.tpa $I/y12.wfmash.tpa $I/y12.tiles.bed $I/y12.candidates.bed $T/hprc-index/y12-1aln/*.1aln in/
run() { # BUILD ALN
  local b=$1 a=$2 X=/moosefs/guarracino/tools/impg-$1/impg o=$W/$1.$2; rm -rf $o; mkdir -p $o/part
  local c="-a in/$a -i $o.impg --sequence-files in/yeast12.fa -t 4 -v 0"
  $X index -a in/$a -i $o.impg -t 4 -v 0 > $o/index.log 2>&1
  t() { local n=$1 s=$(date +%s.%N); shift; "$@" > $o/$n.out 2> $o/$n.err || { echo "FAIL $b $a $n: $(tail -1 $o/$n.err)"; return 1; }; echo -e "$b\t$a\t$n\t$(echo "$(date +%s.%N) - $s" | bc)" >> $W/$b.$a.time; }
  : > $W/$b.$a.time
  t bed $X query $c -b in/y12.tiles.bed --no-merge -o bed
  t bed.x $X query $c -b in/y12.tiles.bed --no-merge -x -o bed
  t bed.x.d10k $X query $c -b in/y12.tiles.bed -d 10k -x -o bed
  t bed.id90 $X query $c -b in/y12.tiles.bed --no-merge --min-result-identity 0.9 -o bed
  t bedpe $X query $c -b in/y12.tiles.bed --no-merge -o bedpe
  t paf $X query $c -b in/y12.tiles.bed --no-merge -o paf
  t refine $X refine $c -b in/y12.candidates.bed -d 10k
  t partition $X partition $c -w 100k -d 10k -o bed --output-folder $o/part
  (cd $o; for f in *.out part/*; do echo -e "$a\t$f\t$(wc -l < $f)\t$(md5sum < $f | cut -c1-32)"; done) > $W/$b.$a.md5
}
for a in y12.fastga.tpa y12.wfmash.tpa y12.fastga.1aln y12.wfmash.1aln; do for b in tpaoff $N; do run $b $a & done; done; wait
for f in tpaoff.*.md5; do paste $f ${f/tpaoff/$N} | awk -F'\t' '{print $1"\t"$2"\t"$3"\t"($4==$8 && $2==$6 ? "same" : "DIFF")}'; done | awk -F'\t' '{k=$2~/^part/?"partition files":$2; if(k ~ /partition.out/) next; n[$1"\t"k]++; s[$1"\t"k]+=$4=="same"; r[$1"\t"k]+=$3} END{for(k in n) print k"\t"r[k]"\t"s[k]"/"n[k]}' | sort
paste <(cat tpaoff.*.time) <(cat $N.*.time) | awk -F'\t' '{printf "%s\t%s\t%.2f\t%.2f\n",$2,$3,$4,$8}'
