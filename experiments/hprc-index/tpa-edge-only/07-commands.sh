#!/usr/bin/env bash
# octopus10: every impg command that projects alignments, yeast12 TPA and .1aln: full CIGAR (impg-tpaoff) against border-only (BUILD, default impg-tpaedge).
# After 06-yeast12.sh (inputs and indexes in tpaedge-y12). Usage: 07-commands.sh [BUILD]
set -euo pipefail
N=${1:-tpaedge}; W=/scratch/guarracino/tmp/impg-paper/tpaedge-y12; cd $W; mkdir -p cmd tmp; export TMPDIR=$W/tmp; S=in/yeast12.fa
grep S288C in/y12.candidates.bed | head -3 > in/y12.c3.bed; wc -l < in/y12.c3.bed
one() { local a=$1 b=$2 X=/moosefs/guarracino/tools/impg-$2/impg n=$3 i; shift 3; i="-a in/$a -i tpaoff.$a.impg -t 2 -v 0"
  local s=$(date +%s.%N) rc=0; $X $1 $i "${@:2}" > cmd/$a.$n.$b.out 2> cmd/$a.$n.$b.err || rc=$?
  echo -e "$a\t$n\t$b\t$rc\t$(wc -l < cmd/$a.$n.$b.out)\t$(md5sum < cmd/$a.$n.$b.out | cut -c1-32)\t$(echo "$(date +%s.%N) - $s" | bc)"; }
for a in y12.fastga.tpa y12.wfmash.tpa y12.fastga.1aln y12.wfmash.1aln; do for b in tpaoff $N; do (
  B="-b in/y12.c3.bed --sequence-files $S"
  one $a $b query.gfa query -r $(head -1 in/y12.c3.bed | awk '{print $1":"$2"-"$3}') --sequence-files $S -d 10k -o gfa --deterministic --force-large-region
  one $a $b query.fasta query $B -d 10k -o fasta
  one $a $b query.maf query -b in/y12.c3.bed --sequence-files $S -d 10k -o maf --force-large-region
  one $a $b query.dfs query $B --no-merge -x --transitive-dfs -o bed
  one $a $b similarity similarity $B -d 10k --gfa-engine poa --delim '#' --delim-pos 2 --force-large-region
  one $a $b refine.x refine $B -d 10k -x
  one $a $b refine.id90 refine $B -d 10k --min-result-identity 0.9
  one $a $b untangle untangle --sequence-files $S -w auto -q S288C#0#chrI
  one $a $b depth depth -r S288C#0#chrV:100000-300000 --sequence-files $S
  one $a $b depth.bfs depth --use-BFS -r S288C#0#chrV:100000-300000 --sequence-files $S
  one $a $b stats stats ) > cmd/$a.$b.tsv & done; done; wait
for a in y12.fastga.tpa y12.wfmash.tpa y12.fastga.1aln y12.wfmash.1aln; do paste cmd/$a.tpaoff.tsv cmd/$a.$N.tsv; done | awk -F'\t' '{printf "%s\t%s\texit %s %s\trows %s\t%s\t%.2f\t%.2f\n",$1,$2,$4,$11,$5,($6==$13?"same":"DIFF"),$7,$14}' | tee cmd/summary.$N.tsv
tail -qn 1 cmd/*.err | sort | uniq -c | sort -rn | head -12 | cut -c1-250
