#!/usr/bin/env bash
# yeast-contigs.sh V D : impg genotype of the 12 read sets of Fig. 4a,b with contigs/bin/V, -d D, then genotype_score.py on all windows and, with 25k, on the 406 regions of COSIGT
set -euo pipefail
V=$1 D=$2; Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235; W=$Y/ci-tmp/fig4-d25k; O=$Y/ci-tmp/contigs/yeast/$V.$D; mkdir -p $O/cut; exec > $O/run.log 2>&1; trap 'echo $? > '$O/done EXIT
set -x; date; export I=$Y/ci-tmp/contigs/bin/$V/impg P=$Y/analysis/yeast12/genotype-22ea631/syng/yeast12-cer.syng W O D; md5sum $I; I0=$Y/impg-d98a430/target/release/impg; G=$Y/analysis/yeast12nd/genotype; RUN="taskset -c 64-127,192-255 nice -n 10"
S="sim.2 sim.5 sim.10 sim.30 sra.AIS sra.CIH sra.CIH.sub ctl.CIH-ScRAP pos.AIS.10 pos.AIS.30 pos.S288C.10 pos.S288C.30"
printf '%s\n' $S | $RUN xargs -P 12 -I{} bash -euc '"$I" genotype -a "$P" -p "$W/map/{}.pack" --gaf "$W/map/{}.gaf" --partitions "$W/regions/partitions.ref-first.bed" -d $D --ploidy 2 --stitch beam --switch-penalty 20 --emit-mosaic "$O/{}.mosaic.tsv" -t 4 -O "$O/{}.calls.tsv" > "$O/{}.genotype.log" 2>&1'
spec() { for s in $S; do case $s in sim.*) t="BBF#1,BBF#2";; *AIS*) t="AIS#1,AIS#2";; *CIH*) t="CIH#1,CIH#2";; *) t="S288C#0,S288C#0";; esac; printf '%s ' "$s=$1/$s.mosaic.tsv=$t"; done; }
score() { $RUN python3 -I $W/scripts/yeast235/genotype_score.py $I0 $G/eval/aln/alignments.paf $G/eval/eval.impg $G/eval.fa $G/panel.haplotypes.txt $2 "$(spec $1)" > $2.log 2>&1; }
score $O $O/score & 
if [ $D = 25k ]; then
  for s in $S; do for t in mosaic calls; do awk -F'\t' 'NR == FNR {k["S288C#0#" $1 FS $2 FS $3]; next} !/^#/ && ($3 FS $4 FS $5) in k' $W/cosigt/regions.bed $O/$s.$t.tsv > $O/cut/$s.$t.tsv; done; done
  score $O/cut $O/score-cosigt
fi
wait; date
