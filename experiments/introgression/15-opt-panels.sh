#!/bin/bash
# Panels for the caller optimization (README "Optimizing the caller"): FASTA, species, all-pairs FastGA PAF and impg index.
#   ctl: the 21 haplotypes of ctl.haplotypes.txt (08/09, reused as is)
#   ais: ctl + AIS#1 + AIS#2 (AIS positive control, holdout)
#   end: ctl + CIH#1 + ABA#0 (the three yeast12 end calls, holdout)
#   y12: yeast12 as is (input/yeast12.fa, align/yeast12/fastga/none/paf, analysis/yeast12/index/fastga.none.paf.impg)
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
O=$W/opt/panels
mkdir -p $O
log "start: panels in $O"
declare -A EXTRA=([ais]="AIS#1 AIS#2" [end]="CIH#1 ABA#0")
for p in ais end; do
  D=$O/$p; mkdir -p $D
  { cat $S/ctl.haplotypes.txt; tr ' ' '\n' <<< "${EXTRA[$p]}"; } > $D/haplotypes.txt
  awk 'NR==FNR{k[$1]=1; next} {split($1,a,"#"); if ((a[1]"#"a[2]) in k) print $1}' $D/haplotypes.txt $FA_ALL.fai > $D/contigs.txt
  samtools faidx $FA_ALL -r $D/contigs.txt > $D/$p.fa
  samtools faidx $D/$p.fa
  awk 'NR==FNR{k[$1]=1; next} ($1 in k)' $D/haplotypes.txt $SP_ALL > $D/$p.species.tsv
  log "$p: $(wc -l < $D/haplotypes.txt) haplotypes, $(wc -l < $D/$p.species.tsv) with a species, $(wc -l < $D/$p.fa.fai) contigs, $(awk '{s+=$2} END{print s}' $D/$p.fa.fai) bp"
  [ "$(wc -l < $D/haplotypes.txt)" = "$(wc -l < $D/$p.species.tsv)" ]
  /usr/bin/time -v -o $D/align.time $IMPG align --sequence-files $D/$p.fa --format paf --aligner fastga --sparsify none -o $D/aln --temp-dir $TMPDIR -t $T -v 2 > $D/align.log 2>&1
  grep -E 'Elapsed|Maximum resident|Exit status' $D/align.time >&2
  /usr/bin/time -v -o $D/index.time $IMPG index -a $D/aln/alignments.paf -i $D/$p.impg -t $T > $D/index.log 2>&1
  log "$p: PAF $(wc -l < $D/aln/alignments.paf) records"
done
mkdir -p $O/ctl $O/y12
ln -sf $W/input/ctl.fa $O/ctl/ctl.fa; ln -sf $W/input/ctl.fa.fai $O/ctl/ctl.fa.fai; ln -sf $W/input/ctl.species.tsv $O/ctl/ctl.species.tsv
mkdir -p $O/ctl/aln; ln -sf $W/align/aln/alignments.paf $O/ctl/aln/alignments.paf; ln -sf $W/align/ctl.impg $O/ctl/ctl.impg
ln -sf $Y12FA $O/y12/y12.fa; ln -sf $Y12FA.fai $O/y12/y12.fa.fai; ln -sf $ROOT/input/yeast12.species.tsv $O/y12/y12.species.tsv
mkdir -p $O/y12/aln; ln -sf $ROOT/align/yeast12/fastga/none/paf/aln/alignments.paf $O/y12/aln/alignments.paf; ln -sf $ROOT/analysis/yeast12/index/fastga.none.paf.impg $O/y12/y12.impg
log "end"
