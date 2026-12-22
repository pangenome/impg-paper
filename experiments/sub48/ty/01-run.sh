#!/usr/bin/env bash
# octopus05: Ty copies between chromosomes on sub48. The 128 S288C#0 tiles of 100 kb projected (impg query -d 0, no -x) through FastGA (impg default, 9d150ec PAF), wfmash all pairs and the SYNG index
# (impg e6a5f90 defaults, chain gap 30 kb as yeast235/05-region.sh), rows classified by R64 Ty/LTR copies (scripts of experiments/sweepga-filter).
set -euxo pipefail
W=/scratch/guarracino/tmp/impg-paper/ty48; M=/moosefs/guarracino/tmp/impg-paper; export I=/moosefs/guarracino/tools/impg-main-e6a5f90/impg W
T=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin; S=$M/ty48/scripts; mkdir -p $W/proj; cd $W
log() { echo "[$(date '+%F %T %Z')] $*"; }
cp $M/sub48-y3/input/sub48.fa* .; cp $M/quickcheck/ref/sgd/saccharomyces_cerevisiae.gff.gz .
( zcat saccharomyces_cerevisiae.gff.gz | sed '1,/^##FASTA/d' > r64.genome.fa; $T/samtools faidx sub48.fa $(grep -o '^S288C#0#[^[:space:]]*' sub48.fa.fai) > s288c.fa
$T/minimap2 -c -x asm5 -t 8 r64.genome.fa s288c.fa > s288c0_vs_r64.paf 2> lift.err ) & L=$!
( python3 -I $S/features.py saccharomyces_cerevisiae.gff.gz r64.fa r64.bed
$T/minimap2 -c -x asm20 -k 13 -w 5 -m 20 -s 30 -N 5000 -p 0.01 -f 20000 --secondary=yes -t 20 sub48.fa r64.fa > r64_vs_sub48.paf 2> mm2.err
python3 -I $S/annotate.py r64_vs_sub48.paf 0.5 0.8 repeats.bed; log "annotation done: $(wc -l < repeats.bed) copies" ) &
A=$!
awk -F'\t' 'index($1, "S288C#0#") == 1 && $1 !~ /#chrMT$/ { for (s = 0; s < $2; s += 100000) { e = s + 100000 < $2 ? s + 100000 : $2; print $1 ":" s "-" e "\t" $1 "\t" s "\t" e "\ttile" } }' sub48.fa.fai > windows.tsv
( $I index -a $M/ty48/fastga.paf -i fastga.impg -t 10 2> index.fastga.err ) & B=$!
( $I index -a $M/sub48-y3/none/aln/alignments.paf -i wfmash.impg -t 10 2> index.wfmash.err ) & C=$!
( $I syng -f sub48.fa -o sub48.syng -t 8 2> syng.err ) & D=$!
wait $L; wait $A; wait $B; wait $C; wait $D; log "indexes done"
proj() { local m=$1; shift; mkdir -p proj/$m; export M_=$m ARGS="$*"
  awk '{print NR-1 "\t" $1}' windows.tsv | xargs -P 40 -L1 bash -c '$I query $ARGS -r "$1" -d 0 -o bed -t 1 --sequence-files sub48.fa > proj/$M_/$0.bed 2> proj/$M_/$0.err || { echo "failed $M_ $0"; exit 255; }'
  python3 -I $S/classify_rows.py windows.tsv repeats.bed saccharomyces_cerevisiae.gff.gz s288c0_vs_r64.paf proj/$m $m rows.$m.tsv; log "$m done"; }
proj fastga -a $M/ty48/fastga.paf -i fastga.impg; proj wfmash -a $M/sub48-y3/none/aln/alignments.paf -i wfmash.impg; proj syng -a sub48.syng --syng-max-chain-gap 30000
printf 'method\tkind\tcontent\trows\tMb\tty_Mb\n' > summary.tsv
for m in fastga wfmash syng; do awk -F'\t' -v m=$m 'NR>1{for(i=1;i<=2;i++){k=$8 "\t" (i==1?$10:"all"); n[k]++; b[k]+=$7; t[k]+=$11}} END{for(k in n) printf "%s\t%s\t%d\t%.2f\t%.2f\n", m, k, n[k], b[k]/1e6, t[k]/1e6}' rows.$m.tsv | sort; done >> summary.tsv
cat summary.tsv
python3 -I $S/overlap.py rows.syng.tsv overlap FastGA=rows.fastga.tsv wfmash=rows.wfmash.tsv > overlap.txt; cat overlap.txt
log done; echo ok > run.done
