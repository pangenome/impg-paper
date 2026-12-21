#!/usr/bin/env bash
# Copy truth for 5 multi-copy regions (AMY1A, SMN1, RHD, CYP2D6, LPA_KIV2; not NBPF10 and the whole LPA gene: their base-level
# alignment took 1,000 s for 23 of 526 chr1 contigs), independent of impg: minimap2 2.26 -x asm20 -c --eqx with the GRCh38 region
# sequences as target and every contig of the chromosome partition (77 haplotypes) as query, so each copy on a contig is its own hit.
# The contigs of each chromosome go to 8 minimap2 jobs (round robin over the .fai, 2 threads each): a whole-partition run kept
# 3 of 8 threads busy (one thread per chromosome-scale contig) and had mapped 5.8 of 19.3 Gbp of chr1 after 37 minutes.
# Writes $W/copies/CHR.paf (05-eval.py counts the copies).
set -euxo pipefail
source "$(dirname "$0")/config.sh"
MM2=/home/guarracino/miniconda3/envs/herro/bin/minimap2
mkdir -p $W/copies; cd $W/copies; : > time.tsv; pids=""
COPY='mc_AMY1A|mc_SMN1|mc_RHD|mc_CYP2D6|mc_LPA_KIV2'
for C in $(awk -F'\t' -v r="_($COPY)$" '$1 ~ r {print $2}' $W/regions/regions.tsv | sort -u); do
  awk -F'\t' -v c=$C -v r="_($COPY)$" '$1 ~ r && $2 == c {print "grch38#1#" c ":" $3 + 1 "-" $4}' $W/regions/regions.tsv | xargs samtools faidx $GREF/$C.grch38.fa.gz > $C.genes.fa
  log "start $C: $(grep -c '>' $C.genes.fa) regions vs $(wc -l < $PART/$C.fa.gz.fai) contigs of $PART/$C.fa.gz in 8 jobs"
  for i in 0 1 2 3 4 5 6 7; do
    awk -v i=$i '(NR - 1) % 8 == i {print $1}' $PART/$C.fa.gz.fai > $C.$i.list
    ( samtools faidx -r $C.$i.list $PART/$C.fa.gz | /usr/bin/time -f "$C.$i\t%e\t%U\t%M" -a -o time.tsv taskset -c $CORES $MM2 -x asm20 -c --eqx -t 2 $C.genes.fa - > $C.$i.paf 2> $C.$i.mm2.err ) & pids="$pids $!"
  done
done
for p in $pids; do wait $p; done   # stops on the first failed job
for C in $(ls *.0.paf | cut -d. -f1); do cat $C.[0-7].paf > $C.paf; log "end $C: $(wc -l < $C.paf) hits"; done
