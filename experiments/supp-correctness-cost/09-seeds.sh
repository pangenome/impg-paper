#!/usr/bin/env bash
# Why FastGA has no alignment on some homologs: the limit on its seeds. impg align runs FastGA -H -f2, which keeps a seed (the longest start of a 40-mer that the haplotype also holds) only when it occurs fewer than 2 times in the haplotype and at most 2 x 48 times in all 48.
# Here the same FastGA aligns S288C to the 48 haplotypes with -f2 (control), -f10 and -f50, without filter, and impg gives the single alignments in the 7,191 regions, which 10-filter.py reads.
# Usage: 09-seeds.sh THREADS   (lambda01, writes $W/seeds/fN.paf and $W/pieces/seeds.fN.bedpe)
set -euxo pipefail
source "$(dirname "$0")/config.sh"; source $Y/ci-tmp/env.sh; export PATH=$SRC/target/release:$PATH LD_LIBRARY_PATH=$SRC/target/release:$DEPS/lib
O=$W/seeds; mkdir -p $O/tmp; cd $O; echo running > done; trap 'echo $? > $O/done' EXIT; N="taskset -c $CORES nice -n 10"
ln -sf "$S/hap/S288C#0.fa" S288C.fa; ln -sf $FA all.fa; log "start, $(command -v FastGA)"
$N FAtoGDB all.fa; $N GIXmake -T$1 -Ptmp all; log "index of the 48 haplotypes done"
for f in 2 10 50; do
  $N FastGA -pafx -Ptmp -T$1 -H -f$f S288C.fa all > f$f.paf 2> f$f.log; log "-f$f: $(wc -l < f$f.paf) alignments"
  $N $IMPG index -a f$f.paf -i f$f.impg -f -t $1 -v 1 2> f$f.index.log
  $N $IMPG query -a f$f.paf -i f$f.impg -b $S/regions/regions.bed --no-merge -o bedpe -t $1 -v 1 > $W/pieces/seeds.f$f.bedpe 2> f$f.pieces.log; log "-f$f: $(wc -l < $W/pieces/seeds.f$f.bedpe) single alignments in the regions"
done
