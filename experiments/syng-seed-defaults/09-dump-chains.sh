#!/usr/bin/env bash
# One line per chain of setting ab before end realignment (impg exp/syng-seed-defaults 3232a52 + dump-chains.patch): query, target, strand, start,
# end, distinct query syncmers, their query span and covered bp, and quantiles (0, 0.1, 0.25, 0.5, 1) of their GBWT occurrences.
# Writes $W/dump/yeast.tsv.gz and human.tsv.gz. Usage: 09-dump-chains.sh
set -euxo pipefail
source "$(dirname "$0")/config.sh"
export SYNG_DUMP_CHAINS=1; mkdir -p $W/dump/h; D=$Y/impg-seed-dump/target/release/impg; rm -f $W/dump/done
o="--syng-max-chain-gap 30000 --syng-seed-walk-anchors 3 -d 10k -o bed -t 8 -v 0"
taskset -c $CORES $D query -a $S/syng/sub48.syng --sequence-files $FA48 -b $S/regions/regions.bed $o 2>&1 > $W/dump/yeast.q.bed | grep '^CHAIN' | gzip -1 > $W/dump/yeast.tsv.gz &
p=$!
for bed in $CH/regions/bed.*.bed; do C=$(basename $bed .bed); echo ${C#bed.}; done | xargs -P 4 -I{} bash -c "set -euo pipefail; taskset -c $CORES $D query -a $GH/fair/syng/{}/panel --sequence-files $GH/partitions/{}.fa.gz $GH/graph-ref/{}.grch38.fa.gz -b $CH/regions/bed.{}.bed $o 2>&1 > $W/dump/h/{}.q.bed | grep '^CHAIN' | gzip -1 > $W/dump/h/{}.tsv.gz"
wait $p; cat $W/dump/h/*.tsv.gz > $W/dump/human.tsv.gz
log "chains: yeast $(zcat $W/dump/yeast.tsv.gz | wc -l), human $(zcat $W/dump/human.tsv.gz | wc -l)"; echo 0 > $W/dump/done
