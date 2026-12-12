#!/usr/bin/env bash
# untangle -w 100 -n 0 of one Alpechin query on the SYNG index of the ctl panel, one query sequence at a time: time and memory per
# sequence, to find where the time goes. Usage: 11-untangle-perseq.sh <build name> <query, e.g. AIE-0>
set -euxo pipefail
source "$(dirname "$0")/config.sh"
U=$W/bin/$1.impg; P=$CTL/opt/panels/ctl; H=$CTL/opt/detect/hs11/untangle/ctl/w100/untangle
O=$W/untangle/perseq-$1-$2; mkdir -p $O
log "start: $U, $2, $(wc -l < $H/$2.q.txt) query sequences, $THREADS threads on cores $CORES"
while read -r q; do
  taskset -c $CORES /usr/bin/time -f "%e %M" -o $O/$q.time $U untangle -a $W/syng/ctl/ctl.syng --sequence-files $P/ctl.fa \
    -q $q -R $H/$2.r.txt -w 100 -n 0 -t $THREADS --syng-max-chain-gap $GAP > $O/$q.bedpe 2> $O/$q.log
  printf "%s\t%s\t%s\t%s\n" $q $(grep -P "^\Q$q\E\t" $P/ctl.fa.fai | cut -f2) $(cat $O/$q.time) >> $O/perseq.tsv
  log "$q: $(tail -n 1 $O/perseq.tsv)"
done < $H/$2.q.txt
sort -k3,3nr $O/perseq.tsv >&2
log end
