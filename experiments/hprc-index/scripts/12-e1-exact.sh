#!/usr/bin/env bash
# E1 (untimed): exact TPA queries (sequences from FASTA) for the 400 regions, 16 at once, one thread each, same options as 05-query.sh impg.tpa.
# Output out/impg.tpa.e1/<id>.bed, exit codes in tables/e1.impg.tpa.exit.tsv
set -euxo pipefail
source $(dirname $0)/config.sh
mkdir -p $R/out/impg.tpa.e1; export R IMPG
log "start E1 exact queries on $(hostname)"
tail -n +2 $R/lists/regions.tsv | cut -f1,3-5 | xargs -P 16 -L 1 bash -c 'id=$0; reg=$1:$2-$3; set +e
  $IMPG query -i $R/idx/tpa.t48.impg --alignment-list $R/lists/tpa.txt --sequence-list $R/lists/fa.txt -r $reg -o bed -d 10000 -t 1 -v 0 > $R/out/impg.tpa.e1/$id.bed 2> $R/out/impg.tpa.e1/$id.err
  ec=$?; echo -e "$id\t$reg\t$ec\t$(wc -l < $R/out/impg.tpa.e1/$id.bed)"; [ $ec -eq 0 ] || echo "FAILED $id $reg" >&2' > $R/tables/e1.impg.tpa.exit.tsv
n=$(wc -l < $R/tables/e1.impg.tpa.exit.tsv); f=$(awk -F'\t' '$3!=0' $R/tables/e1.impg.tpa.exit.tsv | wc -l)
log "end E1 exact queries: $n regions, $f failed"; [ $n -eq 400 ] && [ $f -eq 0 ]
