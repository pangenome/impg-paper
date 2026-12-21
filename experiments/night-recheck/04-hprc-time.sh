#!/usr/bin/env bash
# octopus05: HPRC r2 query times on a node with no other job, before (9d150ec) and after (TPA record positions), every region of the list.
# The runs on octopus09 shared the node with other jobs after 21:07 CET. Usage: 04-hprc-time.sh
set -euxo pipefail
source $(dirname $0)/config.sh
S=/scratch/guarracino/tmp/impg-paper/hprc-index; mkdir -p $S/tpaoff
rsync -aL octopus09:$S/tpa octopus09:$S/lists $S/
rsync -a octopus09:$S/tpaoff/lists octopus09:$S/tpaoff/scripts octopus09:$S/tpaoff/idx $S/tpaoff/
mkdir -p $S/idx $S/tpaoff/tpa; ln -sfn $S/tpaoff/idx/before.t48.impg $S/idx/tpa.t48.impg
while read f; do ln -sfn $f $S/tpaoff/tpa/; done < $S/lists/tpa.txt
(while [ ! -e $S/tpaoff/load.stop ]; do echo -e "$(date '+%F %T %Z')\t$(cut -d' ' -f1-3 /proc/loadavg)"; sleep 30; done > $N/hprc.load.tsv) &
for z in 10000 100000 1000000; do for m in before.approx after.approx after.exact; do bash $S/tpaoff/scripts/05-query.sh $m $z; mkdir -p $N/hprc; cp $S/tpaoff/tables/query.*.tsv $N/hprc/; done; done
bash $S/tpaoff/scripts/05-query.sh after.approx 10000000; cp $S/tpaoff/tables/query.*.tsv $N/hprc/
touch $S/tpaoff/load.stop $N/04.done; log done
