#!/usr/bin/env bash
# chrV check of W/bin-C on a tux host: impg query -o gfa --gfa-engine pggb on ABA#0#chrV with --deterministic at 1, 8, 32 threads (cores CORES).
# Expected md5 6389993b3b34 at every thread count. Usage: chrvc.sh C CORES
set -euxo pipefail
source /scratch/guarracino/tmp/impg-paper/part432/scripts/env.sh
C=$1; CORES=$2; D=$W/data; O=$W/chrv/$C; rm -rf $O; mkdir -p $O; cd $O
for t in 1 8 32; do
  log "chrv $C t$t start"
  /usr/bin/time -f '%e %M' -o t$t.time taskset -c $CORES $W/bin-$C/bin/impg query -a $D/alignments.paf -i $D/alignments.paf.impg --sequence-files $D/yeast12.fa \
    -r 'ABA#0#chrV:0-576826' -d 0 -o gfa --gfa-engine pggb --deterministic -t $t > t$t.gfa 2> t$t.log
  echo "CHRV $C t$t wall_s,rss_kib $(cat t$t.time) md5 $(md5sum < t$t.gfa | cut -c1-12) paths $(grep -c '^P' t$t.gfa)"
done
touch $W/done/chrv.$C.ok
