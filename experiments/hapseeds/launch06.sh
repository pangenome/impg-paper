#!/usr/bin/env bash
# Launcher (impg #417 merge): 12-rerun-yeast12.sh build 06 with MALLOC_ARENA_MAX=8 (#417 at -t 32 without it: 65-69 GB),
# then 13-sharing.sh (06graph from yeast12nd) and one md5 check of the chrV impg graph without MALLOC_ARENA_MAX, in parallel.
set -euxo pipefail
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/hapseeds; SHA=34be92a6008071db0c1057fd4a824b5016f11ac4; S7=${SHA:0:7}
R=/mnt/nvme3n1/guarracino/impg-paper/yeast235; C=$R/analysis/yeast12nd/graph/chrV; I=$W/rerun12/impg-$S7/target/release/impg
export MALLOC_ARENA_MAX=8
echo "[$(date -Is)] launch06: impg $SHA, MALLOC_ARENA_MAX=$MALLOC_ARENA_MAX"
# RESUME=1 skips build and 06 (already run); 06 exit 1 from chrV gfa2vcf alone (povu mixed sites, pangenome/povu#36) does
# not stop the sharing and md5 checks, which read the chrV graph and not its VCF
if [ "${RESUME:-0}" = 0 ]; then
  bash $W/scripts/12-rerun-yeast12.sh $SHA build 06 > $W/logs/06-a.log 2>&1 && rc=0 || rc=$?; echo $rc > $W/logs/06-a.exit
fi
[ "${RESUME:-0}" = 1 ] || echo "MALLOC_ARENA_MAX=$MALLOC_ARENA_MAX" >> $R/analysis/yeast12nd/impg_commit.$S7.txt
[ "$(cat $W/logs/06-a.exit)" = 0 ] || [ "$(grep -c "^\[.*\] end 06-graph: 1 input sets failed: chrV.gfa2vcf$" $W/logs/06-a.log)" = 1 ]
(bash $W/scripts/13-sharing.sh $SHA $W/rerun12-gs-src > $W/logs/06-sharing.log 2>&1 && rc=0 || rc=$?; echo $rc > $W/logs/06-sharing.exit) &
M=$W/rerun12/md5-arena; rm -rf $M; mkdir -p $M
( source $R/ci-tmp/env.sh; unset MALLOC_ARENA_MAX; echo "[$(date -Is)] chrV impg graph, MALLOC_ARENA_MAX=${MALLOC_ARENA_MAX:-unset}"
  /usr/bin/time -v $I graph --sequence-files $C/chrV.fa.gz -g $M/impg.gfa --temp-dir $M --deterministic -t 32 > $M/graph.log 2>&1
  echo "[$(date -Is)] md5 with MALLOC_ARENA_MAX=8: $(md5sum < $C/impg.gfa); unset: $(md5sum < $M/impg.gfa); $(grep 'Maximum resident' $M/graph.log)" ) > $W/logs/06-md5.log 2>&1 && rc=0 || rc=$?; echo $rc > $W/logs/06-md5.exit
wait
