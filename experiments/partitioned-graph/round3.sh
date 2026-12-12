#!/usr/bin/env bash
# Round 3 runs, one after the other on cores 0-31: partition counts (pcount), single-file pipeline timing and md5s (psort), separate files + lace (pcount).
set -euxo pipefail
S=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/partfix; cd $S
echo "$(date -Is) round3 start"
./bedcount.sh $S/target-pcount/release/impg $S/bedcount-pcount
./ppipe.sh psort wfmash.none.paf 32
./ppipe.sh psort wfmash.none.paf 32 rep2
./ppipe.sh psort wfmash.none.paf 8 t8
./rerun.sh $S/target-pcount/release/impg $S/after-pcount
for l in fastga.none.paf wfmash.giant_0.99.paf wfmash.tree_5_2_0.05.paf syng; do ./ppipe.sh psort $l 32; done
./ppipe.sh psort wfmash.none.paf 1 t1
echo "$(date -Is) round3 end"
touch $S/logs/round3.done
