#!/usr/bin/env bash
# Root strand fix on the 5 yeast12 sets: synthetic callers, separate files + lace, single file, and single file
# without the forward-strand conversion of #407 (strandnofwd), which on main gave 222/227 SYNG paths.
set -euxo pipefail
S=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/partfix; cd $S
until [ -e logs/build.strandnofwd.done ]; do sleep 30; done
echo "$(date -Is) strand-yeast start"
taskset -c 0-31 ./strand-paths/repro.sh $S/target-strand/release/impg $S/strand-fix > logs/strand-fix.log 2>&1
taskset -c 0-31 ./strand-paths/repro.sh $S/target-strandnofwd/release/impg $S/strand-fixnofwd > logs/strand-fixnofwd.log 2>&1
for l in syng fastga.none.paf wfmash.giant_0.99.paf wfmash.tree_5_2_0.05.paf wfmash.none.paf; do ./ppipe.sh strandnofwd $l 32; done
for l in syng fastga.none.paf wfmash.giant_0.99.paf wfmash.tree_5_2_0.05.paf wfmash.none.paf; do ./ppipe.sh strand $l 32; done
./rerun2.sh $S/target-strand/release/impg $S/strand-separate
echo "$(date -Is) strand-yeast end"
touch logs/strand-yeast.done
