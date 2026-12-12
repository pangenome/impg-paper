#!/usr/bin/env bash
# After round3.sh: (1) the revised psort binary on wfmash.none at -t 32 twice and -t 8 (md5s), (2) separate files + lace again for wfmash.none, tree and syng
# (rerun.sh lost wfmash.none and tree to a pgrep race in the harness, syng to a sweepga binary cache rebuilt meanwhile), (3) single-file pipeline of main (ppipe tree, same partition and sort code as main ef20c43) on the 4 other sets, 4 at once.
set -euxo pipefail
S=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/partfix; cd $S
until [ -e logs/round3.done ]; do sleep 60; done
echo "$(date -Is) round3b start"
./ppipe.sh psort wfmash.none.paf 32 v2
./ppipe.sh psort wfmash.none.paf 32 v2rep2
./ppipe.sh psort wfmash.none.paf 8 v2t8
./rerun2.sh $S/target-pcount/release/impg $S/after-pcount-redo wfmash.none.paf wfmash.tree_5_2_0.05.paf syng
pids=()
for l in fastga.none.paf wfmash.giant_0.99.paf wfmash.tree_5_2_0.05.paf syng; do ./ppipe.sh ppipe $l 32 > logs/ppipe.main.$l.log 2>&1 & pids+=($!); done
rc=0; for p in "${pids[@]}"; do wait $p || rc=1; done
echo "$(date -Is) round3b end rc $rc"
touch logs/round3b.done
