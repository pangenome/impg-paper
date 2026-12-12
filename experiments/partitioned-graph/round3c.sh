#!/usr/bin/env bash
# After the separate-files redo of round3b: revised psort binary, single-file pipeline on all 5 sets (wfmash.none again as rep 3).
# Runs beside the 4 main single-file runs of round3b, so its wall times are contended.
set -euxo pipefail
S=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/partfix; cd $S

echo "$(date -Is) round3c start"

for l in wfmash.giant_0.99.paf wfmash.tree_5_2_0.05.paf syng; do ./ppipe.sh psort $l 32 v2; done
echo "$(date -Is) round3c end"
touch logs/round3c.done
