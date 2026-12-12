#!/usr/bin/env bash
# Why 32 threads take 64 GB RSS with impg#417: Hogwild SGD (no --deterministic), and deterministic with glibc arenas capped at 8.
set -euxo pipefail
S=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/partfix; cd $S
NODET=" " ./ppipe.sh psortdet wfmash.none.paf 32 t32hog
MALLOC_ARENA_MAX=8 ./ppipe.sh psortdet wfmash.none.paf 32 t32arena8
echo "$(date -Is) rssdiag end"; touch logs/rssdiag.done
