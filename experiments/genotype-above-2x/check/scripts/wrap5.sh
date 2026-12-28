#!/usr/bin/env bash
# steps with as many threads as the node has free, for the regions with many repeats that run alone at the end
set -euo pipefail
n=$(ps -u "$(id -un)" -o comm= | awk '$1 == "steps5" {n++} END {print n + 0}'); t=$((96 / (n + 1))); export THREADS=$((t < 1 ? 1 : t)) OMP_WAIT_POLICY=passive
exec /moosefs/guarracino/impg-paper/genotype-above-2x/check/scripts/steps5 "$@"
