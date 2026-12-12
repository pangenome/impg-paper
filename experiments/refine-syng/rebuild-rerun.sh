#!/usr/bin/env bash
# Rebuild seq (main $MERGED) and joint (main $JOINTC) of config.sh, then re-run 07-joint.sh.
set -euxo pipefail
cd "$(dirname "$0")/.."
bash scripts/00-build.sh seq & p1=$!
bash scripts/00-build.sh joint & p2=$!
wait $p1; wait $p2
bash scripts/07-joint.sh
