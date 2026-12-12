#!/usr/bin/env bash
# impg genotype-infer on both sets with the new defaults (0e25462: span 0.3, anchor ratio 0.02) and the old ones
# (--min-span-fraction 0.8 --min-anchor-ratio 0). Writes impg/done with 0 when all four runs end.
# Usage: 08-impg-all.sh CORES
set -euxo pipefail
source "$(dirname "$0")/config.sh"
for set in complex all; do
  bash "$S/05-impg.sh" "$set.new" "$W/regions/$set.refined.bed" "$1"
  bash "$S/05-impg.sh" "$set.old" "$W/regions/$set.refined.bed" "$1" --min-span-fraction 0.8 --min-anchor-ratio 0
done
echo 0 > "$W/impg/done"
