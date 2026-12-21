#!/usr/bin/env bash
# Does vcfwave b6f022c peak memory grow with input length? Header + first N records of each Fig. 3d input, then 02-runs.sh.
# Usage: 03-slices.sh SCRIPTS OUT_DIR VCFWAVE "N ..." INPUT.vcf ...
set -euxo pipefail
export TZ=CET-1   # the laptop zone (CET, UTC+1)
S=$1; O=$2; V=$3; NN=$4; shift 4; mkdir -p "$O/in"
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
ins=()
for f in "$@"; do for n in $NN; do
  i=$O/in/$(basename "$f" .vcf).first$n.vcf
  awk -v n=$n '/^#/ {print; next} {if (++k > n) exit; print}' "$f" > "$i"
  log "$i: $(grep -vc '^#' "$i") records, max REF length $(awk '!/^#/ && length($4) > m {m = length($4)} END {print m}' "$i")"
  ins+=("$i")
done; done
bash "$S/02-runs.sh" "$O/runs.tsv" "b6f022c,$V,-t_1 b6f022c,$V,-t_24 b6f022c,$V,-t_24,MALLOC_ARENA_MAX=1" "${ins[@]}"
