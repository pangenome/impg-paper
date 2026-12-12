#!/usr/bin/env bash
# Refine on another PAF of yeast12 against the SYNG refine (13-refine-compare.sh, impg 6ac82b0), both region sets, the
# settings of 13-refine-compare.sh. For each PAF: regions where PAF and SYNG refine give a different window or support
# after refine (refine_cause.py windows), and mean support after refine. Asked by the sweepga chain-filter agent as a
# holdout check (2026-12-12). Writes holdout/<NAME>/.
# Usage: 18-refine-holdout.sh IMPG CORES NAME=PAF...   (lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
BIN=$1; C=$2; shift 2; N=$(taskset -c "$C" nproc); D=$W/regions; R=$W/refine-6ac82b0
for a in "$@"; do
  n=${a%%=*}; paf=${a#*=}; O=$W/holdout/$n; mkdir -p "$O"
  log "start $n: $paf ($(wc -l < "$paf") records, md5 $(md5sum < "$paf" | cut -d' ' -f1)), $BIN"
  timed "$O/steps.tsv" "$n.index" taskset -c "$C" "$BIN" index -a "$paf" -i "$O/paf.impg" -t "$N" > "$O/index.log" 2>&1
  for set in complex all; do
    timed "$O/steps.tsv" "$n.$set" taskset -c "$C" "$BIN" refine -a "$paf" -i "$O/paf.impg" -b "$D/$set.pre.bed" -d 200000 --span-bp 1000 --pansn-mode haplotype \
      --extension-step 10000 --subset-sequence-list "$D/panel.contigs.txt" --support-output "$O/$set.support.bed" -t "$N" > "$O/$set.refine.tsv" 2> "$O/$set.refine.log"
    [ "$(grep -vc '^#' "$O/$set.refine.tsv")" = "$(wc -l < "$D/$set.pre.bed")" ] || { log "$n $set: row count differs"; exit 1; }
    python3 -I "$S/refine_cause.py" windows "$D/$set.pre.bed" "$O/$set.refine.tsv" "$R/$set.syng.refine.tsv" > /dev/null 2> "$O/$set.diff.log"
    log "$n $set vs SYNG: $(cat "$O/$set.diff.log"); mean support after refine PAF $(grep -v '^#' "$O/$set.refine.tsv" | awk -F'\t' '{s += $6} END {printf "%.4f", s / NR}') SYNG $(grep -v '^#' "$R/$set.syng.refine.tsv" | awk -F'\t' '{s += $6} END {printf "%.4f", s / NR}'); windows differing from the FastGA PAF refine $(diff <(grep -v '^#' "$O/$set.refine.tsv" | cut -f1-4) <(grep -v '^#' "$R/$set.paf.refine.tsv" | cut -f1-4) | grep -c '^<' || [ $? = 1 ])"
  done
done
log "end holdout refine"
