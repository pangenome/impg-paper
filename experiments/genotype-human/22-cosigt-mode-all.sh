#!/usr/bin/env bash
# Runs 21-cosigt-mode.sh on every region of the pilot (326 CMRG regions), 32 at a time on cores 0-31, then
# summarizes: calls equal to COSIGT's (same unordered pair) per method, mask counts equal, coverage differences.
# Usage: IMPG_COSIGT_BIN=... 22-cosigt-mode-all.sh   (writes $W/cosigt-mode/summary.tsv)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
O=${OUT:-$W/cosigt-mode/out}; L=$W/cosigt-mode/logs; mkdir -p "$O" "$L"
cut -f1-3 "$RES/cmrgs_refined.hprcy1.bed" | awk '{print $1 "_" $2 "_" $3}' > "$W/cosigt-mode/regions.txt"
log "start: $(wc -l < "$W/cosigt-mode/regions.txt") regions, impg $IMPG_COSIGT_BIN"
xargs -P 32 -I{} bash -c '[ -s "'"$O"'/{}.done" ] || taskset -c 0-31 bash "'"$S"'/21-cosigt-mode.sh" {} > "'"$L"'/{}.log" 2>&1 || echo "failed {}"' \
  < "$W/cosigt-mode/regions.txt" | tee "$L/failed.txt"
log "regions done: $(ls "$O"/*.done | wc -l), failed: $(wc -l < "$L/failed.txt")"
cat "$O"/*.calls.tsv > "$W/cosigt-mode/calls.tsv"; cat "$O"/*.mask.tsv > "$W/cosigt-mode/mask.tsv"; cat "$O"/*.cov.tsv > "$W/cosigt-mode/cov.tsv"; cat "$O"/*.time.tsv > "$W/cosigt-mode/time.tsv"
awk -F'\t' '{k = $1 "\t" $2; p = ($4 < $5) ? $4 "|" $5 : $5 "|" $4}
  $3 == "cosigt" {c[k] = p; next} {n[$3]++; if (p == c[k]) eq[$3]++; else print "MISMATCH\t" $0 "\tcosigt " c[k] > "/dev/stderr"}
  END {for (m in n) print "calls\t" m "\t" eq[m] + 0 "\t" n[m]}' "$W/cosigt-mode/calls.tsv" > "$W/cosigt-mode/summary.tsv" 2> "$W/cosigt-mode/mismatch.tsv"
awk -F'\t' '$2 == "cosigt" {c[$1] = $3 "\t" $4 "\t" $5 "\t" $6} $2 == "impg" {i[$1] = $3 "\t" $4 "\t" $5 "\t" $6}
  END {for (r in c) {n++; if (c[r] == i[r]) eq++; else print "MASK_MISMATCH\t" r "\t" c[r] "\t" i[r] > "/dev/stderr"}; print "mask\tregions_equal\t" eq + 0 "\t" n}' \
  "$W/cosigt-mode/mask.tsv" >> "$W/cosigt-mode/summary.tsv" 2>> "$W/cosigt-mode/mismatch.tsv"
awk -F'\t' '{n++; if ($3 == $4 && $5 == 0) eq++; if ($5 > m) m = $5} END {print "coverage\tsample_regions_equal\t" eq + 0 "\t" n "\tmax_abs_diff\t" m + 0}' \
  "$W/cosigt-mode/cov.tsv" >> "$W/cosigt-mode/summary.tsv"
cat "$W/cosigt-mode/summary.tsv"
log "end"
