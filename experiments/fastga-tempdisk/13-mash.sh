#!/usr/bin/env bash
# Mash distances between haplotypes (mashdist: sweepga's sketches, k 15, 1,000 hashes, merged per haplotype), on the 48
# and on all 176 haplotypes, then groups by the largest gap (13-groups.py). Usage: 13-mash.sh   (on lambda01)
source "$(dirname "$0")/alt.sh"
M=$W/mash; mkdir -p "$M"
for set in sub48:$W/input/sub48.fa:$W/input/sub48.species.tsv all176:$SRC:$SPECIES; do
  IFS=: read -r n fa spf <<< "$set"
  log "mash $n: $fa"
  numactl --physcpubind=$BUILD_CPUS /usr/bin/time -v -o "$M/$n.time.txt" "$MASHDIST" "$fa" > "$M/$n.dist.tsv" 2> "$M/$n.log"
  cat "$M/$n.log" >&2; grep -E 'Elapsed|Maximum resident' "$M/$n.time.txt" >&2
  python3 -I "$W/scripts/13-groups.py" "$M/$n.dist.tsv" "$spf" "$M/$n"
done
