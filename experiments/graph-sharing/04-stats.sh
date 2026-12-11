#!/usr/bin/env bash
# Sharing along S288C chrV in every graph of 01-build.sh and 02-hapseeds.sh (sharing_track.py, track_stats.py), and
# per partner haplotype the S288C chrV bp covered by each PAF (paf_cover.py). Copies the small tables to OUT.
# Usage: 04-stats.sh OUT   (here; reads and writes lambda01:$ROOT/ci-tmp/sharing)
set -euxo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); OUT=$1; W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/sharing
mkdir -p "$OUT/track"
for g in $(ssh lambda01 "ls $W/gfa/*.gfa"); do
  n=$(basename "$g" .gfa)
  ssh lambda01 "python3 -I - $g 'S288C#0#chrV'" < "$HERE/sharing_track.py" > "$OUT/track/$n.tsv"
done
python3 "$HERE/track_stats.py" "$HERE/../figures/data/yeast12/input/yeast12.species.tsv" $(for t in "$OUT"/track/*.tsv; do echo "$(basename "$t" .tsv)=$t"; done) > "$OUT/sharing.tsv"
cat "$OUT/sharing.tsv"
for p in paf/fastga.allpairs.paf paf/wfmash.allpairs.paf paf/pggb.p75.paf log/impg.fastga.debug/raw.paf log/impg.fastga.debug/filtered.paf \
         log/impg.wfmash.p75.debug/raw.paf log/impg.fastga.hapseeds.debug/raw.paf; do
  ssh lambda01 "python3 -I - $W/$p 'S288C#0#chrV'" < "$HERE/paf_cover.py" | awk -v p="$p" 'NR == 1 {print "paf\t" $0; next} {print p "\t" $0}'
done | awk 'NR == 1 || $1 != "paf"' > "$OUT/paf_cover.tsv"
ssh lambda01 "cat $W/steps.tsv; cat $W/gfa_check.tsv $W/impg.fastga.hapseeds.gfa_check.tsv" > "$OUT/steps_and_checks.tsv"
python3 "$HERE/compare_tracks.py" "$OUT/track/impg.06graph.tsv" "$OUT/track/pggb.p75.final.tsv" 1 | grep "^#" > "$OUT/impg_vs_pggb.missing.tsv"
