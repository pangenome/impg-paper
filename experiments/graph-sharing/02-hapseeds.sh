#!/usr/bin/env bash
# impg graph with FastGA seeds per target haplotype (--fastga-haplotype-seeds, FastGA -H), to test whether the
# S. cerevisiae haplotypes hide the FastGA seeds to S. kudriavzevii. Usage: 02-hapseeds.sh   (on lambda01, after 01-build.sh)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
W=$ROOT/ci-tmp/sharing; T=$W/steps.tsv; n=impg.fastga.hapseeds
mkdir -p "$W/log/$n.debug"
timed "$T" "$n" "$IMPG" graph --sequence-files "$W/chrV.fa" --deterministic -t 16 --temp-dir "$W/tmp" --fastga-haplotype-seeds \
  --debug-dir "$W/log/$n.debug" -g "$W/gfa/$n.gfa" > "$W/log/$n.log" 2>&1
python3 -I "$ROOT/scripts/gfa_check.py" "$W/gfa/$n.gfa" "$W/chrV.fa" > "$W/$n.gfa_check.tsv" 2> "$W/log/$n.gfa_check.log"
cat "$W/$n.gfa_check.tsv" >&2
