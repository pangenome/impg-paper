#!/usr/bin/env bash
# Classify the indels found by one tool only, with examples, and measure where the two povu behaviours act.
# Usage: 04-classify.sh   (on octopus02, after 03-hapeval.sh)
set -euxo pipefail
export TZ=MST7   # MST (UTC-7), the time zone of the laptop; octopus lacks the tzdata zone files
D=${D:-/scratch/guarracino/tmp/impg-paper/indels}; X=$(dirname "$(readlink -f "$0")")
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
C=$D/cls; mkdir -p "$C"; cd "$D"
log "start 04-classify"
python3 -I "$X/atcheck.py" in/impg.gfa in/impg.vcf > "$C/atcheck.txt"
python3 -I "$X/atcheck.py" in/*.final.gfa in/*.final.S288C.vcf >> "$C/atcheck.txt"
python3 -I "$X/classify.py" hap truth norm/cmp.strict.only_a.tsv impg "$C/impg_only" > "$C/impg_only.counts.tsv"
python3 -I "$X/classify.py" hap truth norm/cmp.strict.only_b.tsv pggb "$C/pggb_only" > "$C/pggb_only.counts.tsv"
python3 -I "$X/examples.py" "$C/impg_only.tsv" hap truth norm/ref.fa 20261212 > "$C/impg_only.examples.txt"
python3 -I "$X/examples.py" "$C/pggb_only.tsv" hap truth norm/ref.fa 20261212 > "$C/pggb_only.examples.txt"
PH=$(grep '^P' in/impg.gfa | cut -f2 | awk -F'#' '{p[$1] = p[$1] (p[$1] ? "," : "") $1 "#" $2} END {for (s in p) printf "%s=%s;", s, p[s]}')
python3 -I "$X/overlaps.py" norm/impg.raw.vcf "$PH" > "$C/impg.raw.overlaps.tsv"
python3 -I "$X/overlaps.py" norm/pggb.lv0.raw.vcf 'AIS=AIS#1,AIS#2;CIH=CIH#1,CIH#2' > "$C/pggb.lv0.raw.overlaps.tsv"
python3 -I "$X/bugimpact.py" norm/impg.raw.vcf "$PH" hap "$C/impg_only.tsv" "$C/pggb_only.tsv" > "$C/bugimpact.txt"
for f in atcheck.txt impg_only.counts.tsv pggb_only.counts.tsv bugimpact.txt; do log "$f"; cat "$C/$f" >&2; done
log "end 04-classify"
