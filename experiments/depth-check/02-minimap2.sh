#!/usr/bin/env bash
# minimap2 2.28 alignments of every haplotype (target) to the 47 others (queries), with base-level alignments, four settings, 48 runs each.
# asm20: the preset for sequences several percent apart (minimap2 manual). It scores +1 for a match and -4 for a mismatch, so an alignment gains only above 80% identity.
# sens: shorter and denser seeds (-k 13 -w 5) and the default minimap2 scoring (+2, -4), which gains above 67% identity, for the outgroup species.
# all.asm20, all.sens: the same with -P, which keeps every chain, so also the copies at other places that a longer chain hides.
# Usage: sbatch -p allnodes -w octopus02 -c 24 --mem 100G --wrap "bash 02-minimap2.sh"
set -euxo pipefail
export TZ=CET-1
W=/moosefs/guarracino/tmp/impg-paper/depth-check; IN=/moosefs/guarracino/tmp/impg-paper/night-recheck/input
export S=/scratch/guarracino/tmp/impg-paper/depth-check T=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin
trap 'touch "$W/02.failed"' ERR
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p "$S/fa"; cd "$S"
cut -f1 $IN/sub48.fa.fai | awk -F'#' '{print $1 "#" $2}' | sort -u > haplotypes.txt
[ "$(wc -l < haplotypes.txt)" = 48 ]
while read -r h; do awk -F'#' -v h="$h" '$1 "#" $2 == h' <(cut -f1 $IN/sub48.fa.fai) | xargs $T/samtools faidx $IN/sub48.fa > "fa/$h.fa"; done < haplotypes.txt
log "start on $(hostname), minimap2 $($T/minimap2 --version), $(cat fa/*.fa | grep -vc '^>') sequence lines in 48 files"
one() { # setting, target, options
  local n=$1 t=$2; shift 2
  grep -vxF "$t" haplotypes.txt | while read -r h; do cat "fa/$h.fa"; done | $T/minimap2 "$@" --eqx -c -t 8 "fa/$t.fa" - > "$n/$t.paf" 2> "$n/$t.err"
  grep -q 'Real time' "$n/$t.err"
}
export -f one
setting() {
  local n=$1; shift; mkdir -p "$n"; log "$n: $*"
  xargs -P 3 -I{} bash -euo pipefail -c 'one "$@"' _ "$n" {} "$@" < haplotypes.txt
  log "$n: $(cat "$n"/*.paf | wc -l) records, $(du -cb "$n"/*.paf | tail -1 | cut -f1) bytes, $(sed -n 's/.*CPU: \([0-9.]*\) sec.*/\1/p' "$n"/*.err | awk '{s += $1} END {print s}') CPU s"
}
SENS="-k 13 -w 5 -A 2 -B 4 -O 4,24 -E 2,1"
setting asm20 -x asm20
setting sens -x asm20 $SENS
setting all.asm20 -x asm20 -P
setting all.sens -x asm20 $SENS -P
log "end"; touch "$W/02.done"
