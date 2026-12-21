#!/usr/bin/env bash
# Paper run on scrap135-outgroups (176 haplotypes, 2,091,237,845 bp) with one impg main commit and the current FastGA
# default (haplotype seeds -f2, 1:1): the yeast235 steps 02 (FastGA PAF, 1ALN, TPA), 04 (SYNG of the 156 S. cerevisiae
# haplotypes), 03, 05, 06, 07, 08, as in the yeast12nd rerun (hapseeds/12-rerun-yeast12.sh), without wfmash.
# The yeast235 scripts run from a copy whose config.sh points at impg-SHA7, appends the commit to every steps.tsv row and
# limits align_inputs to FastGA. Two lanes of 32 cores (lambda01 64-95 and 96-127, user rule: only 64-127), 32 threads each.
# Usage: run.sh SHA   (on lambda01)
set -euxo pipefail
SHA=$1; S7=${SHA:0:7}; SUB=scrap135-outgroups
ROOT=/mnt/nvme3n1/guarracino/impg-paper/yeast235; W=$ROOT/ci-tmp/scrap135-run; SC=$W/scripts-$S7; I=$ROOT/impg-$S7
export TZ=America/Phoenix MALLOC_ARENA_MAX=8 ALIGNERS=fastga
LANE_A=64-95; LANE_B=96-127
log() { echo "[$(date -Is)] $*" >&2; }
load() { log "load $(cut -d' ' -f1-3 /proc/loadavg); busy % of 64-127: $(mpstat -P 64-127 2 1 | awk '/^Average/ && $2 ~ /^[0-9]+$/ {s += 100 - $NF; n++} END {printf "%.1f", s / n}'); $(free -g | awk '/Mem:/ {print "available " $7 " GB"}'); $(df -h /mnt/nvme3n1 | awk 'NR == 2 {print "disk free " $4}')"; }
mkdir -p "$W/logs"; rm -f "$W/logs/run.exit"; trap 'rc=$?; [ -z "${WD:-}" ] || ! kill -0 $WD 2>/dev/null || kill $WD; echo $rc > "$W/logs/run.exit"' EXIT
log "start: impg $SHA ($I), subset $SUB, lanes $LANE_A and $LANE_B, MALLOC_ARENA_MAX=$MALLOC_ARENA_MAX"; load
# 0. binary and inputs
[ "$(git -C "$I" rev-parse HEAD)" = "$SHA" ]; [ -z "$(git -C "$I" status --porcelain --untracked-files=no)" ]
log "impg $("$I/target/release/impg" --version), sha256 $(sha256sum "$I/target/release/impg" | cut -d' ' -f1)"
(cd "$ROOT/input" && sha256sum -c "$SUB.fa.sha256")
for d in "$ROOT/align/$SUB" "$ROOT/analysis/$SUB"; do [ ! -e "$d" ] || { log "$d exists, not overwritten"; exit 1; }; done
# 1. scripts copy
rm -rf "$SC"; cp -r "$ROOT/scripts" "$SC"
sed -i "s|^IMPG_COMMIT=.*|IMPG_COMMIT=$SHA|; s|^IMPG_DIR=.*|IMPG_DIR=$I|; s|for al in fastga wfmash; do|for al in \${ALIGNERS:-fastga wfmash}; do|" "$SC/config.sh"
sed -i 's|--temp-dir "$ROOT/tmp"|--temp-dir "$ROOT/tmp/$label.$al.${sp//:/_}.$fmt"|; s|mkdir -p "$out" "$ROOT/tmp"|mkdir -p "$out" "$ROOT/tmp/$label.$al.${sp//:/_}.$fmt"|' "$SC/02-align.sh"
sed -i 's|--temp-dir "$ROOT/tmp"|--temp-dir "$ROOT/tmp/$SUB.eval"|; s|rm -rf "$GT/eval"; mkdir -p "$GT/eval"|rm -rf "$GT/eval"; mkdir -p "$GT/eval" "$ROOT/tmp/$SUB.eval"|' "$SC/08-genotype.sh"
python3 -I - "$SC/config.sh" <<'PY'
import sys
p = sys.argv[1]; s = open(p).read()
a = """printf '%s\\t%s\\t%s\\t%s\\n' "$name" "$rc" "$(tail -1 "$tf")" "$(date -Is)" >> "$tab\""""
b = """printf '%s\\t%s\\t%s\\t%s\\t%s\\n' "$name" "$rc" "$(tail -1 "$tf")" "$(date -Is)" "$IMPG_COMMIT" >> "$tab\""""
if s.count(a) != 1: sys.exit(f'{p}: timed() printf line found {s.count(a)} times, expected 1')
open(p, 'w').write(s.replace(a, b))
PY
{ diff -r "$ROOT/scripts" "$SC" || [ $? = 1 ]; } >&2   # the patched lines, for the log (diff exits 1 when files differ)
[ "$(grep -c 'ALIGNERS:-fastga wfmash' "$SC/config.sh")" = 1 ]; [ "$(grep -c 'tmp/$label' "$SC/02-align.sh")" = 2 ]; [ "$(grep -c 'tmp/$SUB.eval' "$SC/08-genotype.sh")" = 2 ]
(source "$SC/config.sh"; [ "$IMPG" = "$I/target/release/impg" ]; align_inputs $SUB >&2; [ "$(align_inputs $SUB | wc -l)" = 3 ])
# lane NAME CPUS STEP...: steps one after the other on CPUS; each step's exit goes to logs/NAME.STEP.exit
lane() {
  local name=$1 cpus=$2 rc; shift 2
  for st in "$@"; do
    log "lane $name ($cpus): start $st"; load
    case $st in
      align.*) cmd=("$SC/02-align.sh" "$ROOT/input/$SUB.fa" $SUB fastga none "${st#align.}") ;;
      syng) cmd=("$SC/04-syng.sh" "$ROOT/input/$SUB-cer.fa" $SUB-cer) ;;
      03) cmd=("$SC/03-index.sh" $SUB) ;;
      *) s=$(basename "$SC"/$st-*.sh .sh); cmd=(bash -c "source '$SC/config.sh'; timed '$ROOT/analysis/$SUB/scripts.tsv' '$s.$S7' '$SC/$s.sh' $SUB") ;;
    esac
    numactl --physcpubind=$cpus "${cmd[@]}" > "$W/logs/$st.log" 2>&1 && rc=0 || rc=$?
    echo $rc > "$W/logs/$st.exit"; log "lane $name: end $st exit $rc"
  done
}
# 2. alignments one after the other: one FastGA run on 176 haplotypes keeps more than 1.1 TB of unlinked temp files open
# (2 runs at once filled the 1.4 TB free on /mnt/nvme3n1, 2026-12-21). A watchdog, for the whole run (08 aligns again),
# stops this run's FastGA when the disk has less than MIN_FREE_GB free, so other users of the disk keep room; it logs
# free space every 10 s.
MIN_FREE_GB=200
( set +x; while :; do f=$(df -B1G --output=avail /mnt/nvme3n1 | tail -1 | tr -d ' '); echo -e "$(date +%s)\t$f" >> "$W/logs/disk.tsv"
    if [ "$f" -lt $MIN_FREE_GB ]; then log "watchdog: $f GB free < $MIN_FREE_GB, stopping FastGA of this run"; pkill -u "$(id -un)" -f "FastGA -1:$ROOT/tmp/$SUB" || [ $? = 1 ]; fi
    sleep 10; done ) > "$W/logs/watchdog.log" 2>&1 &
WD=$!
# SYNG once: kept when a previous launch built it (exit 0 in its profile summary)
if awk -F'\t' 'NR == 2 && $2 == 0 {f = 1} END {exit !f}' "$ROOT/syng/$SUB-cer/prof/syng.summary.tsv" 2>/dev/null; then log "SYNG index kept: $(tail -1 "$ROOT/syng/$SUB-cer/prof/syng.summary.tsv")"; echo 0 > "$W/logs/syng.exit"
else lane B $LANE_B syng > "$W/logs/laneB.1.log" 2>&1; fi
lane A $LANE_A align.paf align.1aln align.tpa > "$W/logs/laneA.1.log" 2>&1
grep . "$W"/logs/{align.paf,syng,align.1aln,align.tpa}.exit
for st in align.paf syng align.1aln align.tpa; do [ "$(cat "$W/logs/$st.exit")" = 0 ]; done
# 3. index, then the analyses on two lanes (each reads inputs, alignments, index, SYNG and writes its own directory)
mkdir -p "$ROOT/analysis/$SUB"
lane A $LANE_A 03 > "$W/logs/laneA.2.log" 2>&1; [ "$(cat "$W/logs/03.exit")" = 0 ]
lane A $LANE_A 06 08 > "$W/logs/laneA.3.log" 2>&1 &
lane B $LANE_B 05 07 > "$W/logs/laneB.3.log" 2>&1 &
wait
grep . "$W"/logs/0[3-8].exit
awk -F'\t' -v c=$SHA 'NF != 8 || $8 != c {n++} END {print NR " steps.tsv rows, " n+0 " not from " c}' "$ROOT/analysis/$SUB/steps.tsv"
load; log "end"
touch "$W/logs/run.done"
