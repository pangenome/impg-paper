#!/usr/bin/env bash
# sub48 run on lambda01: the analyses that waited on scrap135 (Fig. 5 step 07: impg depth, PHRs, introgression), on the 48
# haplotypes of experiments/fastga-tempdisk (00-subset.sh) with impg main 9d150ec and the current impg align default
# (FastGA -H -f2 + 1:1). The PAF is the one of the fastga-tempdisk "new" run (same impg, same input, exit 0, 770 s),
# copied here with its input. The yeast235 scripts run from a copy whose config.sh points ROOT at this directory and
# IMPG_DIR at impg-9d150ec, and appends the commit to every steps.tsv row, as experiments/scrap135-run/run.sh did.
# Only fastga.none.paf is indexed: Fig. 5 reads only that set (FIG5_INPUT in experiments/figures/run.sh).
# Usage: 01-run.sh   (on lambda01; cores 96-127 and 192-255, 32 threads)
set -euxo pipefail
SHA=9d150eceb12466aadcfa43a4e135ab757fd69c43; S7=${SHA:0:7}; SUB=sub48
Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235; W=$Y/ci-tmp/sub48; SC=$W/scripts-$S7; I=$Y/impg-$S7
F=$Y/ci-tmp/fastga-tempdisk; CPUS=96-127,192-255
export TZ=Europe/Rome MALLOC_ARENA_MAX=8
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p "$W/logs" "$W/input" "$W/align/$SUB/fastga/none/paf/aln" "$W/analysis/$SUB"
log "start: impg $SHA ($I), subset $SUB, cpus $CPUS, free $(df -h --output=avail /mnt/nvme3n1 | tail -1)"
[ "$(git -C "$I" rev-parse HEAD)" = "$SHA" ]; [ -z "$(git -C "$I" status --porcelain --untracked-files=no)" ]
# 1. input and PAF, copied once and checked byte for byte
for f in sub48.fa sub48.fa.fai sub48.species.tsv sub48.haplotypes.tsv; do [ -s "$W/input/$f" ] || cp "$F/input/$f" "$W/input/$f"; cmp "$F/input/$f" "$W/input/$f"; done
P=$W/align/$SUB/fastga/none/paf/aln/alignments.paf
grep -q "impg-$S7/target/release/impg align --sequence-files $F/input/sub48.fa --format paf --aligner fastga --sparsify none" "$F/runs/new/time.txt"
grep -q 'Exit status: 0' "$F/runs/new/time.txt"
[ -s "$P" ] || cp "$F/runs/new/aln/alignments.paf" "$P"; cmp "$F/runs/new/aln/alignments.paf" "$P"
cp "$F/runs/new/time.txt" "$F/runs/new/peak.txt" "$W/align/$SUB/fastga/none/paf/"
log "PAF $P: $(wc -l < "$P") records, $(stat -c %s "$P") bytes; input $(wc -l < "$W/input/sub48.fa.fai") contigs, species $(cut -f2 "$W/input/sub48.species.tsv" | sort | uniq -c | tr -s ' ' | paste -sd,)"
# 2. scripts copy
rm -rf "$SC"; cp -r "$Y/scripts" "$SC"
sed -i "s|^IMPG_COMMIT=.*|IMPG_COMMIT=$SHA|; s|^ROOT=.*|ROOT=$W|; s|^IMPG_DIR=.*|IMPG_DIR=$I|" "$SC/config.sh"
python3 -I - "$SC/config.sh" <<'PY'
import sys
p = sys.argv[1]; s = open(p).read()
a = """printf '%s\\t%s\\t%s\\t%s\\n' "$name" "$rc" "$(tail -1 "$tf")" "$(date -Is)" >> "$tab\""""
b = """printf '%s\\t%s\\t%s\\t%s\\t%s\\n' "$name" "$rc" "$(tail -1 "$tf")" "$(date -Is)" "$IMPG_COMMIT" >> "$tab\""""
if s.count(a) != 1: sys.exit(f'{p}: timed() printf line found {s.count(a)} times, expected 1')
open(p, 'w').write(s.replace(a, b))
PY
{ diff -r "$Y/scripts" "$SC" || [ $? = 1 ]; } >&2
(source "$SC/config.sh"; [ "$IMPG" = "$I/target/release/impg" ]; [ "$ROOT" = "$W" ])
# 3. index (as 03-index.sh, one set) and inputs.tsv
A=$W/analysis/$SUB; mkdir -p "$A/index"
numactl --physcpubind=$CPUS bash -c "source '$SC/config.sh'; timed '$A/steps.tsv' index.fastga.none.paf \$IMPG index -a '$P' -i '$A/index/fastga.none.paf.impg' --sequence-files '$W/input/sub48.fa' -f -t \$THREADS" > "$A/index/fastga.none.paf.log" 2>&1
printf 'fastga.none.paf\t%s\t%s\n' "$P" "$A/index/fastga.none.paf.impg" > "$A/inputs.tsv"
log "index: $(stat -c %s "$A/index/fastga.none.paf.impg") bytes"
# 4. step 07 (depth, PHR, introgression)
rc=0; numactl --physcpubind=$CPUS bash -c "source '$SC/config.sh'; timed '$A/scripts.tsv' 07-fig5.$S7 '$SC/07-fig5.sh' $SUB" > "$W/logs/07.log" 2>&1 || rc=$?
echo $rc > "$W/logs/07.exit"; log "07-fig5 exit $rc"
awk -F'\t' -v c=$SHA 'NF != 8 || $8 != c {n++} END {print NR " steps.tsv rows, " n+0 " not from " c}' "$A/steps.tsv" >&2
log "end"
exit $rc
