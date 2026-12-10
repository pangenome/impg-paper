#!/usr/bin/env bash
# One pairwise alignment of S288C#0 (query) to one target haplotype under GNU time, PAF with =/X CIGAR (cg:Z).
# Usage: 01-align.sh LABEL TOOL TARGET [TOOL ARGS...]   TOOL = wfmash | fastga | minimap2; TARGET = CR85 | IFO1802 | ZP591 | CBS432
# Output: $W/raw/LABEL/TARGET.paf, TARGET.time (GNU time -v), TARGET.log
set -euxo pipefail
W=/tmp/impg-paper/kudria
BIN=/tmp/impg-paper/impg-2c123bf/xdg-cache/sweepga/0.2.0_f0a0a2b9a_we623b062   # the FastGA and wfmash that impg 2c123bf runs
MM2=/gnu/store/rsmc9kvv071g67513m76pxxqvsvc8p4n-minimap2-2.28/bin/minimap2
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
export LD_LIBRARY_PATH=/tmp/impg-paper/impg-2c123bf/deps/prefix/lib   # libhts.so.3 for wfmash
label=$1; tool=$2; tgt=$3; shift 3
TH=${THREADS:-48}   # threads per run; 02b-parallel.sh runs 4 jobs at once with THREADS=12
O=$W/raw/$label; mkdir -p "$O"; T=$W/tmp/$label.$tgt; rm -rf "$T"; mkdir -p "$T"
Q=$W/fa/S288C.fa; R=$W/fa/$tgt.fa
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
echo "$TH" > "$O/$tgt.threads"
log "start label=$label tool=$tool target=$tgt args=[$*]"
case $tool in
  wfmash)   $TIME -v -o "$O/$tgt.time" "$BIN/wfmash" "$R" "$Q" -t $TH -B "$T/" "$@" > "$O/$tgt.paf" 2> "$O/$tgt.log" ;;
  fastga)   (cd "$T" && cp "$Q" q.fa && cp "$R" t.fa && $TIME -v -o "$O/$tgt.time" "$BIN/FastGA" -pafx -T$TH -P"$T" "$@" q.fa t.fa > "$O/$tgt.paf" 2> "$O/$tgt.log") ;;
  minimap2) $TIME -v -o "$O/$tgt.time" "$MM2" -c --eqx -t $TH "$@" "$R" "$Q" > "$O/$tgt.paf" 2> "$O/$tgt.log" ;;
  *) echo "unknown tool $tool" >&2; exit 1 ;;
esac
rm -rf "$T"
awk -F'\t' '{n++; q+=$4-$3; m+=$10} END{print "records " n+0 ", query_aligned_bp(sum) " q+0 ", matches " m+0}' "$O/$tgt.paf"
grep -E "Elapsed|Maximum resident" "$O/$tgt.time"
log "end label=$label target=$tgt"
