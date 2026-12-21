#!/usr/bin/env bash
# One impg align FastGA all-pairs run on the 48 haplotypes with the given flags, PAF output, own temp dir, under
# monitor.py (temp bytes, tree RSS, free disk every 2 s, watchdog at MIN_FREE_GB). Appends one row to $W/runs.tsv.
# Usage: [IN=input_prefix] 01-run.sh NAME [impg align flags...]   (on lambda01)
#   old default (impg 3e984eb: global seeds, -f = haplotypes x 1, many:many): 01-run.sh old --fastga-global-seeds --num-mappings many:many
#   new default (impg 9d150ec: -H -f2, 1:1):                                  01-run.sh new
source "$(dirname "$0")/config.sh"
name=$1; shift
IN=${IN:-$W/input/sub48}; FA=$IN.fa; O=$W/runs/$name; T=$W/tmp/$name   # IN: input prefix (smoke test: a small set)
rm -rf "$O" "$T"; mkdir -p "$O" "$T"
[ "$(git -C "$IMPG_DIR" rev-parse --short=7 HEAD)" = "$IMPG_SHA" ]
busy=$(mpstat -P "$CPUS" 2 1 | awk '/^Average/ && $2 ~ /^[0-9]+$/ {s += 100 - $NF; n++} END {printf "%.1f", s / n}')
log "start $name: impg $IMPG ($($IMPG --version)), flags '$*', input $FA, $THREADS threads on CPUs $CPUS (busy $busy% before start), temp $T, load $(cut -d' ' -f1-3 /proc/loadavg), free $(df -h --output=avail $MOUNT | tail -1)"
setsid numactl --physcpubind=$CPUS --membind=$MEMNODE /usr/bin/time -v -o "$O/time.txt" \
  "$IMPG" align --sequence-files "$FA" --format paf --aligner fastga --sparsify none -o "$O/aln" --temp-dir "$T" -t $THREADS -v 2 "$@" \
  > "$O/align.log" 2>&1 &
pid=$!
python3 -I "$W/scripts/monitor.py" $pid "$T" $MOUNT $MIN_FREE_GB "$O/disk.tsv" > "$O/peak.txt" 2> "$O/monitor.log"
rc=0; wait $pid || rc=$?
log "end $name: exit $rc; $(cat "$O/peak.txt")"
grep -m3 -E 'Calling FastGA|k-mer frequency|num-mappings' "$O/align.log" >&2 || { log "FastGA call line not found in $O/align.log"; exit 1; }
tv() { awk -F': ' -v k="$1" 'index($0, k) {print $2}' "$O/time.txt"; }
wall=$(tv 'Elapsed (wall clock)' | awk '{n = split($1, t, ":"); s = 0; for (i = 1; i <= n; i++) s = s * 60 + t[i]; print s}')
P=$O/aln/alignments.paf; pb=NA; pl=NA; kud=NA
if [ $rc = 0 ]; then
  pb=$(stat -c %s "$P"); pl=$(wc -l < "$P")
  python3 -I "$W/scripts/paf_stats.py" "$P" "$IN.species.tsv" "$IN.fa.fai" "$O/paf"
  kud=$(awk -F'\t' 'NR > 1 && $1 != "S288C#0#chrMT" {s += $3} END {print s}' "$O/paf.kud_cover.tsv")
fi
peak() { tr '\t' '\n' < "$O/peak.txt" | awk -F= -v k="$1" '$1 == k {print $2}'; }
[ -s "$W/runs.tsv" ] || printf 'name\tflags\texit\twall_s\tuser_s\tsys_s\tpeak_rss_kib\tpeak_tree_rss_kib\tpeak_temp_bytes\tpeak_temp_alloc\tpeak_deleted_bytes\tpeak_visible_bytes\tmin_free_bytes\twatchdog\tpaf_bytes\tpaf_lines\ts288c_nuclear_bp_covered_by_kud\tcpus_busy_pct_before\tend\n' > "$W/runs.tsv"
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$*" $rc "$wall" "$(tv 'User time')" "$(tv 'System time')" \
  "$(tv 'Maximum resident')" "$(peak tree_rss_kib)" "$(peak total_bytes)" "$(peak total_alloc)" "$(peak deleted_bytes)" "$(peak visible_bytes)" \
  "$(peak min_free_bytes)" "$(peak watchdog)" $pb $pl $kud "$busy" "$(date -Is)" >> "$W/runs.tsv"
log "row: $(tail -1 "$W/runs.tsv")"
log "temp dir after the run: $(find "$T" -type f | wc -l) files, $(du -sb "$T" | cut -f1) bytes"
