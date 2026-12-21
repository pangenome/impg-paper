#!/usr/bin/env bash
# One alignment piece under monitor.py (temp disk incl. deleted-but-open files, tree RSS, free disk, watchdog) and
# /usr/bin/time -v, on CPUs $CPUS with $THREADS threads; appends one row to $W/pieces.tsv. A piece already done is skipped.
# Usage: 12-piece.sh NAME impg FASTA [impg align flags...]          (impg align, PAF, 1 FASTA: all pairs in it)
#        12-piece.sh NAME sweepga TARGET_FA [QUERY_FA] [flags...]   (sweepga 81ee448 CLI with impg's filter, SW_FILTER)
source "$(dirname "$0")/alt.sh"
name=$1 tool=$2; shift 2
O=$W/pieces/$name; T=$W/tmp/pieces/$name
if [ -e "$O/row.tsv" ]; then log "piece $name done before, skipped: $(cat "$O/row.tsv")"; exit 0; fi
rm -rf "$O" "$T"; mkdir -p "$O" "$T"
case $tool in
  impg) P=$O/aln/alignments.paf; cmd=("$IMPG" align --sequence-files "$1" --format paf --aligner fastga --sparsify none -o "$O/aln" --temp-dir "$T" -t $THREADS -v 2 "${@:2}") ;;
  sweepga) P=$O/alignments.paf; cmd=("$SWEEPGA" "$@" "${SW_FILTER[@]}" --output-file "$P" --temp-dir "$T" -t $THREADS) ;;
  *) log "unknown tool $tool"; exit 1 ;;
esac
busy=$(mpstat -P "$CPUS" 2 1 | awk '/^Average/ && $2 ~ /^[0-9]+$/ {s += 100 - $NF; n++} END {printf "%.1f", s / n}')
log "start piece $name: ${cmd[*]} (CPUs $CPUS busy $busy% before start, load $(cut -d' ' -f1-3 /proc/loadavg), free $(df -h --output=avail $MOUNT | tail -1))"
setsid numactl --physcpubind=$CPUS --membind=$MEMNODE /usr/bin/time -v -o "$O/time.txt" "${cmd[@]}" > "$O/align.log" 2>&1 &
pid=$!
python3 -I "$W/scripts/monitor_perm.py" $pid "$T" $MOUNT $MIN_FREE_GB "$O/disk.tsv" > "$O/peak.txt" 2> "$O/monitor.log"
rc=0; wait $pid || rc=$?
log "end piece $name: exit $rc; $(cat "$O/peak.txt")"
grep -E 'Calling FastGA|k-mer frequency|filter:' "$O/align.log" | cut -c1-600 | sort | uniq -c | sort -rn | head -5 >&2 || { log "no FastGA call line in $O/align.log"; exit 1; }
[ $rc = 0 ] || { tail -20 "$O/align.log" >&2; exit $rc; }
tv() { awk -F': ' -v k="$1" 'index($0, k) {print $2}' "$O/time.txt"; }
peak() { tr '\t' '\n' < "$O/peak.txt" | awk -F= -v k="$1" '$1 == k {print $2}'; }
wall=$(tv 'Elapsed (wall clock)' | awk '{n = split($1, t, ":"); s = 0; for (i = 1; i <= n; i++) s = s * 60 + t[i]; print s}')
free0=$(awk -F'\t' 'NR == 2 {print $14}' "$O/disk.tsv")
fastga_runs=$(awk '/Calling FastGA|Aligning batch/ {n++} END {print n + 0}' "$O/align.log")  # batch mode logs 'Aligning batch'
[ -s "$W/pieces.tsv" ] || printf 'piece\ttool\targs\twall_s\tuser_s\tsys_s\tpeak_rss_kib\tpeak_tree_rss_kib\tpeak_temp_alloc\tpeak_temp_bytes\tpeak_deleted_bytes\tpeak_visible_bytes\tfree_start_bytes\tmin_free_bytes\tdf_drop_bytes\tfs_written_bytes\tfastga_calls\tpaf_records\tpaf_bytes\tcpus_busy_pct_before\twatchdog\tend\n' > "$W/pieces.tsv"
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$tool" "$*" "$wall" "$(tv 'User time')" "$(tv 'System time')" \
  "$(tv 'Maximum resident')" "$(peak tree_rss_kib)" "$(peak total_alloc)" "$(peak total_bytes)" "$(peak deleted_bytes)" "$(peak visible_bytes)" \
  "$free0" "$(peak min_free_bytes)" $((free0 - $(peak min_free_bytes))) $(($(tv 'File system outputs') * 512)) "$fastga_runs" "$(wc -l < "$P")" "$(stat -c %s "$P")" \
  "$busy" "$(peak watchdog)" "$(date -Is)" | tee "$O/row.tsv" >> "$W/pieces.tsv"
ln -sf "$P" "$O/out.paf"
log "row: $(cat "$O/row.tsv"); temp dir after the piece: $(find "$T" -type f | wc -l) files, $(du -sb "$T" | cut -f1) bytes"
