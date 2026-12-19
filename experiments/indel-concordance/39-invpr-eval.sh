#!/usr/bin/env bash
# Evaluate the four builds of 38-invpr-build.sh (main, A, B, AB) on yeast12nd chrV with impg graph --deterministic (FastGA default
# alignments), octopus01, THREADS threads, one run at a time. Per run: wall time and peak RSS of impg graph (GNU time), paths spell
# input (gfa_check.py), bridges.py on chrV and touching S288C 80,768-251,170, largest LV=0 site of impg gfa2vcf (sitewin.py),
# the 70 SyRI INV calls (invgraph.py), records with an inverted allele over S288C 397,454-432,920 (invvcf.py).
# Usage: 39-invpr-eval.sh SCRIPTDIR THREADS NAME...   Output: $W/runs/<name>/, table $W/summary.tsv
set -euxo pipefail
S=$(readlink -f "$1"); T=$2; shift 2
W=/moosefs/guarracino/tmp/impg-paper/invpr; FA=/tmp/impg-paper/filter-paths/in/chrV.fa.gz
G=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin; PY="$G/python3 -I"; IC=$S/indel-concordance
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
REFP=S288C#0#chrV; WA=80768; WB=251170; TRUTH=$IC/results/filter-paths/invtruth/truth.tsv
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
log "start 39-invpr-eval.sh: host $(hostname), scripts $S ($(cat "$S/COMMIT")), threads $T, runs $*, load $(cut -d' ' -f1-3 /proc/loadavg)"
echo "0697a49b18a2063053b81a545f5c1651  $FA" | md5sum -c
echo -e "run\tbuild\tinv_inverted\tinv_total\tbridges_chrV\tbridges_window\tlargest_lv0\tinverted_allele_records\tpaths_equal\tfasta_sequences\twall_s\tpeak_rss_kb\tgfa_md5" > $W/summary.tsv
for n in "$@"; do
  B=$W/bin/$n; D=$W/runs/$n; mkdir -p "$D"
  log "$n: $(cat $B/BUILD.txt)"
  if [ ! -s "$D/impg.gfa" ]; then
    rm -rf "$D/debug"; mkdir -p "$D/debug"
    PATH=$B:$G:$PATH $TIME -f '%e\t%M\t%x' -o "$D/time.txt" $B/impg graph --sequence-files "$FA" -g "$D/impg.gfa" --temp-dir "$D" \
      --debug-dir "$D/debug" --deterministic -t "$T" > "$D/graph.log" 2>&1
  fi
  read -r wall peak code < <(tail -1 "$D/time.txt")
  log "$n: graph wall $wall s, peak RSS $peak kB, exit $code, md5 $(md5sum < "$D/impg.gfa" | cut -c1-8), final PAF $(wc -l < "$D/debug/final.paf") records"
  $PY "$S/yeast235/gfa_check.py" "$D/impg.gfa" "$FA" > "$D/gfa.check.tsv" 2> "$D/gfa.check.log"
  $PY "$IC/bridges.py" "$D/impg.gfa" $REFP 5000 1 600000 > "$D/bridges.all.tsv" 2> "$D/bridges.all.log"
  $PY "$IC/bridges.py" "$D/impg.gfa" $REFP 5000 $WA $WB > "$D/bridges.win.tsv" 2> "$D/bridges.win.log"
  [ -s "$D/impg.vcf" ] || $B/impg gfa2vcf -g "$D/impg.gfa" -r $REFP -o "$D/impg.vcf" -t "$T" > "$D/gfa2vcf.log" 2>&1
  $PY "$IC/sitewin.py" $WA $WB "$D/impg.vcf" > "$D/sitewin.tsv"
  $PY "$IC/invgraph.py" "$D/impg.gfa" "$D/impg.vcf" "$TRUTH" $n > "$D/invgraph.tsv" 2> "$D/invgraph.log"
  $PY "$IC/invvcf.py" 397454 432920 "$D/impg.vcf" > "$D/invvcf.tsv"
  log "$n: check $(tail -1 "$D/gfa.check.tsv" | cut -f2-); bridges $(cat "$D/bridges.all.log") / $(cat "$D/bridges.win.log")"
  log "$n: largest LV=0 $(tail -1 "$D/sitewin.tsv" | cut -f4,5); $(cat "$D/invgraph.log"); invvcf $(tail -1 "$D/invvcf.tsv" | cut -f2-)"
  inv=$(awk -F'\t' '$3 == "INV" {n++; if ($12 == "inverted") k++} END {print k + 0 "\t" n}' "$D/invgraph.tsv")
  chk=$(awk -F'\t' 'END {print $8 "\t" $6}' "$D/gfa.check.tsv")
  echo -e "$n\t$(cut -c1-100 $B/BUILD.txt | cut -d, -f1)\t$inv\t$(cut -d' ' -f1 "$D/bridges.all.log")\t$(cut -d' ' -f1 "$D/bridges.win.log")\t$(tail -1 "$D/sitewin.tsv" | cut -f4)\t$(tail -1 "$D/invvcf.tsv" | cut -f4)\t$chk\t$wall\t$peak\t$(md5sum < "$D/impg.gfa" | cut -c1-8)" >> $W/summary.tsv
done
cat $W/summary.tsv >&2
log "end 39-invpr-eval.sh"
