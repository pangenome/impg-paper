#!/usr/bin/env bash
# Evaluate the full inversion prototype (35-invfix-build.sh: smoothing in node orientation + sweepga flank-2 kb rescue) on yeast12nd
# chrV with impg graph --deterministic (FastGA default alignments, no --paf-file), octopus01, THREADS threads.
# Per run: final PAF against the default PAF (base, 7,054 records) and the flank D 2 kb PAF of 31-rescue-flank.sh, paths spell input
# (gfa_check.py), bridges (bridges.py) and their classes (bridgeclass.py, one-sided and two-sided), largest LV=0 site (sitewin.py),
# the 70 SyRI INV calls (invgraph.py), records with an inverted allele over S288C 397,454-432,920 (invvcf.py) from impg gfa2vcf and
# vg deconstruct -a, CR85 walk against S288C (walkruns.py), vg snarls over the inversion.
# Usage: 36-invfix-eval.sh SCRIPTDIR THREADS 'name|BINDIR|options' ...   Output: $W/<name>/
set -euxo pipefail
S=$(readlink -f "$1"); T=$2; shift 2
W=/moosefs/guarracino/tmp/impg-paper/invfix/runs; FA=/tmp/impg-paper/filter-paths/in/chrV.fa.gz
G=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin; PY="$G/python3 -I"; IC=$S/indel-concordance
REFP=S288C#0#chrV; WA=80768; WB=251170; TRUTH=$IC/results/filter-paths/invtruth/truth.tsv
BASEPAF=/tmp/impg-paper/invsteps/base/debug/final.paf; FLANKPAF=/tmp/impg-paper/filter-paths/ablate/flank_d2000.paf
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p $W; cd $W
log "start 36-invfix-eval.sh: host $(hostname), scripts $S ($(cat "$S/COMMIT")), threads $T, runs $*"
echo "0697a49b18a2063053b81a545f5c1651  $FA" | md5sum -c
for run in "$@"; do
  IFS='|' read -r n B o <<< "$run"; read -r -a opt <<< "$o"; D=$W/$n; mkdir -p "$D"
  log "$n: $(cat $B/BUILD.txt), options ${opt[*]}"
  if [ ! -s "$D/impg.gfa" ]; then
    rm -rf "$D/debug"; mkdir -p "$D/debug"; t0=$(date +%s)
    PATH=$B:$G:$PATH $B/impg graph --sequence-files "$FA" -g "$D/impg.gfa" --temp-dir "$D" --debug-dir "$D/debug" --deterministic \
      "${opt[@]}" -t "$T" > "$D/graph.log" 2>&1
    log "$n: graph in $(($(date +%s) - t0)) s, md5 $(md5sum < "$D/impg.gfa" | cut -c1-8)"
  fi
  # final PAF records against the default PAF and the flank D 2 kb PAF (query, coordinates, target, strand)
  k() { awk -F'\t' '{print $1, $3, $4, $6, $8, $9, $5}' "$1" | sort -u; }
  if [ -s "$D/debug/final.paf" ]; then
    k "$D/debug/final.paf" > "$D/final.keys"; k $BASEPAF > "$D/base.keys"; k $FLANKPAF > "$D/flank.keys"
    log "$n: final PAF $(wc -l < "$D/final.keys") records; base $(wc -l < "$D/base.keys"), in both $(comm -12 "$D/final.keys" "$D/base.keys" | wc -l); flank D 2 kb $(wc -l < "$D/flank.keys"), in both $(comm -12 "$D/final.keys" "$D/flank.keys" | wc -l), only final $(comm -23 "$D/final.keys" "$D/flank.keys" | wc -l), only flank $(comm -13 "$D/final.keys" "$D/flank.keys" | wc -l)"
  fi
  $PY "$S/yeast235/gfa_check.py" "$D/impg.gfa" "$FA" > "$D/gfa.check.tsv" 2> "$D/gfa.check.log"
  $PY "$IC/bridges.py" "$D/impg.gfa" $REFP 5000 1 1000000 > "$D/bridges.all.tsv" 2> "$D/bridges.all.log"
  $PY "$IC/bridges.py" "$D/impg.gfa" $REFP 5000 $WA $WB > "$D/bridges.win.tsv" 2> "$D/bridges.win.log"
  $PY "$IC/bridgeclass.py" "$D/impg.gfa" $REFP 5000 "$TRUTH" 1000 $n > "$D/bridgeclass.tsv" 2> "$D/bridgeclass.log"
  [ -s "$D/impg.vcf" ] || $B/impg gfa2vcf -g "$D/impg.gfa" -r $REFP -o "$D/impg.vcf" -t "$T" > "$D/gfa2vcf.log" 2>&1
  [ -s "$D/vg-all.vcf" ] || $G/vg deconstruct -P S288C -a -t "$T" "$D/impg.gfa" > "$D/vg-all.vcf" 2> "$D/vg-all.log"
  $PY "$IC/sitewin.py" $WA $WB "$D/impg.vcf" > "$D/sitewin.tsv"
  $PY "$IC/invgraph.py" "$D/impg.gfa" "$D/impg.vcf" "$TRUTH" $n > "$D/invgraph.tsv" 2> "$D/invgraph.log"
  $PY "$IC/invvcf.py" 397454 432920 "$D/impg.vcf" "$D/vg-all.vcf" > "$D/invvcf.tsv"
  $PY "$IC/walkruns.py" "$D/impg.gfa" $REFP CR85#0#chrV 340000 460000 3000 > "$D/walk.CR85.tsv"
  $G/vg snarls -t "$T" "$D/impg.gfa" | $G/vg view -R - > "$D/snarls.json"
  $PY "$IC/snarlwin.py" "$D/impg.gfa" "$D/snarls.json" $REFP 380000 445000 > "$D/snarlwin.tsv"
  log "$n: check $(tail -1 "$D/gfa.check.tsv" | cut -f2-)"
  log "$n: bridges $(cat "$D/bridges.all.log") / $(cat "$D/bridges.win.log"); $(cat "$D/bridgeclass.log" | tr '\n' ' ')"
  log "$n: largest LV=0 $(tail -1 "$D/sitewin.tsv" | cut -f4,5); $(cat "$D/invgraph.log")"
  log "$n: inverted-allele records over S288C 397,454-432,920: $(tail -n +2 "$D/invvcf.tsv" | cut -f1-6 | tr '\n' ' ')"
  log "$n: CR85 runs >= 300 shared bp: $(awk -F'\t' 'NR > 1 && $6 >= 300' "$D/walk.CR85.tsv" | tr '\t\n' ' ;')"
  log "$n: non-simple snarls over S288C 380-445 kb: $(grep -v '^count' "$D/snarlwin.tsv" | tr '\n' ';')"
done
log "end 36-invfix-eval.sh"
