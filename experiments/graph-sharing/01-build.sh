#!/usr/bin/env bash
# Why does the impg chrV graph share less than PGGB -p 75? Build chrV graphs of yeast12 that differ in one thing at a
# time: the alignments (impg's own FastGA or wfmash, the paper's FastGA and wfmash all-pairs PAFs cut to chrV, the
# PGGB -p 75 wfmash PAF), impg's alignment filter (on or --no-filter), and the graph engine (impg pggb, impg seqwish,
# seqwish 0.7.11 of the PGGB profile). Usage: 01-build.sh   (on lambda01; writes to $ROOT/ci-tmp/sharing)
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh
A=$ROOT/analysis/yeast12; C=$A/graph/chrV; W=$ROOT/ci-tmp/sharing; T=$W/steps.tsv
mkdir -p "$W/paf" "$W/gfa" "$W/log" "$W/tmp"
FA=$W/chrV.fa; zcat "$C/chrV.fa.gz" > "$FA"; samtools faidx "$FA"
log "chrV: $(wc -l < "$FA.fai") contigs, $(awk '{s += $2} END {print s}' "$FA.fai") bp; impg $IMPG"
# PAFs: records with both sequences among the chrV contigs
for s in fastga wfmash; do
  awk -F'\t' 'NR == FNR {c[$1] = 1; next} ($1 in c) && ($6 in c)' "$FA.fai" "$ROOT/align/yeast12/$s/none/paf/aln/alignments.paf" > "$W/paf/$s.allpairs.paf"
done
cp "$(ls "$C"/pggb/*.alignments.wfmash.paf)" "$W/paf/pggb.p75.paf"
for p in "$W"/paf/*.paf; do log "$(basename "$p"): $(wc -l < "$p") records, $(grep -cE 'CR85|IFO1802|ZP591' "$p") with S. kudriavzevii"; done
# impg graph builds: NAME|ARGS
G="$IMPG graph --sequence-files $FA --deterministic -t 16 --temp-dir $W/tmp"
cat > "$W/builds.txt" <<EOB
impg.fastga|--debug-dir $W/log/impg.fastga.debug
impg.fastga.nofilter|--no-filter --debug-dir $W/log/impg.fastga.nofilter.debug
impg.wfmash.p75|--wfmash --map-pct-identity 75 --debug-dir $W/log/impg.wfmash.p75.debug
impg.paf.fastga_allpairs|-a $W/paf/fastga.allpairs.paf --debug-dir $W/log/impg.paf.fastga_allpairs.debug
impg.paf.wfmash_allpairs|-a $W/paf/wfmash.allpairs.paf --debug-dir $W/log/impg.paf.wfmash_allpairs.debug
impg.paf.pggb_p75|-a $W/paf/pggb.p75.paf --debug-dir $W/log/impg.paf.pggb_p75.debug
impg.paf.pggb_p75.nofilter|-a $W/paf/pggb.p75.paf --no-filter
seqwish.impg.paf.pggb_p75.nofilter|-a $W/paf/pggb.p75.paf --no-filter --gfa-engine seqwish
seqwish.impg.fastga|--gfa-engine seqwish
EOB
while IFS='|' read -r n args; do
  mkdir -p "$W/log/$n.debug"
  echo "timed $T $n $G $args -g $W/gfa/$n.gfa > $W/log/$n.log 2>&1"
done < "$W/builds.txt" > "$W/cmds.sh"
export -f timed log; export T
# 3 builds at a time, 16 threads each; a failed build is logged with its exit status in steps.tsv and stops the script
xargs -P 3 -I{} bash -c 'set -euo pipefail; {}' < "$W/cmds.sh"
# seqwish 0.7.11 (the PGGB profile) on the PGGB PAF and on impg's filtered FastGA PAF, -k 23 as PGGB
for p in "$W/paf/pggb.p75.paf" "$W/log/impg.fastga.debug/filtered.paf"; do
  n=seqwish0711.$(basename "$(dirname "$p")" .debug); [ "$p" = "$W/paf/pggb.p75.paf" ] && n=seqwish0711.pggb_p75
  timed "$T" "$n" "$TOOLS/seqwish" -s "$FA" -p "$p" -k 23 -g "$W/gfa/$n.gfa" -t 16 --temp-dir "$W/tmp" > "$W/log/$n.log" 2>&1
done
cp "$(ls "$C"/pggb/*.smooth.final.gfa)" "$W/gfa/pggb.p75.final.gfa"; cp "$C/impg.gfa" "$W/gfa/impg.06graph.gfa"
for g in "$W"/gfa/*.gfa; do python3 -I "$ROOT/scripts/gfa_check.py" "$g" "$FA"; done > "$W/gfa_check.tsv" 2> "$W/log/gfa_check.log"
log "done: $(ls "$W"/gfa/*.gfa | wc -l) graphs"
