#!/usr/bin/env bash
# Does impg's POA scoring make the smoothing gap pairs? Rebuild the chrV graph from the same FastGA PAF with PGGB's
# smoothxg scores (poa-params 1,4,6,2,26,1 in the PGGB params.yml) instead of impg's default 5,4,6,2,24,1, write its VCF
# with impg gfa2vcf (as the baseline impg.vcf), run strict-compare.sh and 04-classify.sh, and count the gap pairs.
# With PAF (env) set, the graph is built from that PAF instead (07-tp-realign.sh tp.affine.paf: FastGA tracepoints, gap-affine
# CIGARs), into $D/paf-NAME (NAME env), so the same steps measure the effect of the alignment CIGARs.
# Usage: [S=scores] [PAF=file NAME=name] 08-poa-scoring.sh   (on octopus02, after 06-gap-source.sh; impg 14b4840 binaries in $D/bin/impg14)
set -euxo pipefail
export TZ=MST7   # MST (UTC-7)
D=${D:-/scratch/guarracino/tmp/impg-paper/indels}; X=$(dirname "$(readlink -f "$0")")
export PATH=$D/bin/impg14:/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin:$PATH
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
S=${S:-1,4,6,2,26,1}; P=$D/poa-${S//,/_}
if [ -n "${PAF:-}" ]; then P=$D/paf-$NAME; else PAF=$D/gap/aln/alignments.paf; fi
mkdir -p "$P"; cd "$P"
log "start 08-poa-scoring: $(impg --version), scores $S, PAF $PAF, output $P"
impg graph --sequence-files "$D/in/chrV.fa.gz" -a "$PAF" --gfa-engine pggb --poa-scoring "$S" -g impg.gfa \
  --temp-dir "$P" --deterministic -t 24 > graph.log 2>&1
log "graph: $(awk '$1 == "S" {n++; L += length($3)} END {print n " nodes, " L " bp"}' impg.gfa)"
impg gfa2vcf -g impg.gfa -r 'S288C#0#chrV' -o impg.vcf -t 24 > gfa2vcf.log 2>&1
log "VCF: $(grep -vc '^#' impg.vcf) records"
bash "$X/strict-compare.sh" impg.vcf impg.gfa "$D"/in/*.final.S288C.vcf "$D"/in/*.final.gfa "$D/in/chrV.fa.gz" 'S288C#0#chrV' "$P/strict" > strict.log 2>&1
D=$P/strict bash "$X/04-classify.sh" > classify.log 2>&1
cat "$P/strict/strict.tsv" "$P/strict/cls/impg_only.counts.tsv" >&2
log "end 08-poa-scoring"
