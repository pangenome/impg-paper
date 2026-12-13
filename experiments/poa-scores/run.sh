#!/usr/bin/env bash
# Build one chromosome graph with one POA scoring (impg graph, pggb engine, FastGA PAF given), write its VCF with impg
# gfa2vcf (povu bf2630b), compare it with PGGB and minimap2 (strict-compare.sh) and classify impg-only indels
# (04-classify.sh), both from the frozen indel-concordance copy in $R/ic. Only --poa-scoring changes between runs.
# Usage: [R=root] [IMPGDIR=dir with impg] [GRAPH_ONLY=1] run.sh SCORES CHR [THREADS]   (on octopus02; inputs in $R/CHR/in from prep.sh; default impg $D/bin/impg14)
set -euxo pipefail
export TZ=MST7   # MST (UTC-7), the laptop's zone; octopus lacks tzdata
S=$1; CHR=$2; T=${3:-24}
D=/scratch/guarracino/tmp/impg-paper/indels; R=${R:-$D/poa-scores}; I=$R/$CHR/in; P=$R/$CHR/${S//,/_}
export PATH=${IMPGDIR:-$D/bin/impg14}:/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin:$PATH
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
for f in $CHR.fa.gz $CHR.fa.gz.fai $CHR.fa.gz.gzi aln.paf pggb.final.gfa pggb.final.S288C.vcf; do [ -s "$I/$f" ] || { log "missing $I/$f"; exit 1; }; done
rm -rf "$P"; mkdir -p "$P"; cd "$P"
log "start run.sh: $(impg --version), scores $S, $CHR, threads $T, PAF $I/aln.paf ($(wc -l < "$I/aln.paf") records), scripts $(cat "$R/ic/COMMIT"), output $P"
t0=$(date +%s.%N)
impg graph --sequence-files "$I/$CHR.fa.gz" -a "$I/aln.paf" --gfa-engine pggb --poa-scoring "$S" -g impg.gfa \
  --temp-dir "$P" --deterministic -t "$T" > graph.log 2>&1
t1=$(date +%s.%N)
sm=$(awk '/Seqwish done/ {for (i = 1; i <= NF; i++) if ($i ~ /^[0-9.]+s$/) a = substr($i, 1, length($i) - 1)} /Smoothing done/ {for (i = 1; i <= NF; i++) if ($i ~ /^[0-9.]+s$/) b = substr($i, 1, length($i) - 1)} END {if (a == "" || b == "") exit 1; printf "%.1f", b - a}' graph.log)
read -r nodes bp < <(awk '$1 == "S" {n++; L += length($3)} END {print n, L}' impg.gfa)
printf 'scores\tchr\tthreads\tgraph_wall_s\tsmoothing_s\tnodes\tbp\tgfa_md5\n%s\t%s\t%s\t%.1f\t%s\t%s\t%s\t%s\n' "$S" "$CHR" "$T" "$(awk -v a="$t0" -v b="$t1" "BEGIN {print b - a}")" "$sm" "$nodes" "$bp" "$(md5sum < impg.gfa | cut -c1-8)" > graph.tsv
log "graph: $(tail -1 graph.tsv)"
[ -z "${GRAPH_ONLY:-}" ] || { log "GRAPH_ONLY set: VCF stage left to vcf-povu.sh"; exit 0; }
REFP=$(awk -F'\t' -v h="S288C#0#$CHR" '$1 == "P" && $2 == h {print $2}' impg.gfa)
[ -n "$REFP" ] || { log "no S288C#0#$CHR path in impg.gfa"; exit 1; }
impg gfa2vcf -g impg.gfa -r "$REFP" -o impg.vcf -t "$T" > gfa2vcf.log 2>&1
log "VCF: $(grep -vc '^#' impg.vcf) records"
bash "$R/ic/strict-compare.sh" impg.vcf impg.gfa "$I/pggb.final.S288C.vcf" "$I/pggb.final.gfa" "$I/$CHR.fa.gz" "$REFP" "$P/strict" > strict.log 2>&1
D=$P/strict bash "$R/ic/04-classify.sh" > classify.log 2>&1
cat graph.tsv strict/strict.tsv strict/cls/impg_only.counts.tsv strict/hap/impg.hapcounts.tsv >&2
log "end run.sh"
