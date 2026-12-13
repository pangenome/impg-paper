#!/usr/bin/env bash
# chrV impg VCF of the 176-haplotype set (scrap135-outgroups.fa), as yeast235/06-graph.sh part b makes it: impg graph,
# then impg gfa2vcf on the S288C#0#chrV path. impg 77172f9 (main b271cb8 with povu b9ac5d6 from #434, plus seqwish
# cce5ba4 of impg#438: earlier builds can hang in the seqwish phase-1 BFS, as our 14b4840 run did on octopus02 for 21 min).
# Usage: IMPG=... FA=... D=... 13-y176-chrV.sh   (on lambda01)
set -euxo pipefail
export TZ=MST7
D=${D:-/scratch/guarracino/tmp/impg-paper/indels}; C=${C:-$D/y176/chrV}; mkdir -p "$C"
GRAPH_OPTS=${GRAPH_OPTS:-}   # extra impg graph options, e.g. --target-poa-length 700 (one smoothing pass)
IMPG=${IMPG:-$D/bin/impg-77172f9/target/release/impg}; FA=${FA:-/mnt/nvme3n1/guarracino/impg-paper/yeast235/input/scrap135-outgroups.fa}
TOOLS=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin; export PATH=$TOOLS:$PATH
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time; THREADS=${THREADS:-32}
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
log "start 13-y176-chrV: $FA (sha256 $(cut -c1-12 "$FA.sha256")), impg $IMPG ($("$IMPG" --version)), threads $THREADS, graph options '$GRAPH_OPTS', output $C"
grep -P '#chrV(_\d+)?\t' "$FA.fai" | cut -f1 > "$C/contigs.txt"
samtools faidx "$FA" -r "$C/contigs.txt" | bgzip -@ 8 > "$C/chrV.fa.gz"; samtools faidx "$C/chrV.fa.gz"
log "chrV: $(wc -l < "$C/contigs.txt") contigs of $(cut -d'#' -f1,2 "$C/contigs.txt" | sort -u | wc -l) haplotypes, $(awk '{s += $2} END {print s}' "$C/chrV.fa.gz.fai") bp"
$TIME -f '%e\t%M' -o "$C/graph.time" "$IMPG" graph --sequence-files "$C/chrV.fa.gz" -g "$C/impg.gfa" --temp-dir "$C" --deterministic -t "$THREADS" $GRAPH_OPTS > "$C/impg.graph.log" 2>&1
log "impg graph: $(tr '\t' ' ' < "$C/graph.time") (s, peak kB), $(grep -c '^S' "$C/impg.gfa") nodes"
REFP=$(awk -F'\t' '$1 == "P" && index($2, "S288C#0#chrV") == 1 {print $2; exit}' "$C/impg.gfa")
[ -n "$REFP" ] || { log "no S288C#0#chrV path in $C/impg.gfa"; exit 1; }
$TIME -f '%e\t%M' -o "$C/vcf.time" "$IMPG" gfa2vcf -g "$C/impg.gfa" -r "$REFP" -o "$C/impg.vcf" -t "$THREADS" > "$C/impg.gfa2vcf.log" 2>&1
bcftools view -i 'LV=0' "$C/impg.vcf" -Ov -o "$C/impg.lv0.vcf"
log "impg gfa2vcf: $(tr '\t' ' ' < "$C/vcf.time"), $(grep -vc '^#' "$C/impg.vcf") records, $(grep -vc '^#' "$C/impg.lv0.vcf") at LV=0"
log "end 13-y176-chrV"
