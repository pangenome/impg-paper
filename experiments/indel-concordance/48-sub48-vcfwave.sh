#!/usr/bin/env bash
# Step 06 vcfwave memory on sub48 chrV (48 haplotypes of scrap135-outgroups.fa, fastga-tempdisk/00-subset.sh): impg graph
# --deterministic and gfa2vcf as 13-y176-chrV.sh, then 47-y176-vcfwave.sh (b118a9b vs b6f022c, LV=0 and vcfbub inputs).
# Logs load average and used memory every 60 s to OUT/load.log.
# STEPS (env, default 'graph wave'): graph alone on the host with the impg build, wave alone (OUT/impg.vcf copied) on an idle node.
# Usage: 48-sub48-vcfwave.sh HAPS.tsv FA IMPG OUT OLD_VCFWAVE NEW_VCFWAVE   (on an idle octopus node)
set -euxo pipefail
export TZ=CET-1
STEPS=${STEPS:-graph wave}; H=$(readlink -f "$1"); FA=$2; IMPG=$3; O=$4; OLD=$5; NEW=$6; X=$(dirname "$(readlink -f "$0")"); THREADS=24
export PATH=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin:$PATH
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p "$O"; cd "$O"
( while :; do echo "$(date +%T) $(cut -d' ' -f1-3 /proc/loadavg) $(free -g | awk '/Mem/ {print $3}')" >> load.log; sleep 60; done ) &
SAMPLER=$!; trap 'kill $SAMPLER' EXIT
log "start 48-sub48-vcfwave: host $(hostname), haplotypes $H ($(tail -n +2 "$H" | wc -l)), FASTA $FA, impg $IMPG ($("$IMPG" --version)), steps $STEPS, threads $THREADS"
if [[ " $STEPS " == *" graph "* ]]; then
tail -n +2 "$H" | cut -f1 > haps.txt
awk -F'\t' 'NR == FNR {k[$1]; next} {split($1, a, "#"); if ((a[1] "#" a[2]) in k && a[3] ~ /^chrV(_[0-9]+)?$/) print $1}' haps.txt "$FA.fai" > contigs.txt
samtools faidx "$FA" -r contigs.txt | bgzip -@ 8 > chrV.fa.gz; samtools faidx chrV.fa.gz
log "chrV: $(wc -l < contigs.txt) contigs of $(cut -d'#' -f1,2 contigs.txt | sort -u | wc -l) haplotypes, $(awk '{s += $2} END {print s}' chrV.fa.gz.fai) bp"
$TIME -f '%e\t%M' -o graph.time "$IMPG" graph --sequence-files chrV.fa.gz -g impg.gfa --temp-dir "$O" --deterministic -t $THREADS > impg.graph.log 2>&1
log "impg graph: $(tr '\t' ' ' < graph.time) (s, peak kB), $(grep -c '^S' impg.gfa) nodes"
REFP=$(awk -F'\t' '$1 == "P" && index($2, "S288C#0#chrV") == 1 {print $2; exit}' impg.gfa)
[ -n "$REFP" ] || { log "no S288C#0#chrV path"; exit 1; }
$TIME -f '%e\t%M' -o vcf.time "$IMPG" gfa2vcf -g impg.gfa -r "$REFP" -o impg.vcf -t $THREADS > impg.gfa2vcf.log 2>&1
log "impg gfa2vcf: $(tr '\t' ' ' < vcf.time), $(grep -vc '^#' impg.vcf) records"
fi
[[ " $STEPS " != *" wave "* ]] || bash "$X/47-y176-vcfwave.sh" impg.vcf "$O/wave" "$OLD" "$NEW" 300 180
log "end 48-sub48-vcfwave"
