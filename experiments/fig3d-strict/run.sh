#!/usr/bin/env bash
# Fig. 3d data: impg chrV graph of yeast12nd (12 haplotypes) with impg main 4c9ab4f, compared with the PGGB -p 75 graph of the
# a39d01a figure run by the strict comparison (experiments/indel-concordance/strict-compare.sh, vcfwave b6f022c -p 0,19,39,3,39,3).
# The impg commands are those of yeast235/06-graph.sh part b (impg graph with defaults, then impg gfa2vcf -r S288C#0#chrV).
# Usage: run.sh IMPGDIR SCRIPTS [THREADS]   (on octopus02; IMPGDIR holds impg and its helper binaries, SCRIPTS a frozen copy of
# experiments/ with a COMMIT file). Output: $W/strict/strict.tsv and $W/summary.tsv.
set -euxo pipefail
export TZ=CET-1   # the laptop's zone (CET, UTC+1); octopus lacks the tzdata zone files
IMPGDIR=$1; S=$2; T=${3:-32}
W=/scratch/guarracino/tmp/impg-paper/fig3d-4c9ab4f
L=lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/analysis/yeast12nd/graph/chrV
P=chrV.fa.gz.d43b9fa.11fba48.719d4a5.smooth.final
export PATH=$IMPGDIR:/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin:$PATH
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p "$W/in"; cd "$W"
log "start run.sh: host $(hostname), $(impg --version), $(cat "$IMPGDIR/BUILD.txt"), scripts $S ($(cat "$S/COMMIT")), threads $T, output $W"
# inputs of the a39d01a figure run (the PGGB graph and VCF behind the old Fig. 3d), checked by md5
rsync -a "$L/chrV.fa.gz" "$L/chrV.fa.gz.fai" "$L/chrV.fa.gz.gzi" "$L/pggb/$P.gfa" "$L/pggb/$P.S288C.vcf" in/
printf '%s  %s\n' 0697a49b18a2063053b81a545f5c1651 in/chrV.fa.gz 86271bb2804fef89cf8f38ab24ca0a7d in/$P.gfa cbe6161996d1256b20db0900e76e017c in/$P.S288C.vcf | md5sum -c
log "inputs: $(wc -l < in/chrV.fa.gz.fai) contigs, $(awk '{s += $2} END {print s}' in/chrV.fa.gz.fai) bp; PGGB VCF $(grep -vc '^#' in/$P.S288C.vcf) records"
t0=$(date +%s)
impg graph --sequence-files in/chrV.fa.gz -g impg.gfa --temp-dir "$W" --deterministic -t "$T" > impg.graph.log 2>&1
t1=$(date +%s)
REFP=$(awk -F'\t' '$1 == "P" && index($2, "S288C#0#chrV") == 1 {print $2; exit}' impg.gfa)
[ -n "$REFP" ] || { log "no S288C#0#chrV path in impg.gfa"; exit 1; }
impg gfa2vcf -g impg.gfa -r "$REFP" -o impg.vcf -t "$T" > impg.gfa2vcf.log 2>&1
t2=$(date +%s)
read -r nodes bp < <(awk '$1 == "S" {n++; l += length($3)} END {print n, l}' impg.gfa)
log "impg graph $((t1 - t0)) s: $nodes nodes, $bp bp, $(grep -c '^P' impg.gfa) paths; gfa2vcf $((t2 - t1)) s: $(grep -vc '^#' impg.vcf) records, LV=0 $(grep -v '^#' impg.vcf | grep -c 'LV=0')"
grep -i 'poa' impg.graph.log | head -5 >&2
python3 -I "$S/yeast235/gfa_check.py" impg.gfa in/chrV.fa.gz > gfa.check.tsv 2> gfa.check.log
cat gfa.check.tsv >&2
VCFWAVE_OPTS='-p 0,19,39,3,39,3' bash "$S/indel-concordance/strict-compare.sh" impg.vcf impg.gfa in/$P.S288C.vcf in/$P.gfa in/chrV.fa.gz "$REFP" "$W/strict" > strict.log 2>&1
printf 'impg\tbuild\tscripts\tgraph_s\tgfa2vcf_s\tnodes\tbp\tvcf_records\tgfa_md5\tvcf_md5\n%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
  "$(impg --version | tr ' ' '_')" "$(cut -d' ' -f2 "$IMPGDIR/BUILD.txt" | cut -c1-9)" "$(cat "$S/COMMIT")" $((t1 - t0)) $((t2 - t1)) "$nodes" "$bp" \
  "$(grep -vc '^#' impg.vcf)" "$(md5sum < impg.gfa | cut -c1-12)" "$(md5sum < impg.vcf | cut -c1-12)" > summary.tsv
cat summary.tsv strict/strict.tsv >&2
log "end run.sh"
