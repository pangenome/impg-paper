#!/usr/bin/env bash
# Are the indels that impg 32933b8 (POA 2,4,6,2,24,1) no longer calls in the Fig. 3e region graphs real? For each region, the
# gfa2vcf VCFs of the graphs of 22-region-bisect.sh with the default (32933b8.all) and with --poa-scoring 5,4,6,2,24,1
# (32933b8.poa5) both go through strict-compare.sh (vcfwave + bcftools norm, minimap2 -x asm20 calls of each region sequence
# against the S288C region, rtg vcfeval per haplotype), once with each graph in the impg slot, so the "ti" rows of the two runs
# give precision and recall of each graph against minimap2 on the same bases. ':' in path names becomes '_' (samtools regions).
# Usage: [REGIONS='ENA ACT1 CUP1 MAL1'] 23-region-truth.sh SCRIPTDIR   (on octopus11, after 22-region-bisect.sh). Output: $W/truth/truth.tsv
set -euxo pipefail
export TZ=CET-1
S=$(readlink -f "$1"); REGIONS=${REGIONS:-ENA ACT1 CUP1 MAL1}; SKIP_DONE=${SKIP_DONE:-1}
W=/scratch/guarracino/tmp/impg-paper/bisect-region; G=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin
export PATH=$G:$PATH VCFWAVE=/moosefs/guarracino/tools/vcflib-b6f022c/vcfwave VCFWAVE_OPTS='-p 0,19,39,3,39,3'
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
O=$W/truth; mkdir -p "$O"; cd "$O"   # SKIP_DONE=1 (default) keeps the runs with a strict.tsv
log "start 23-region-truth: regions $REGIONS, vcfwave $VCFWAVE"
for r in $REGIONS; do
  mkdir -p "$r"
  for g in 32933b8.all 32933b8.poa5; do
    sed '/^P/ s/:/_/g' "$W/$g/$r.gfa" > "$r/$g.gfa"
    sed '/^#CHROM/! s/^\([^#][^\t]*\):/\1_/; /^##contig/ s/:/_/' "$W/$g/$r.gfa2vcf.vcf" > "$r/$g.vcf"
    python3 -I -c 'import sys; S = {}; P = []
for l in open(sys.argv[1]):
    f = l.rstrip("\n").split("\t")
    if f[0] == "S": S[f[1]] = f[2]
    elif f[0] == "P": P.append((f[1], f[2]))
rc = str.maketrans("ACGTNacgtn", "TGCAntgcan")
for n, w in sorted(P): print(">" + n); print("".join(S[x[:-1]] if x[-1] == "+" else S[x[:-1]].translate(rc)[::-1] for x in w.split(",")))' "$r/$g.gfa" > "$r/$g.fa"
  done
  cmp "$r/32933b8.all.fa" "$r/32933b8.poa5.fa"   # both graphs embed the same sequences
  bgzip -c "$r/32933b8.all.fa" > "$r/seqs.fa.gz"; samtools faidx "$r/seqs.fa.gz"
  ref=$(grep -m1 '^##contig' "$r/32933b8.all.vcf" | sed 's/.*ID=\([^,]*\),.*/\1/'); log "$r: $(wc -l < "$r/seqs.fa.gz.fai") sequences, reference $ref"
  for a in all poa5; do
    b=$([ $a = all ] && echo poa5 || echo all)
    # phases of the graph in the PGGB slot as 03-hapeval.sh takes them for impg: one per path (S288C has 2 paths in ENA)
    [ "$SKIP_DONE" = 1 ] && [ -s "$r/sc.$a/strict.tsv" ] && { log "$r $a: strict.tsv exists, kept"; continue; }
    PGGB_PH=$(grep '^P' "$r/32933b8.$b.gfa" | cut -f2 | awk -F'#' '{p[$1] = p[$1] (p[$1] ? "," : "") $1 "#" $2} END {for (s in p) printf "%s=%s;", s, p[s]}') \
    bash "$S/strict-compare.sh" "$r/32933b8.$a.vcf" "$r/32933b8.$a.gfa" "$r/32933b8.$b.vcf" "$r/32933b8.$b.gfa" "$r/seqs.fa.gz" "$ref" "$r/sc.$a" > "$r/sc.$a.log" 2>&1
  done
done
{ printf 'region\tpoa_scoring\tlevel\ttype\tbase_tp\tcall_tp\tfp\tfn\tprecision\trecall\n'
  for r in $REGIONS; do for a in all poa5; do
    s=$([ $a = all ] && echo 2,4,6,2,24,1 || echo 5,4,6,2,24,1)
    awk -F'\t' -v r=$r -v s=$s 'BEGIN {OFS = "\t"} /^level\ttype\tbase_tp/ {h = 1; next} h && $1 == "ti" {print r, s, $0}' "$r/sc.$a/strict.tsv"
  done; done; } > truth.tsv
column -t truth.tsv >&2
log "end 23-region-truth"
