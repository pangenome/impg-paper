#!/usr/bin/env bash
# Fig. 3c, 3d and 3e data of yeast12nd (12 haplotypes) redone with impg main (built by build.sh), same commands and
# parameters as yeast235/05-region.sh, 06-graph.sh and figures/run.sh, same inputs (FASTA, PAFs, PGGB graph and VCF of
# lambda01:yeast235, md5-checked). PGGB rows of Fig. 3c-d are not redone.
# 3c: impg graph of chrV, laced graph of each PAF set (impg index, partition -o gfa, lace; the figure draws wfmash giant:0.99), node sharing (graph_var.py).
# 3d: impg gfa2vcf on the chrV graph, strict comparison with PGGB -p 75 (indel-concordance/strict-compare.sh).
# 3e: impg query -o gfa and gfa2vcf of the 5 candidate regions on the FastGA PAF (impg index first). The figure takes the counts from
# yeast235/05-region.sh. This step checks them on a second host and gives the VCFs of paper-placeholders/y4-run.sh.
# Check: impg align of the FastGA PAF with this impg, md5 against the a39d01a PAF (not used by the steps above).
# Usage: [STEPS='chrV laced region align'] [MERGE_D=25k] [W=DIR] run.sh IMPGDIR SCRIPTS [THREADS]   (on octopus07; IMPGDIR holds impg and its helper binaries,
# SCRIPTS a copy of experiments/ with a COMMIT file, MERGE_D the merge distance -d). Outputs in $W: out/ (tables for the figure) and summary.tsv.
set -euxo pipefail
export TZ=CET-1   # the laptop's zone (CET, UTC+1); octopus lacks the tzdata zone files
IMPGDIR=$1; S=$2; T=${3:-32}
S7=$(cut -d' ' -f2 "$IMPGDIR/BUILD.txt" | cut -c1-7)
W=${W:-/scratch/guarracino/tmp/impg-paper/fig3-$S7}; D=${MERGE_D:-25k}
L=lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235
A=$L/analysis/yeast12nd
P=chrV.fa.gz.d43b9fa.11fba48.719d4a5.smooth.final
REF=S288C#0
export PATH=$IMPGDIR:/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin:$PATH
export VCFWAVE=/moosefs/guarracino/tools/vcflib-b6f022c/vcfwave VCFWAVE_OPTS='-p 0,19,39,3,39,3'
STEPS=${STEPS:-chrV laced region align}
want() { [[ " $STEPS " == *" $1 "* ]]; }
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
tm() { local n=$1 t0; shift; t0=$(date +%s); "$@"; log "$n: $(($(date +%s) - t0)) s"; echo -e "$n\t$(($(date +%s) - t0))" >> "$W/times.tsv"; }
mkdir -p "$W/in" "$W/out" "$W/tmp"; cd "$W"; : >> times.tsv
export TMPDIR=$W/tmp   # bcftools sort of strict-compare.sh: /tmp of octopus07 (16 GB root disk) filled up with 32933b8
log "start run.sh: host $(hostname), $(impg --version), $(cat "$IMPGDIR/BUILD.txt"), scripts $S ($(cat "$S/COMMIT")), steps $STEPS, merge distance $D, threads $T, output $W"

# inputs of the a39d01a figure run, checked by md5
rsync -aL "$L/input/yeast12nd.fa" "$L/input/yeast12nd.fa.fai" in/
rsync -aL "$L/align/yeast12nd/fastga/none/paf/aln/alignments.paf" in/fastga.none.paf
for s in none giant_0.99 tree_5_2_0.05; do rsync -aL "$L/align/yeast12nd/wfmash/$s/paf/aln/alignments.paf" in/wfmash.$s.paf; done
rsync -a "$A/region/candidates.bed" "$A/graph/chrV/chrV.fa.gz" "$A/graph/chrV/chrV.fa.gz.fai" "$A/graph/chrV/chrV.fa.gz.gzi" "$A/graph/chrV/pggb/$P.gfa" "$A/graph/chrV/pggb/$P.S288C.vcf" in/
printf '%s  %s\n' 0697a49b18a2063053b81a545f5c1651 in/chrV.fa.gz 86271bb2804fef89cf8f38ab24ca0a7d in/$P.gfa cbe6161996d1256b20db0900e76e017c in/$P.S288C.vcf | md5sum -c
md5sum in/yeast12nd.fa in/*.paf in/candidates.bed >&2
FA=$W/in/yeast12nd.fa
log "inputs: $(wc -l < in/yeast12nd.fa.fai) contigs; PAF records $(wc -l in/*.paf | tr -s ' \n' ' '); $(wc -l < in/candidates.bed) regions"
# Fig. 3c: haplotypes that share the nodes of S288C chrV. Usage: share LABEL GRAPH OUTDIR
share() { for t in windows haplotypes; do python3 -I "$S/figures/graph_var.py" $t $1 "$2" "$REF#chrV" 100000 '#chrV(_[0-9]+)?$' > "$3/$1.$t.tsv"; done; }

# 3d and 3c: chrV impg graph, gfa2vcf, path check, strict comparison with PGGB (06-graph.sh part b)
C=$W/chrV; mkdir -p "$C"
if want chrV; then
tm chrV.graph impg graph --sequence-files in/chrV.fa.gz -g "$C/impg.gfa" --temp-dir "$C" --deterministic -t "$T" > "$C/impg.graph.log" 2>&1
REFP=$(awk -F'\t' -v h="$REF#chrV" '$1 == "P" && index($2, h) == 1 {print $2; exit}' "$C/impg.gfa")
[ -n "$REFP" ] || { log "no $REF#chrV path in $C/impg.gfa"; exit 1; }
tm chrV.gfa2vcf impg gfa2vcf -g "$C/impg.gfa" -r "$REFP" -o "$C/impg.vcf" -t "$T" > "$C/impg.gfa2vcf.log" 2>&1
log "chrV impg graph: $(awk '$1 == "S" {n++; l += length($3)} END {print n " nodes, " l " bp"}' "$C/impg.gfa"), $(grep -c '^P' "$C/impg.gfa") paths; VCF $(grep -vc '^#' "$C/impg.vcf") records"
python3 -I "$S/yeast235/gfa_check.py" "$C/impg.gfa" in/chrV.fa.gz > "$C/gfa.check.tsv" 2> "$C/gfa.check.log"
cat "$C/gfa.check.tsv" >&2
share impg "$C/impg.gfa" out
tm chrV.strict bash "$S/indel-concordance/strict-compare.sh" "$C/impg.vcf" "$C/impg.gfa" in/$P.S288C.vcf in/$P.gfa in/chrV.fa.gz "$REFP" "$C/strict" > "$C/strict.log" 2>&1
cp "$C/strict/strict.tsv" out/strict.tsv
fi

# 3c: laced graph of each PAF set (06-graph.sh part a, partition -o gfa and lace only); laced.sets.tsv: one row per set, mean = haplotypes per bp of S288C chrV
if want laced; then
mkdir "$W/laced"; echo -e 'set\tdistance\tpartitions\tpaths\tpaths_equal\tbp_without_path\tsegments\tsegment_bp\tlinks\tmean_haplotypes\tpercent_in_all' > out/laced.sets.tsv
for s in fastga.none wfmash.none wfmash.tree_5_2_0.05 wfmash.giant_0.99; do
  G=$W/laced/$s; O=$W/out/$s.paf; mkdir "$G" "$G/gfa"; mkdir -p "$O"
  tm index.$s impg index -a in/$s.paf -i "$G/$s.impg" --sequence-files "$FA" -f -t "$T" > "$G/index.log" 2>&1
  tm partition.$s.gfa impg partition -a in/$s.paf -i "$G/$s.impg" --sequence-files "$FA" -w 100000 -d $D -o gfa --separate-files --output-folder "$G/gfa" --deterministic -t "$T" > "$G/partition.gfa.log" 2>&1
  find "$G/gfa" -name '*.gfa' | sort -V > "$G/gfa.list"
  log "$s: $(wc -l < "$G/gfa.list") partition graphs"
  tm lace.$s impg lace -l "$G/gfa.list" -o "$G/laced.gfa" --compress none --sequence-files "$FA" --fill-gaps 2 --deterministic -t "$T" > "$G/lace.log" 2>&1
  python3 -I "$S/yeast235/gfa_check.py" "$G/laced.gfa" "$FA" > "$O/laced.check.tsv" 2> "$G/laced.check.log"
  share laced "$G/laced.gfa" "$O"
  awk -F'\t' -v s=$s.paf -v d=$D -v n="$(wc -l < "$G/gfa.list")" 'FNR == 1 {f++; next} f == 1 {c = $5 "\t" $8 "\t" $10 "\t" $2 "\t" $3 "\t" $4} f == 2 {for (i = 5; i <= NF; i++) {t += $i; m += (i - 4) * $i}; a += $NF}
    END {printf "%s\t%s\t%d\t%s\t%.2f\t%.1f\n", s, d, n, c, m / t, 100 * a / t}' "$O/laced.check.tsv" "$O/laced.windows.tsv" >> out/laced.sets.tsv
  log "$(tail -1 out/laced.sets.tsv | tr '\t' ' ')"
done
fi

# 3e: region graphs and VCFs on the FastGA PAF (05-region.sh, query -o gfa and gfa2vcf only)
if want region; then
R=$W/region; mkdir -p "$R"
tm index.fastga impg index -a in/fastga.none.paf -i "$R/fastga.impg" --sequence-files "$FA" -f -t "$T" > "$R/index.log" 2>&1
while IFS=$'\t' read -r ctg a b name gs ge <&5; do
  p=$R/$name
  tm region.$name.gfa impg query -a in/fastga.none.paf -i "$R/fastga.impg" --sequence-files "$FA" -r "$ctg:$a-$b" -d $D -o gfa --deterministic --force-large-region -O "$p" -t "$T" > "$p.gfa.log" 2>&1
  refpath=$(awk -F'\t' -v h="$REF#" '$1 == "P" && index($2, h) == 1 {print $2; exit}' "$p.gfa")
  [ -n "$refpath" ] || { log "$name: no $REF path in $p.gfa"; exit 1; }
  tm region.$name.gfa2vcf impg gfa2vcf -g "$p.gfa" -r "$refpath" -o "$p.vcf" -t "$T" > "$p.vcf.log" 2>&1
  log "$name $ctg:$a-$b: GFA $(grep -c '^S' "$p.gfa") segments, $(grep -c '^P' "$p.gfa") paths, VCF $(grep -vc '^#' "$p.vcf") records on $refpath"
done 5< in/candidates.bed
# vcf_types of yeast235/region_summary.py: per ALT allele, snv (1 bp vs 1 bp), indel (one side 1 bp), other
python3 -I - "$R" in/candidates.bed > out/regions.vcf.tsv <<'PY'
import collections, sys
R, bed = sys.argv[1:3]
print('input\tcandidate\tgfa_S\tgfa_bp\tgfa_L\tgfa_P\tvcf_snv\tvcf_indel\tvcf_other')
for line in open(bed):
    name = line.split('\t')[3]
    g = collections.Counter()
    for l in open(f'{R}/{name}.gfa'):
        if l[0] == 'S': g['S'] += 1; g['bp'] += len(l.split('\t')[2].rstrip('\n'))
        elif l[0] in 'LP': g[l[0]] += 1
    n = collections.Counter()
    for l in open(f'{R}/{name}.vcf'):
        if l.startswith('#'): continue
        f = l.split('\t')
        for alt in f[4].split(','): n['snv' if len(f[3]) == len(alt) == 1 else 'indel' if (len(f[3]) == 1 or len(alt) == 1) else 'other'] += 1
    print('\t'.join(map(str, ['fastga.none.paf', name, g['S'], g['bp'], g['L'], g['P'], n['snv'], n['indel'], n['other']])))
PY
cat out/regions.vcf.tsv >&2
fi

# check: does this impg align give the same FastGA PAF as a39d01a? (02-align.sh command, paf format)
if want align; then
tm align.check impg align --sequence-files "$FA" --format paf --aligner fastga --sparsify none -o "$W/align/aln" --temp-dir "$W/tmp" -t "$T" -v 2 > "$W/align.log" 2>&1
printf 'paf\trecords\tmd5\na39d01a\t%s\t%s\n%s\t%s\t%s\n' "$(wc -l < in/fastga.none.paf)" "$(md5sum < in/fastga.none.paf | cut -c1-12)" "$S7" \
  "$(wc -l < "$W/align/aln/alignments.paf")" "$(md5sum < "$W/align/aln/alignments.paf" | cut -c1-12)" > out/align.check.tsv
cat out/align.check.tsv >&2
fi
printf 'impg\tbuild\tscripts\n%s\t%s\t%s\n' "$(impg --version | tr ' ' '_')" "$(cut -d' ' -f2 "$IMPGDIR/BUILD.txt" | cut -c1-9)" "$(cat "$S/COMMIT")" > out/summary.tsv
cp times.tsv out/
log "end run.sh"
