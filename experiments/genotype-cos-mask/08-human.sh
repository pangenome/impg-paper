#!/usr/bin/env bash
# Human holdout, run once with the final design: one CMRG region, the 5 pilot samples, the impg graph path of
# genotype-human/05-graph-region.sh on its graph (read only), with the read alignment redone because 05/05b deleted the
# GAFs: bwa-mem2 2.2.1 index + mem -p -h 10000 -c 500 on the graph's path sequences, gfainject --alt-hits 10000 (COSIGT
# containers), impg project --graph-contribution-model length-normalized --weight-queries, then impg genotype cos twice:
# --node-mask none (base) and the default --node-mask repeat (mask). Writes $W/human/REGION/SAMPLE.{base,mask}.cos.tsv,
# steps.tsv (wall s, peak RSS KiB per step) and done; GAF, projection and bwa index are deleted after the calls (disk).
# Usage: 08-human.sh IMPG CHR START END   (lambda01, one thread)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
BIN=$1; C=$2; ST=$3; EN=$4; r=${C}_${ST}_${EN}
PILOT="HG00438 HG00621 HG00673 HG00733 HG00735"; R=$GH/cosigt-run/results; g=$GH/graph/$r; D=$W/human/$r
BWA=$CS/4d9857c95df2fc38b7fb5cb19dfa44be.simg; GFI=$CS/1655442057f25b4c19bee3ecfa4e4b76.simg
mkdir -p "$D"; cd "$D"; rm -f done; [ -s "$g/done" ]
T=$D/steps.tsv; : > "$T"
step() { local n=$1 tf; shift; tf=$(mktemp -p "$D"); local rc=0; /usr/bin/time -f '%e\t%M' -o "$tf" bash -c "$*" || rc=$?; printf '%s\t%s\t%s\t%s\n' "$r" "$n" "$rc" "$(tail -1 "$tf")" >> "$T"; rm -f "$tf"; return "$rc"; }
TP=$(awk -v c="grch38#1#$C:" '$1 == "P" && index($2, c) == 1 {print $2}' "$g/g.gfa")
[ "$(printf '%s\n' "$TP" | grep -c .)" = 1 ] || { log "$r: expected 1 GRCh38 path in g.gfa, found: $TP"; exit 1; }
log "start human holdout $r: $BIN ($("$BIN" --version)), target path $TP"
ln -sfn "$g/paths.fa" paths.fa
step bwa_index "apptainer exec -B '$ROOT' '$BWA' bwa-mem2 index -p idx paths.fa > bwa_index.log 2>&1"
for s in $PILOT; do
  m=$R/samtools/fasta/$s/$C/$r/$r.mapped.fasta.gz; u=$R/kfilt/$s/$C/$r/$r.unmapped.fasta.gz
  [ -s "$m" ] && [ -e "$u" ] || { log "$r $s: COSIGT read files missing ($m, $u)"; exit 1; }
  step "$s.bwa_gfainject" "set -o pipefail; zcat '$m' '$u' | apptainer exec -B '$ROOT' '$BWA' bwa-mem2 mem -t 1 -p -h 10000 -c 500 idx /dev/stdin 2> $s.bwa.log | apptainer exec -B '$ROOT' '$GFI' gfainject --gfa '$g/g.gfa' --sam - --alt-hits 10000 > $s.gaf 2> $s.gfainject.log"
  if [ ! -s "$s.gaf" ]; then : > "$s.base.cos.tsv"; : > "$s.mask.cos.tsv"; log "$r $s: 0 GAF records, NO_CALL"; continue; fi
  step "$s.project" "'$BIN' project --gfa '$g/g.gfa' --gaf $s.gaf --graph-contribution-model length-normalized --weight-queries -O $s.proj -t 1 > $s.project.log 2>&1"
  for k in base mask; do
    o=""; [ $k = base ] && o="--node-mask none"
    step "$s.cos_$k" "'$BIN' genotype cos --graph '$g/g.gfa' --proj $s.proj --ploidy 2 --top-n 1 --graph-contribution-model length-normalized --target-path '$TP' $o -t 1 > $s.$k.cos.tsv 2> $s.$k.cos.log"
  done
  log "$r $s: $(wc -l < $s.gaf) GAF records; base $(grep -v '^#' $s.base.cos.tsv | cut -f9); mask $(grep -v '^#' $s.mask.cos.tsv | cut -f9); $(grep -h 'node mask' $s.mask.cos.log | sed 's/.*genotype\] //')"
  rm -r "$s.proj" "$s.gaf"
done
rm -f idx.* paths.fa
echo 0 > done
log "end human holdout $r"
