#!/usr/bin/env bash
# Yeast "graph.cosigt": COSIGT's own genotyper on the impg yeast region graphs and GAFs of the genotype-genes graph path,
# with COSIGT 4b345e6's rules and containers, as genotype-human/05b-graph-cosigt.sh: odgi build/view/paths -H, panplexity
# -t auto -k 16 -w 100 -d 100 --complexity linguistic, coverage_outliers.r, gafpack --len-scale --weight-queries, cosigt
# --ploidy 2 -m mask. Also writes the masked node names (panplexity.nodes.txt, cosigt.nodes.txt) for the impg file: rule.
# Then mosaic (05-cosigt-mosaic.py) and score A. Writes $W/yeast/graph.cosigt/<region>/ and done.
# Usage: 02-yeast-cosigt.sh CORES   (lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
CORES=$1; N=$(taskset -c "$CORES" nproc); O=$W/yeast/graph.cosigt; mkdir -p "$O"
ODGI=$CS/0e337caa17af96219156ee4b1ba6847f.simg; PPX=$CS/ec62fef5627f396a3977745ecc7a5e05.simg; RENV=$CS/c1b4ea4c06154a066163ddf71077e600.simg
GP=$CS/36af7b39399e1547e8f9d9d3f88a9754.simg; CO=$CS/0cf15af56abe0fe13162f167347f4640.simg
export ODGI PPX RENV GP CO GG O G S SAMPLES ROOT
log "start yeast graph.cosigt: $(wc -l < "$BED") regions, $N lanes on $CORES"
cut -f1-3 "$BED" | taskset -c "$CORES" xargs -P "$N" -L 1 bash -c '
  set -euo pipefail; r=$0_$1_$2; g=$GG/graph/all/$r; d=$O/$r; mkdir -p "$d"; cd "$d"; [ -f "$g/done" ]
  [ -f done ] && exit 0
  ax() { apptainer exec -B "$ROOT" "$@"; }
  ax "$ODGI" bash -c "set -euo pipefail; odgi build -g $g/g.gfa -o g.og; odgi view -i g.og -g | gzip > g.gfa.gz; odgi paths -i g.og -H | cut -f 1,4- | gzip > paths.tsv.gz" > odgi.log 2>&1
  zgrep "^S" g.gfa.gz | awk "{print(\"node.\"\$2, length(\$3))}" OFS="\t" > node.length.tsv
  cmp <(grep "^S" "$g/g.gfa" | cut -f2,3 | sort) <(zgrep "^S" g.gfa.gz | cut -f2,3 | sort) || { echo "$r: odgi changed node ids or sequences" >&2; exit 1; }
  ax "$PPX" panplexity --input-gfa g.gfa.gz -t auto -k 16 -w 100 -d 100 --complexity linguistic -m panplexity.mask.tsv --threads 1 > panplexity.log 2>&1
  ax "$RENV" Rscript "$G/cosigt/cosigt_smk/workflow/scripts/coverage_outliers.r" paths.tsv.gz "$d/g" node.length.tsv panplexity.mask.tsv > filter_nodes.log 2>&1
  [ -s g.mask.tsv ] || { echo "$r: coverage_outliers.r wrote no g.mask.tsv" >&2; exit 1; }
  # node names masked by panplexity (mask lines follow the S lines of g.gfa.gz) and by the final COSIGT mask (lines follow numeric node ids)
  paste <(cut -f1 node.length.tsv) panplexity.mask.tsv | awk "\$2 == 0 {sub(/^node\./, \"\", \$1); print \$1}" > panplexity.nodes.txt
  paste <(cut -f1 node.length.tsv | sed "s/^node\.//" | sort -n) g.mask.tsv | awk "\$2 == 0 {print \$1}" > cosigt.nodes.txt
  for s in $SAMPLES; do
    if [ ! -s "$g/$s.gaf" ]; then echo "$r $s: no GAF, NO_CALL" >&2; continue; fi
    ax "$GP" gafpack --gfa g.gfa.gz --gaf "$g/$s.gaf" --len-scale --weight-queries | gzip > $s.gafpack.gz
    ax "$CO" cosigt -p paths.tsv.gz -g $s.gafpack.gz -m g.mask.tsv -o "$d/$s/$r" -i $s --ploidy 2 > $s.cosigt.log 2>&1
  done
  rm -f g.og
  printf "%s\t%s\t%s\t%s\n" "$r" "$(wc -l < node.length.tsv)" "$(wc -l < panplexity.nodes.txt)" "$(wc -l < cosigt.nodes.txt)" > nodes.tsv
  echo 0 > done'
cat "$O"/*/nodes.tsv > "$O/nodes.tsv"
log "graph.cosigt done: $(ls "$O"/*/done | wc -l) regions; nodes, panplexity-masked, COSIGT-masked summed: $(awk -F"\t" "{n+=\$2; p+=\$3; c+=\$4} END {print n, p, c}" "$O/nodes.tsv")"
mkdir -p "$O/mosaic"; spec=""
for s in $SAMPLES; do
  python3 -I "$S/05-cosigt-mosaic.py" "$O" "$BED" "$s" > "$O/mosaic/$s.tsv" 2> "$O/mosaic/$s.log"
  log "graph.cosigt $s: $(tail -1 "$O/mosaic/$s.log")"
  spec+="$s=$O/mosaic/$s.tsv=$(truth_of "$s") "
done
taskset -c "$CORES" python3 -I "$G/scripts/genotype_score.py" "$IMPG" "$Y/eval/aln/alignments.paf" "$Y/eval/eval.impg" "$Y/eval.fa" "$Y/panel.haplotypes.txt" "$O/A" "$spec" > "$O/A.log" 2>&1
python3 -I "$S/03-summary.py" "graph.cosigt=$O" >&2
echo 0 > "$O/done.all"
log "end yeast graph.cosigt"
