#!/usr/bin/env bash
# impg PR #461 (--node-weight sqrt-idf default) binary, built on lambda01 at 4e907df, in the Ubuntu sandbox of the holdout runs.
#   holdout TOOL CPUS  on the node of TOOL (tux07 impgd, tux09 impgw): default cos (no --node-weight) on the packs of 75-idf-run.sh,
#                      15 samples x 326 regions; call rows compared with the prototype's sqrt-idf calls -> $I/pr/TOOL.check.tsv
#   cosigtgraph CPUS   tux09: COSIGT's own PGGB graphs and gafpack coverage of the 5 pilot samples (as 21-cosigt-mode.sh gafpack), default
#                      cos and --node-weight none; pairs compared with COSIGT's calls (lambda01 cosigt-mode/calls.tsv) -> $P/cosigtgraph.check.tsv
#   score              tux06: QVs of the cosigtgraph calls with 07-score.py on the mirror of 76-idf-score.sh -> M/score/cosigtgraph.score.tsv
set -euxo pipefail
export TZ=America/Phoenix; log() { echo "[$(date -Is)] $*" >&2; }
L=/scratch/guarracino/tmp/impg-paper/holdout; I=$L/idf; M=/moosefs/guarracino/impg-paper/genotype-human-idf; P=$I/pr; B=$P/wrap-impg; T=8
PILOT="HG00438 HG00621 HG00673 HG00733 HG00735"
setup() {
  mkdir -p "$P/bin"; cp "$M/bin-pr/impg" "$P/bin/impg"; log "binary md5 $(md5sum < "$P/bin/impg" | cut -c1-32)"
  printf '#!/bin/bash\nexec singularity -s exec -B /scratch %s/../fair-tux/ubuntu2404 env LD_LIBRARY_PATH=%s/lib %s/bin/impg "$@"\n' "$L" "$L" "$P" > "$B"; chmod +x "$B"
  "$B" genotype cos --help | grep -A4 -- '--node-weight' >&2; }
case $1 in
holdout)
  TOOL=$2; CPUS=$3; setup; SAMPLES="$PILOT $(cat "$L/samples.txt")"; O=$P/$TOOL; mkdir -p "$O"
  log "start holdout $TOOL on $(hostname -s), cores $CPUS, samples $SAMPLES"
  export B I O T SAMPLES TOOL L
  ls "$I/$TOOL" | taskset -c "$CPUS" xargs -P 4 -I{} bash -c 'set -euo pipefail; r={}; mkdir -p "$O/$r"
    for s in $SAMPLES; do
      "$B" genotype cos --graph "$L/run/$TOOL/$r/g.gfa" -p "$I/$TOOL/$r/$s.pack.tsv" --ploidy 2 --top-n 1 --graph-contribution-model length-normalized -t $T > "$O/$r/$s.cos.tsv" 2> "$O/$r/$s.cos.log"
      e=0; cmp -s <(grep -v "^#" "$O/$r/$s.cos.tsv") <(grep -v "^#" "$I/$TOOL/$r/sqrt-idf/$s.cos.tsv") || e=$?
      printf "%s\t%s\t%s\n" "$r" "$s" "$e"; done' > "$P/$TOOL.check.tsv"
  log "end holdout $TOOL: rows $(wc -l < "$P/$TOOL.check.tsv"), cmp exit counts (0 = same call rows as the prototype sqrt-idf): $(cut -f3 "$P/$TOOL.check.tsv" | sort | uniq -c | tr '\n' ' ')";;
cosigtgraph)
  CPUS=$2; setup; D=/scratch/guarracino/tmp/impg-paper/panplexity-lib/data/cosigt-run/results; O=$P/cosigtgraph
  mkdir -p "$O"; scp lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human/cosigt-mode/calls.tsv "$O/cosigt-mode.calls.tsv"
  find "$D/odgi/view" -name '*.gfa.gz' | sort > "$O/gfas.txt"; log "start cosigtgraph: $(wc -l < "$O/gfas.txt") graphs, cores $CPUS"
  export B D O PILOT
  taskset -c "$CPUS" xargs -P 8 -I{} bash -c 'set -euo pipefail; g={}; r=$(basename "$g" .gfa.gz); C=${r%%_*}; d=$O/work/$r; mkdir -p "$d"
    zcat "$g" > "$d/g.gfa"; awk -F"\t" "\$1 == \"S\" {print \$2 \"\t\" length(\$3)}" "$d/g.gfa" > "$d/len.tsv"
    for s in $PILOT; do
      zcat "$D/gafpack/$s/$C/$r/$r.gafpack.gz" | awk -F"\t" -v L="$d/len.tsv" "
        BEGIN {while ((getline l < L) > 0) {split(l, a, \"\t\"); len[a[1]] = a[2]}; print \"#feature_space\tgfa-segment\"; print \"#graph_contribution_model\tlength-normalized\"}
        NR == 1 {for (i = 2; i <= NF; i++) id[i] = substr(\$i, 6); next}
        NR == 2 {for (i = 2; i <= NF; i++) if (\$i > 0) printf \"%s\t1\t%.17g\n\", id[i], \$i * len[id[i]]}" > "$d/$s.pack.tsv"
      for v in sqrt-idf none; do mkdir -p "$O/$v/$r"
        f=(); [ $v = none ] && f=(--node-weight none)
        "$B" genotype cos --graph "$d/g.gfa" -p "$d/$s.pack.tsv" --ploidy 2 --top-n 1 --graph-contribution-model length-normalized "${f[@]}" -t 1 > "$O/$v/$r/$s.cos.tsv" 2> "$O/$v/$r/$s.cos.log"
        printf "%s\t%s\t%s\t%s\n" "$r" "$s" "$v" "$(grep -v "^#" "$O/$v/$r/$s.cos.tsv" | head -1 | cut -f9)"
      done; done
    for v in sqrt-idf none; do echo 0 > "$O/$v/$r/done"; done; rm "$d/g.gfa"' < "$O/gfas.txt" > "$O/calls.tsv"
  awk -F'\t' 'NR == FNR {if ($3 == "cosigt") c[$1 "\t" $2] = ($4 < $5) ? $4 "," $5 : $5 "," $4; next}
    {split($4, h, ","); p = (h[1] < h[2]) ? h[1] "," h[2] : h[2] "," h[1]; n[$3]++; if (p == c[$1 "\t" $2]) eq[$3]++}
    END {for (v in n) print v "\t" eq[v] + 0 "\t" n[v]}' "$O/cosigt-mode.calls.tsv" "$O/calls.tsv" > "$P/cosigtgraph.check.tsv"
  log "end cosigtgraph: same pair as COSIGT (variant, same, calls): $(tr '\n' ' ' < "$P/cosigtgraph.check.tsv")";;
score)
  SW=/scratch/guarracino/tmp/impg-paper/idf-score/W; X=""
  for v in sqrt-idf none; do rsync -a "tux09:$P/cosigtgraph/$v/" "$SW/fair/cosigtgraph.$v/"; X="$X graph.cosigtgraph.$v=cosigtgraph.$v"; done
  export PATH=$SW/../bin:$PATH; samtools --version | head -1; cd "$SW"
  SCORE_W=$SW FULL=1 FAIR=1 FAIR_EXTRA="$X" FULL_SAMPLES="$PILOT" \
    taskset -c 24-39,72-87 python3 -I "$L/scripts/07-score.py" "$SW/fair/score/cosigtgraph.score.tsv" 16 2> "$SW/fair/score/cosigtgraph.score.log"
  tail -1 "$SW/fair/score/cosigtgraph.score.log"; cp "$SW/fair/score/cosigtgraph.score.tsv" "$SW/fair/score/cosigtgraph.score.log" "$M/score/";;
*) log "unknown mode $1"; exit 1;;
esac
