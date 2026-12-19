#!/usr/bin/env bash
# pafchainer on the FastGA PAFs of the 3 case regions (README "FastGA breaks alignments at indels"): tag colinear pieces (60-paf-chain-tags.py),
# merge them with pafchainer (waveygang/pafchainer aca02fc unmodified, or a local branch build given as PCH), check the CIGARs (61-paf-validate.py),
# build one graph per PAF with the same `impg graph -a` command (default FastGA PAF, chained PAF, wfmash PAF, chained PAF with 1 record per pair), and genotype the 5 pilot samples
# as graph.fair does (32-fair.sh impg.region: bwa-mem2 on the path sequences, gfainject, impg project, impg genotype cos --top-n 1).
# Output dirs W/fair/pc{d,c,w}.OUTTAG/REGION for 07-score.py (FAIR_EXTRA). tux06, cores CORES (default 0-7). Usage: [CORES=8-15] [TAGARGS='MAXOV MAXGAP [MAXINDEL]' of 60-paf-chain-tags.py, default '1000 10000'] [KINDS='default chained wfmash best'] (other KINDS: bestraw; given KINDS append to validate.tsv and loops.tsv) 62-pafchainer-case.sh PCH OUTTAG
# Run on tux06 and octopus01 under the earlier names 53-paf-chain-tags.py, 54-paf-validate.py, 55-pafchainer-case.sh, 56-yeast-pafchainer.sh, 57-gfa-loops.py, 58-breaks-all.sh (renamed: 53-57 were taken by the holdout scripts).
set -euxo pipefail
PCH=$1; TAG=$2
L=/scratch/guarracino/tmp/impg-paper/fair-tux; S=$L/scripts; F=/scratch/guarracino/tmp/impg-paper/fga-case; P=/scratch/guarracino/tmp/impg-paper/pafchainer/$TAG
W=/scratch/guarracino/tmp/impg-paper/score-tux/W; R=$L/in/cosigt-run/results; B=$L/wrap/impg; XB=$L/wrap/bwa-mem2; XG=$L/wrap/gfainject
PILOT="HG00438 HG00621 HG00673 HG00733 HG00735"; TS="taskset -c ${CORES:-0-7}"
log() { echo "[$(date -Is)] $*" >&2; }
mkdir -p $P; cd $P; [ -n "${KINDS:-}" ] || { : > $P/validate.tsv; : > $P/loops.tsv; }
for r in chr11_47354860_47378547 chr12_7685571_7705950 chr3_128619528_128681102; do
  C=${r%%_*}
  python3 -I $S/60-paf-chain-tags.py $F/$r.default/alignments.paf ${TAGARGS:-1000 10000} > $r.tagged.paf
  rm -f $r.tagged.paf.cidx
  /usr/bin/time -f '%e\t%U\t%M' -o $r.pafchainer.time $TS $PCH -p $r.tagged.paf -q $F/$r.fa -t $F/$r.fa --threads 8 -v 1 -o $r.chained.paf 2> $r.pafchainer.log
  log "$r pafchainer wall/user/RSS: $(cat $r.pafchainer.time | tr '\t' ' ')"
  # best: the chained PAF with only the longest record (query bp) per ordered sequence pair, as wfmash's 1 record per pair; drops repeat hits
  # bestraw: the same on the default PAF without chaining (keeps only one piece of a broken alignment)
  best() { sort -t$'\t' -k1,1 -k6,6 $1 | awk -F'\t' '{k = $1 FS $6; if (k != pk) {if (NR > 1) print b; pk = k; m = -1} if ($4 - $3 > m) {m = $4 - $3; b = $0}} END {print b}'; }
  best $r.chained.paf > $r.best.paf; best $F/$r.default/alignments.paf > $r.bestraw.paf
  for k in ${KINDS:-default chained wfmash best}; do
    case $k in default) paf=$F/$r.default/alignments.paf; d=pcd;; chained) paf=$P/$r.chained.paf; d=pcc;; wfmash) paf=$F/$r.wfmash/alignments.paf; d=pcw;; best) paf=$P/$r.best.paf; d=pcb;; bestraw) paf=$P/$r.bestraw.paf; d=pcr;; esac
    python3 -I $S/61-paf-validate.py $F/$r.fa $paf $r.$k >> $P/validate.tsv
    O=$W/fair/$d.$TAG/$r; rm -rf $O; mkdir -p $O; cd $O
    $TS $B graph -a $paf --sequence-files $F/$r.fa --no-filter -g g.gfa -t 8 > graph.log 2>&1
    python3 -I $L/scripts/gfa_paths.py g.gfa > paths.fa
    python3 -I $S/64-gfa-loops.py g.gfa $r.$k >> $P/loops.tsv
    log "$r $k: $(grep -c '^S' g.gfa) nodes, $(grep -c '^P' g.gfa) paths"
    $TS $XB index -p paths.fa paths.fa > bwa_index.log 2>&1
    for s in $PILOT; do
      zcat $R/samtools/fasta/$s/$C/$r/$r.mapped.fasta.gz $R/kfilt/$s/$C/$r/$r.unmapped.fasta.gz | $TS $XB mem -t 8 -p -h 10000 -c 500 paths.fa /dev/stdin 2> $s.bwa.log | $TS $XG --gfa g.gfa --sam - --alt-hits 10000 > $s.gaf 2> $s.gfainject.log
      $TS $B project --gfa g.gfa --gaf $s.gaf --graph-contribution-model length-normalized --weight-queries -o pack-tsv -O $s.pack.tsv -t 8 > $s.project.log 2>&1
      $TS $B genotype cos --graph g.gfa -p $s.pack.tsv --ploidy 2 --top-n 1 --graph-contribution-model length-normalized -t 8 > $s.cos.tsv 2> $s.cos.log
      log "$r $k $s: call $(grep -v '^#' $s.cos.tsv | head -1 | cut -f1-9)"
      rm $s.gaf $s.pack.tsv
    done
    rm -f paths.fa.*; echo ok > done; cd $P
  done
done
log "done $TAG"
