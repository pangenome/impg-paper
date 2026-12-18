#!/usr/bin/env bash
# Builds the graph of REGION with METHOD on $T threads pinned to $CORES, under GNU time (time.tsv: wall s, user s,
# sys s, peak RSS KiB of the largest process) and sample.py (rss.tsv, 1 s samples of the process tree).
# METHOD: pggb (COSIGT 4b345e6 pggb_construct: container, flags, odgi sort), impg-wfmash (PGGB's wfmash
# parameters), impg-fastga (impg default aligner), impg-fastga-t1 (the same on 1 thread). Output graph: $GC/REGION/METHOD/g.gfa (pggb: odgi view of the .og).
# Usage: 02-run.sh REGION METHOD
set -euxo pipefail
S=$(cd "$(dirname "$0")" && pwd); source "$S/config.sh"; source "$S/query-args.sh" "$1"
m=$2; I=$GC/$1/input/combined.fa.gz; D=$GC/$1/$m
[ -s "$D/done" ] && exit 0
rm -rf "$D"; mkdir -p "$D"; cd "$D"
run() { log "start $m: $*"; python3 "$S/sample.py" rss.tsv /usr/bin/time -f '%e\t%U\t%S\t%M' -o time.tsv taskset -c "$CORES" "$@"; }
case $m in
pggb)
  # COSIGT workflow/rules/pggb.smk: config params "-c 2 -k 101", -n = sequences, -s and -x from the .fai
  fl=$(awk '{n++; l[n]=$2} END {m=l[1]; for (i in l) if (l[i]<m) m=l[i];
    if (m<=1000) {s=int(m/100)*100; if (s<100) s=m; if (s>0) printf "-s %d ", s} else if (m<=5000) printf "-s 1000 ";
    if (n>50) printf "-x auto"}' "$I.fai")
  log "$1 pggb flags: -n $(wc -l < "$I.fai") -c 2 -k 101 $fl"
  run apptainer exec -e -B "$GC" "$PGGB_SIF" bash -c "set -euo pipefail
    mkdir -p $D/tmp
    pggb -i $I -o $D/out -t $T -D $D/tmp -n \$(wc -l < $I.fai) -c 2 -k 101 $fl
    odgi paths -i $D/out/*smooth.final.og -L | grep 'grch38#1#' > $D/out/ref_path.txt
    odgi sort -i $D/out/*smooth.final.og -Y -H $D/out/ref_path.txt -o $D/g.og -C $D/tmp
    rm $D/out/ref_path.txt; rm -rf $D/tmp"
  apptainer exec -e -B "$GC" "$PGGB_SIF" odgi view -i g.og -g > g.gfa
  cp out/*.smooth.*.log pggb.log;;
impg-wfmash)
  # PGGB's wfmash: -s 5000 (impg: avg length / 2, at most 5000) -l 25000 -p 90 -n 2 -x auto, no filter after wfmash
  run "$IMPG" query "${A[@]}" -o gfa --force-large-region -O g.gfa -t $T -v 1 --wfmash --map-pct-identity 90 \
    --num-mappings 2:2 --min-aln-length 25000 --sparsify wfmash:auto --no-filter 2> query.log;;
impg-fastga)
  run "$IMPG" query "${A[@]}" -o gfa --force-large-region -O g.gfa -t $T -v 1 2> query.log;;
impg-fastga-t1)
  # the pilot setting (genotype-human/27-impg-graph-rebuild.sh: -t 1), on core 88, next to the 24-core runs
  CORES=88 run "$IMPG" query "${A[@]}" -o gfa --force-large-region -O g.gfa -t 1 -v 1 2> query.log;;
*) log "unknown method $m"; exit 1;;
esac
log "$1 $m: time $(cat time.tsv), $(grep -c '^S' g.gfa) nodes, $(grep -c '^P' g.gfa) paths"
echo 0 > done
