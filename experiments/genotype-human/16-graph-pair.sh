#!/usr/bin/env bash
# Rerun / full run, impg graph path. Two modes:
#   prep REGION        after 05-graph-region.sh GRAPH_ONLY=1: bwa-mem2 index of the graph's path sequences, the GRCh38 target path
#                      (tp.txt), writes GRAPH/REGION/prep.done
#   pair REGION SAMPLE one sample on one region graph: COSIGT's recruited reads (mapped + kfilt) aligned as in
#                      05-graph-region.sh (bwa-mem2 mem -p -h 10000 -c 500, gfainject --alt-hits 10000), impg project
#                      --graph-contribution-model length-normalized --weight-queries -o pack-tsv (the pack that the -o proj bundle
#                      holds, without the bundle's copy of the GAF and its read-contributions.tsv, which reached 33 GB per
#                      sample-region in the pilot), impg genotype cos -p PACK --ploidy 2 --top-n 1, default --node-mask repeat (#437).
#                      Writes GRAPH/REGION/SAMPLE.cos.tsv, SAMPLE.steps.tsv and SAMPLE.done. The GAF and the pack go to
#                      /dev/shm and are deleted after the call: 64 gfainject writing GAFs to /moosefs at once waited on it
#                      (about 5% CPU each, 2026-12-16).
# steps tables: region, step, exit, wall s, user s, sys s, peak RSS KiB (GNU time; children of the pipeline included).
# REGION = CHR_START_END. Usage: FULL=1 16-graph-pair.sh prep REGION | FULL=1 16-graph-pair.sh pair REGION SAMPLE
set -euxo pipefail
source "$(dirname "$0")/config.sh"
MODE=$1; r=$2; C=${r%%_*}; R=$W/cosigt-run/results; D=$GRAPH/$r; cd "$D"
BWA=$CS/4d9857c95df2fc38b7fb5cb19dfa44be.simg; GFI=$CS/1655442057f25b4c19bee3ecfa4e4b76.simg
step() { local tab=$1 n=$2 tf; shift 2; tf=$(mktemp -p "$D"); local rc=0; /usr/bin/time -f '%e\t%U\t%S\t%M' -o "$tf" bash -c "$*" || rc=$?; printf '%s\t%s\t%s\t%s\n' "$r" "$n" "$rc" "$(tail -1 "$tf")" >> "$tab"; rm -f "$tf"; return "$rc"; }
[ -s graph.done ] || { log "$r: no graph (05-graph-region.sh GRAPH_ONLY=1 first)"; exit 1; }
if [ "$MODE" = prep ]; then
  TP=$(awk -v c="grch38#1#$C:" '$1 == "P" && index($2, c) == 1 {print $2}' g.gfa)
  [ "$(printf '%s\n' "$TP" | grep -c .)" = 1 ] || { log "$r: expected 1 GRCh38 path in g.gfa, found: $TP"; exit 1; }
  echo "$TP" > tp.txt; : > prep.steps.tsv
  step prep.steps.tsv bwa_index "apptainer exec -B '$W' -B '$F' '$BWA' bwa-mem2 index -p paths.fa paths.fa > bwa_index.log 2>&1"
  log "$r: target path $TP, $(grep -c '^>' paths.fa) paths, $(grep -c '^S' g.gfa) nodes"
  echo 0 > prep.done; exit 0
fi
s=$3; [ -s prep.done ] || { log "$r: prep not done"; exit 1; }
TP=$(cat tp.txt); T=$D/$s.steps.tsv; : > "$T"
X=/dev/shm/guarracino-genotype-human/$r.$s; rm -rf "$X"; mkdir -p "$X"; trap 'rm -rf "$X"' EXIT
m=$R/samtools/fasta/$s/$C/$r/$r.mapped.fasta.gz; u=$R/kfilt/$s/$C/$r/$r.unmapped.fasta.gz
[ -s "$m" ] && [ -e "$u" ] || { log "$r $s: COSIGT read files missing ($m, $u)"; exit 1; }
log "start $r $s: impg $IMPG_BIN, target path $TP, $(zcat "$m" | grep -c '^>') mapped + $(zcat "$u" | grep -c '^>') kfilt reads"
step "$T" bwa_gfainject "set -o pipefail; zcat '$m' '$u' | apptainer exec -B '$W' -B '$F' '$BWA' bwa-mem2 mem -t 1 -p -h 10000 -c 500 paths.fa /dev/stdin 2> $s.bwa.log | apptainer exec -B '$W' -B '$F' '$GFI' gfainject --gfa g.gfa --sam - --alt-hits 10000 > $X/$s.gaf 2> $s.gfainject.log"
if [ ! -s "$X/$s.gaf" ]; then
  : > "$s.cos.tsv"; log "$r $s: 0 GAF records (no read aligned to the region graph), NO_CALL"
else
  step "$T" project "'$IMPG_BIN' project --gfa g.gfa --gaf $X/$s.gaf --graph-contribution-model length-normalized --weight-queries -o pack-tsv -O $X/$s.pack.tsv -t 1 > $s.project.log 2>&1"
  step "$T" cos "'$IMPG_BIN' genotype cos --graph g.gfa -p $X/$s.pack.tsv --ploidy 2 --top-n 1 --graph-contribution-model length-normalized --target-path '$TP' -t 1 > $s.cos.tsv 2> $s.cos.log"
  log "$r $s: $(wc -l < $X/$s.gaf) GAF records ($(stat -c %s $X/$s.gaf) bytes), call $(grep -v '^#' $s.cos.tsv | head -1 | cut -f1-12); $(grep -h 'node mask' $s.cos.log | tail -1)"
  if [ -n "${PROJ_CHECK:-}" ]; then   # check: the -o proj bundle of 05-graph-region.sh gives the same call and scores as -o pack-tsv
    "$IMPG_BIN" project --gfa g.gfa --gaf $X/$s.gaf --graph-contribution-model length-normalized --weight-queries -O $X/$s.proj -t 1 > $s.project.proj.log 2>&1
    "$IMPG_BIN" genotype cos --graph g.gfa --proj $X/$s.proj --ploidy 2 --top-n 1 --graph-contribution-model length-normalized --target-path "$TP" -t 1 > $s.cos.proj.tsv 2> $s.cos.proj.log
    rc=0; diff <(grep -v '^#' $s.cos.tsv) <(grep -v '^#' $s.cos.proj.tsv) > $s.proj_check.diff || rc=$?
    echo -e "$r\t$s\t$rc\t$(du -sb $X/$s.proj | cut -f1)\t$(stat -c %s $X/$s.pack.tsv)" > $s.proj_check.tsv
    log "$r $s: pack-tsv vs proj call rows diff exit $rc (0 = identical), proj $(du -sb $X/$s.proj | cut -f1) bytes, pack $(stat -c %s $X/$s.pack.tsv) bytes"
    rm -r $X/$s.proj
  fi
  rm "$X/$s.gaf" "$X/$s.pack.tsv"
fi
echo 0 > "$s.done"
log "end $r $s"
