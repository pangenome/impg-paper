#!/usr/bin/env bash
# Rerun of 81-rerun461.sh with impg main 9d150ec (#463 unweighted-cosine fallback, #464 edge features on by default with a GAF) (user 2026-12-21).
# Same layout: 4 jobs x 8 threads per runner, tux nodes (AMD EPYC 9274F), Ubuntu 24.04 sandbox; genotype cos gets the read GAF (COSGAF=1).
#   push              lambda01: 9d150ec build (impg + FastGA/wfmash binaries) to M
#   node              tux node: M to N = L/r464, wrapper as 81-rerun461.sh
#   pilot TOOL CPUS   pilot as the fair run (5 samples, Hogwild sort): impgd, impgw
#   holdout TOOL CPUS holdout as 54-holdout-run.sh (15 samples, --deterministic): impgd, impgw, syng
#   keep              copy calls, logs, steps, graphs and packs to M/HOST
#   check             tux07: call rows against the prototype b calls of 85-cnvar.sh (and graph md5 against r461), M/check.tsv
#   score SET         tux07: 07-score.py on SET = pilot | holdout, on the r461 score mirror
set -euxo pipefail
S0=$(cd "$(dirname "$0")" && pwd)
export TZ=America/Phoenix; log() { echo "[$(date -Is)] $*" >&2; }
L=/scratch/guarracino/tmp/impg-paper/holdout; N=$L/r464; F=/scratch/guarracino/tmp/impg-paper/fair-tux
M=/moosefs/guarracino/impg-paper/genotype-human-rerun464; M1=/moosefs/guarracino/impg-paper/genotype-human-rerun461
LB=/mnt/nvme3n1/guarracino/impg-paper/yeast235/impg-9d150ec; PILOT="HG00438 HG00621 HG00673 HG00733 HG00735"
env54() { export RUN=$N/$1 IMPGB=$N/wrap/impg IMPGC=$N/impg.commit COSGAF=1; }
case $1 in
push)
  [ "$(git -C "$LB" rev-parse HEAD)" = 9d150eceb12466aadcfa43a4e135ab757fd69c43 ]; mkdir -p "$M/impg"
  for b in impg ALNtoPAF FAtoGDB FastGA GIXmake GIXrm ONEview PAFtoALN gfaffix wfmash; do cp "$LB/target/release/$b" "$M/impg/"; done
  git -C "$LB" rev-parse HEAD > "$M/impg.commit"; log "push: impg $(cat "$M/impg.commit") md5 $(md5sum < "$M/impg/impg" | cut -c1-8)";;
node)
  mkdir -p "$N/wrap" "$N/scripts"; rsync -a "$M/impg" "$M/impg.commit" "$N/"; rsync -a "$S0/" "$N/scripts/"
  printf '#!/bin/bash\nexec singularity -s exec -B /scratch %s/ubuntu2404 env LD_LIBRARY_PATH=%s/lib PATH=%s/impg:/usr/bin:/bin %s/impg/impg "$@"\n' "$F" "$L" "$N" "$N" > "$N/wrap/impg"; chmod +x "$N/wrap/impg"
  log "node $(hostname -s): $("$N/wrap/impg" --version) $(cat "$N/impg.commit"), md5 $(md5sum < "$N/impg/impg" | cut -c1-8); $("$N/wrap/impg" genotype cos --help | grep -c no-edge-features) no-edge-features lines";;
pilot)
  env54 pilot; export SAMPLES_ONLY="$PILOT" DET=""
  bash "$N/scripts/54-holdout-run.sh" run "$2" "$3" graph && bash "$N/scripts/54-holdout-run.sh" run "$2" "$3" sample;;
holdout)
  env54 run; bash "$N/scripts/54-holdout-run.sh" run "$2" "$3" graph && bash "$N/scripts/54-holdout-run.sh" run "$2" "$3" sample;;
keep)
  for d in pilot run; do [ -d "$N/$d" ] || continue; mkdir -p "$M/$(hostname -s)"
    rsync -a --exclude 'paths.fa*' --exclude 'panel.*' --exclude '*.gaf' "$N/$d" "$M/$(hostname -s)/"; done
  log "keep $(hostname -s): $(du -sh "$M/$(hostname -s)" | cut -f1)";;
check)
  # one row per method: files, files with all data rows identical, rows, identical rows (positional, lines not starting with '#'),
  # graphs with the r461 md5 (graph path only)
  cmprows() { awk 'NR==FNR {a[FNR]=$0; n=FNR; next} {m=FNR; s+=(a[FNR]==$0)} END {print (n>m?n:m)+0 "\t" s+0}' <(grep -v '^#' "$1") <(grep -v '^#' "$2"); }
  P=$M1/cnvar; { printf "method\tnew\tprototype_b\tfiles\tfiles_all_rows_identical\trows\trows_identical\tgraphs\tgraphs_md5_equal_r461\n"
  for x in pilot.impgd:$(ls -d "$M"/*/pilot/impgd):graph.pilot:$M1/tux09/pilot/impgd pilot.impgw:$(ls -d "$M"/*/pilot/impgw):graph.pilot.impgw:$M1/tux09/pilot/impgw \
           holdout.impgd:$(ls -d "$M"/*/run/impgd):graph.holdout:$M1/tux07/run/impgd holdout.impgw:$(ls -d "$M"/*/run/impgw):graph.holdout.impgw:$M1/tux08/run/impgw; do
    IFS=: read -r m d p g <<< "$x"; f=0; fa=0; ro=0; ri=0; ng=0; ge=0
    for r in $(ls "$P/$p/b"); do [ -d "$d/$r" ] || { log "$m: no region $r in $d"; exit 1; }
      ng=$((ng + 1)); [ "$(md5sum < "$d/$r/g.gfa")" = "$(md5sum < "$g/$r/g.gfa")" ] && ge=$((ge + 1))
      for c in "$P/$p/b/$r"/*.cos.tsv; do read -r n i < <(cmprows "$d/$r/$(basename "$c")" "$c"); f=$((f + 1)); fa=$((fa + (n == i && n > 0))); ro=$((ro + n)); ri=$((ri + i)); done; done
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$m" "$d" "$P/$p/b" $f $fa $ro $ri $ng $ge; done
  d=$(ls -d "$M"/*/run/syng); f=0; fa=0; ro=0; ri=0
  for c in "$P"/syng/chr*/*.b.calls.tsv; do C=$(basename "$(dirname "$c")"); s=$(basename "$c" .b.calls.tsv)
    read -r n i < <(cmprows "$d/$C/$s.default.calls.tsv" "$c"); f=$((f + 1)); fa=$((fa + (n == i && n > 0))); ro=$((ro + n)); ri=$((ri + i)); done
  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\tNA\tNA\n" holdout.syng "$d" "$P/syng" $f $fa $ro $ri; } > "$M/check.tsv"; column -t "$M/check.tsv";;
score)
  # tux07: 07-score.py (FULL=1 FAIR=1) on the r461 mirror (81-rerun461.sh score), new methods linked into W/fair
  SET=$2; SW=$L/r461/score/W; B=$L/r461/score/bin
  case $SET in pilot) SS=$PILOT;; holdout) SS=$(cat "$L/samples.txt");; *) log "unknown set $SET"; exit 1;; esac
  for x in pilot/impgd:r464.p.fastga pilot/impgw:r464.p.wfmash run/impgd:r464.h.fastga run/impgw:r464.h.wfmash run/syng:r464.syng; do
    ln -sfn "$(ls -d "$M"/*/"${x%%:*}")" "$SW/fair/${x#*:}"; done
  X="graph.r464.fastga=r464.p.fastga graph.r464.wfmash=r464.p.wfmash graph.r464.det.fastga=r464.h.fastga graph.r464.det.wfmash=r464.h.wfmash syng.r464=syng:r464.syng/default"
  export PATH=$B:$PATH; cd "$SW"
  SCORE_W=$SW FULL=1 FAIR=1 FAIR_EXTRA="$X" FULL_SAMPLES="$SS" taskset -c 24-39,72-87 python3 -I "$N/scripts/07-score.py" "$SW/fair/score/r464.$SET.score.tsv" 16 2> "$SW/fair/score/r464.$SET.score.log"
  tail -1 "$SW/fair/score/r464.$SET.score.log"; mkdir -p "$M/score"; cp "$SW/fair/score/r464.$SET.score.tsv" "$SW/fair/score/r464.$SET.score.log" "$M/score/";;
cosigtgraph)
  # tux07: COSIGT's own PGGB graphs and gafpack coverage of the 5 pilot samples as 80-idf-pr-check.sh cosigtgraph, plus the read GAF
  # for the edges (COSIGT's GAFs were temp files): COSIGT's bwa-mem2 command on its region FASTA and reads, gfainject; genotype cos
  # default (edges) and --no-edge-features; same pair as COSIGT's calls (cosigt-mode/calls.tsv) -> M/cosigtgraph.check.tsv
  CPUS=$2; D=$L/cosigtgraph-in; O=$N/cosigtgraph; R=$L/in/cosigt-run/results; mkdir -p "$O" "$D"
  rsync -a tux09:/scratch/guarracino/tmp/impg-paper/panplexity-lib/data/cosigt-run/results/odgi tux09:/scratch/guarracino/tmp/impg-paper/panplexity-lib/data/cosigt-run/results/gafpack "$D/"
  scp lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human/cosigt-mode/calls.tsv "$O/cosigt-mode.calls.tsv"
  find "$D/odgi/view" -name '*.gfa.gz' | sort > "$O/gfas.txt"; log "start cosigtgraph: $(wc -l < "$O/gfas.txt") graphs, cores $CPUS"
  export D O R PILOT N L
  taskset -c "$CPUS" xargs -P 8 -I{} bash -c 'set -euo pipefail; g={}; r=$(basename "$g" .gfa.gz); C=${r%%_*}; d=$O/work/$r; mkdir -p "$d"
    zcat "$g" > "$d/g.gfa"; awk -F"\t" "\$1 == \"S\" {print \$2 \"\t\" length(\$3)}" "$d/g.gfa" > "$d/len.tsv"
    zcat "$R/bedtools/getfasta/$C/$r/$r.fasta.gz" > "$d/r.fa"; "$L/wrap/bwa-mem2" index -p "$d/r.fa" "$d/r.fa" > "$d/bwa_index.log" 2>&1
    for s in $PILOT; do
      zcat "$D/gafpack/$s/$C/$r/$r.gafpack.gz" | awk -F"\t" -v L="$d/len.tsv" "
        BEGIN {while ((getline l < L) > 0) {split(l, a, \"\t\"); len[a[1]] = a[2]}; print \"#feature_space\tgfa-segment\"; print \"#graph_contribution_model\tlength-normalized\"}
        NR == 1 {for (i = 2; i <= NF; i++) id[i] = substr(\$i, 6); next}
        NR == 2 {for (i = 2; i <= NF; i++) if (\$i > 0) printf \"%s\t1\t%.17g\n\", id[i], \$i * len[id[i]]}" > "$d/$s.pack.tsv"
      ok=0; for c in 500 250 125 62; do
        zcat "$R/samtools/fasta/$s/$C/$r/$r.mapped.fasta.gz" "$R/kfilt/$s/$C/$r/$r.unmapped.fasta.gz" | "$L/wrap/bwa-mem2" mem -t 1 -p -h 10000 -c $c "$d/r.fa" /dev/stdin 2> "$d/$s.bwa.log" \
          | "$L/wrap/gfainject" --gfa "$d/g.gfa" --sam - --alt-hits 10000 > "$d/$s.gaf" 2> "$d/$s.gfainject.log" && { ok=1; break; }; done
      [ $ok = 1 ]
      for v in edges noedges; do mkdir -p "$O/$v/$r"; f=(); [ $v = noedges ] && f=(--no-edge-features)
        "$N/wrap/impg" genotype cos --graph "$d/g.gfa" -p "$d/$s.pack.tsv" --gaf "$d/$s.gaf" --ploidy 2 --top-n 1 --graph-contribution-model length-normalized "${f[@]}" -t 1 > "$O/$v/$r/$s.cos.tsv" 2> "$O/$v/$r/$s.cos.log"
        printf "%s\t%s\t%s\t%s\t%s\n" "$r" "$s" "$v" "$(grep -v "^#" "$O/$v/$r/$s.cos.tsv" | head -1 | cut -f9)" "$(wc -l < "$d/$s.gaf")"
      done; rm "$d/$s.gaf"; done
    for v in edges noedges; do echo 0 > "$O/$v/$r/done"; done; rm -f "$d/g.gfa" "$d"/r.fa*' < "$O/gfas.txt" > "$O/calls.tsv"
  awk -F'\t' 'NR == FNR {if ($3 == "cosigt") c[$1 "\t" $2] = ($4 < $5) ? $4 "," $5 : $5 "," $4; next}
    {split($4, h, ","); p = (h[1] < h[2]) ? h[1] "," h[2] : h[2] "," h[1]; n[$3]++; if (p == c[$1 "\t" $2]) eq[$3]++}
    END {print "variant\tsame_pair_as_cosigt\tcalls"; for (v in n) print v "\t" eq[v] + 0 "\t" n[v]}' "$O/cosigt-mode.calls.tsv" "$O/calls.tsv" > "$M/cosigtgraph.check.tsv"
  cp "$O/calls.tsv" "$M/cosigtgraph.calls.tsv"; log "end cosigtgraph: $(tr '\n' ' ' < "$M/cosigtgraph.check.tsv")";;
*) log "unknown mode $1"; exit 1;;
esac
