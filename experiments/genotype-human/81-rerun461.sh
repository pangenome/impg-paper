#!/usr/bin/env bash
# Rerun of the fair comparison with impg main 50e977a (#461, `genotype cos --node-weight sqrt-idf` default) (user 2026-12-20).
#   push              lambda01: copy the 50e977a build (impg + FastGA/wfmash binaries) and the proto/syng-idf build to M
#   node              tux node: copy M to N = L/r461 (binaries, scripts), wrappers as 55-holdout-setup.sh (Ubuntu 24.04 sandbox)
#   subset            tux07: impgd (FastGA, --deterministic) on 3 holdout regions; graph md5 and call rows against the holdout (32933b8)
#                     and its sqrt-idf calls (75-idf-run.sh)
#   pilot TOOL CPUS   pilot as the fair run (5 samples, Hogwild sort, 1 runner, 4 jobs x 8 threads): impgd, impgw, impgwk
#   holdout TOOL CPUS holdout as 54-holdout-run.sh (15 samples, --deterministic, 2 runners per node): impgd, impgw, syng
#   syngidf CPUS      every SYNG pack of the holdout run: genotype-infer of proto/syng-idf, --node-weight none and sqrt-idf
#   score SET [REGION...]  tux07: 07-score.py on SET = pilot | holdout (REGION... = a test on those regions, output .test)
#   keep              copy calls, logs, steps and every pack (graph and SYNG) to M
set -euxo pipefail
S0=$(cd "$(dirname "$0")" && pwd)
export TZ=America/Phoenix; log() { echo "[$(date -Is)] $*" >&2; }
L=/scratch/guarracino/tmp/impg-paper/holdout; N=$L/r461; F=/scratch/guarracino/tmp/impg-paper/fair-tux
M=/moosefs/guarracino/impg-paper/genotype-human-rerun461; LB=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human/rerun461
PILOT="HG00438 HG00621 HG00673 HG00733 HG00735"; T=8
env54() { export RUN=$N/$1 IMPGB=$N/wrap/impg IMPGC=$N/impg.commit; }
case $1 in
push)
  mkdir -p "$M/impg" "$M/syngidf"
  for b in impg ALNtoPAF FAtoGDB FastGA GIXmake GIXrm ONEview PAFtoALN gfaffix wfmash; do cp "$LB/impg-target/release/$b" "$M/impg/"; done
  cp "$LB/syngidf-target/release/impg" "$M/syngidf/impg"; cp "$LB/impg.commit" "$M/"; git -C "$LB/syngidf-src" rev-parse HEAD > "$M/syngidf.commit"
  log "push: impg $(cat "$M/impg.commit") md5 $(md5sum < "$M/impg/impg" | cut -c1-8), proto $(cat "$M/syngidf.commit") md5 $(md5sum < "$M/syngidf/impg" | cut -c1-8)";;
node)
  mkdir -p "$N/wrap" "$N/scripts"; rsync -a "$M/impg" "$M/syngidf" "$M/impg.commit" "$M/syngidf.commit" "$N/"
  rsync -a "$S0/" "$N/scripts/"
  for w in impg:impg syngidf:syngidf; do n=${w%%:*}; d=${w#*:}
    printf '#!/bin/bash\nexec singularity -s exec -B /scratch %s/ubuntu2404 env LD_LIBRARY_PATH=%s/lib PATH=%s/impg:/usr/bin:/bin %s/%s/impg "$@"\n' "$F" "$L" "$N" "$N" "$d" > "$N/wrap/$n"; chmod +x "$N/wrap/$n"; done
  log "node $(hostname -s): $("$N/wrap/impg" --version) $(cat "$N/impg.commit"), md5 $(md5sum < "$N/impg/impg" | cut -c1-8); proto $("$N/wrap/syngidf" genotype-infer --help | grep -c node-weight) node-weight lines";;
subset)
  env54 subset; export L; mkdir -p "$RUN/logs" "$RUN/steps" "$RUN/impgd"
  for r in chr22_50059391_50085426 chr15_41380371_41402519 chr12_6786858_6820799; do C=${r%%_*}
    [ -s "$RUN/impgd/$C/done" ] || taskset -c 24-39,72-87 bash "$N/scripts/54-holdout-run.sh" job impgd index "$C" > "$RUN/logs/$C.index.log" 2>&1
    taskset -c 24-39,72-87 bash "$N/scripts/54-holdout-run.sh" job impgd graph "$r" > "$RUN/logs/$r.graph.log" 2>&1
    taskset -c 24-39,72-87 bash "$N/scripts/54-holdout-run.sh" job impgd sample "$r" > "$RUN/logs/$r.sample.log" 2>&1
    g0=$(md5sum < "$L/run/impgd/$r/g.gfa" | cut -c1-8); g1=$(md5sum < "$RUN/impgd/$r/g.gfa" | cut -c1-8)
    for s in $PILOT $(cat "$L/samples.txt"); do
      e=0; cmp -s <(grep -v '^#' "$RUN/impgd/$r/$s.cos.tsv") <(grep -v '^#' "$L/idf/impgd/$r/sqrt-idf/$s.cos.tsv") || e=$?
      printf '%s\t%s\t%s\t%s\t%s\n' "$r" "$s" "$g0" "$g1" "$e"; done
  done > "$RUN/subset.check.tsv"
  log "subset: graph md5 old/new per region: $(cut -f1,3,4 "$RUN/subset.check.tsv" | sort -u | tr '\n' ' '); call rows equal to the 32933b8 sqrt-idf calls (exit 0): $(cut -f5 "$RUN/subset.check.tsv" | sort | uniq -c | tr '\n' ' ')";;
pilot)
  env54 pilot; export SAMPLES_ONLY="$PILOT" DET=""
  bash "$N/scripts/54-holdout-run.sh" run "$2" "$3" graph && bash "$N/scripts/54-holdout-run.sh" run "$2" "$3" sample;;
holdout)
  env54 run; bash "$N/scripts/54-holdout-run.sh" run "$2" "$3" graph && bash "$N/scripts/54-holdout-run.sh" run "$2" "$3" sample;;
syngidf)
  CPUS=$2; D=$N/run/syng; O=$N/syngidf.run; mkdir -p "$O/steps" "$O/logs"; export D O N L T
  log "start syngidf on $(hostname -s), cores $CPUS: $(ls "$D"/chr*/done | wc -l) chromosomes"
  ls "$D" | grep '^chr' | taskset -c "$CPUS" xargs -P 4 -I{} bash -c 'set -euo pipefail; C={}; mkdir -p "$O/$C"
    for f in "$D/$C"/*.pack; do s=$(basename "$f" .pack)
      for v in none sqrt-idf; do
        /usr/bin/time -f "%e\t%U\t%S\t%M" -o "$O/$C/.$s.$v.time" "$N/wrap/syngidf" genotype-infer -a "$D/$C/panel" -p "$f" --gaf "$D/$C/$s.gaf" --target-bed "$D/$C/targets.bed" --ploidy 2 --stitch none \
          --sequence-files "$L/in/partitions/$C.fa.gz" "$L/in/graph-ref/$C.grch38.fa.gz" --node-weight $v -t $T -O "$O/$C/$s.$v.calls.tsv" > "$O/$C/$s.$v.log" 2>&1
        printf "syngidf.%s\t%s\t%s\tinfer\t0\t%s\n" "$v" "$C" "$s" "$(tail -1 "$O/$C/.$s.$v.time")" >> "$O/steps/$C.tsv"; rm "$O/$C/.$s.$v.time"
      done
      e=0; cmp -s <(grep -v "^#" "$O/$C/$s.none.calls.tsv") <(grep -v "^#" "$D/$C/$s.default.calls.tsv") || e=$?
      printf "%s\t%s\t%s\n" "$C" "$s" "$e" >> "$O/baseline_check.tsv"
    done; echo 0 > "$O/$C/done"' > "$O/logs/syngidf.log" 2>&1
  log "end syngidf: none = 50e977a calls (exit 0) $(cut -f3 "$O/baseline_check.tsv" | sort | uniq -c | tr '\n' ' ')";;
score)
  # tux07: 07-score.py (FULL=1 FAIR=1) on a mirror whose fair/ links to the kept outputs in M; SET = pilot (5 samples) or holdout (10)
  set_=$2; TEST=$([ $# -gt 2 ] && echo .test || true); SW=$N/score/W; S=$N/score/tux; F2=$F
  case $set_ in pilot) SS=$PILOT;; holdout) SS=$(cat "$L/samples.txt");; *) log "unknown set $set_"; exit 1;; esac
  mkdir -p "$SW/fair/score/tmp" "$SW/cosigt-run/results/bedtools" "$S"
  [ -x "$S/cbin/compute_qv" ] || rsync -a tux06:/scratch/guarracino/tmp/impg-paper/score-tux/cbin tux06:/scratch/guarracino/tmp/impg-paper/score-tux/bin "$S/"
  rsync -a "$L/in/cosigt-run/results/impg" "$SW/cosigt-run/results/"; rsync -a "$L/in/cosigt-run/results/bedtools/getfasta" "$SW/cosigt-run/results/bedtools/"
  ln -sfn "$F2/in/cosigt-run/results/minimap2" "$SW/cosigt-run/results/minimap2"; ln -sfn "$F2/in/partitions" "$SW/partitions"
  for x in tux09/pilot/impgd:p.fastga tux09/pilot/impgw:p.wfmash tux09/pilot/impgwk:p.wfmash.k101 tux07/run/impgd:h.fastga tux08/run/impgw:h.wfmash tux07/run/syng:syng461 tux07/syngidf.run:syngidf; do
    ln -sfn "$M/${x%%:*}" "$SW/fair/${x#*:}"; done
  X="graph.r461.fastga=p.fastga graph.r461.wfmash=p.wfmash graph.r461.wfmash.k101=p.wfmash.k101 graph.r461.det.fastga=h.fastga graph.r461.det.wfmash=h.wfmash"
  X="$X syng.r461=syng:syng461/default syng.r461.none=syng:syngidf/none syng.r461.sqrt-idf=syng:syngidf/sqrt-idf"
  U=$F2/ubuntu2404; B=$N/score/bin; mkdir -p "$B"
  printf '#!/bin/bash\nexec singularity -s exec -B /scratch %s %s/bin/samtools.bin "$@"\n' "$U" "$S" > "$B/samtools"
  printf '#!/bin/bash\n[ "$1 $2" = "exec -B" ] || { echo "apptainer wrapper: unexpected $*" >&2; exit 2; }\nexec singularity -s exec -B /scratch -B /moosefs %s env PATH=%s/cbin:/usr/bin:/bin "${@:5}"\n' "$U" "$S" > "$B/apptainer"
  chmod +x "$B/samtools" "$B/apptainer"; export PATH=$B:$PATH
  samtools --version | head -1; apptainer exec -B "$SW" x bash -c 'command -v compute_qv'
  cd "$SW"
  SCORE_W=$SW FULL=1 FAIR=1 FAIR_EXTRA="$X" FULL_SAMPLES="$SS" taskset -c 24-39,72-87 python3 -I "$N/scripts/07-score.py" "$SW/fair/score/r461.$set_$TEST.score.tsv" 16 "${@:3}" 2> "$SW/fair/score/r461.$set_$TEST.score.log"
  tail -1 "$SW/fair/score/r461.$set_$TEST.score.log"; [ -n "$TEST" ] || { mkdir -p "$M/score"; cp "$SW/fair/score/r461.$set_.score.tsv" "$SW/fair/score/r461.$set_.score.log" "$M/score/"; };;
keep)
  for d in pilot run syngidf.run subset; do [ -d "$N/$d" ] || continue; mkdir -p "$M/$(hostname -s)"
    rsync -a --exclude 'paths.fa*' --exclude 'panel.*' --exclude '*.gaf' "$N/$d" "$M/$(hostname -s)/"; done
  log "keep $(hostname -s): $(du -sh "$M/$(hostname -s)" | cut -f1) in $M/$(hostname -s)";;
*) log "unknown mode $1"; exit 1;;
esac
