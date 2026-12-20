#!/usr/bin/env bash
# Four cosine variants on both impg paths (user 2026-12-20), prototype proto/syng-cn-edges (impg 22ea631 + 523c1d7, not pushed):
#   0 = --node-weight sqrt-idf (main default), a = sqrt-idf-copy (n = candidates with the node's most frequent copy number),
#   b = sqrt-idf + edge features (adjacent node pairs; sample side from the read paths of the GAF), ab = a + b.
# Graph path: the kept r461 FastGA graphs (pilot: tux09/pilot/impgd, Hogwild sort; holdout: tux07/run/impgd, --deterministic), per sample
# bwa-mem2 + gfainject again (54-holdout-run.sh impg*.sample, GAF kept), impg project (pack compared with the kept r461 pack), then
# genotype cos in the 4 variants. SYNG path: genotype-infer in the 4 variants on the kept r461 packs and GAFs (as 82-syng-pr-check.sh).
#   push               lambda01: prototype binary and commit to M/cnvar
#   node               tux node: binary to N, Ubuntu 24.04 wrapper
#   graph SET CPUS [ALN]  SET = pilot | holdout, ALN = impgd (FastGA, default) | impgw (wfmash); one runner, 4 jobs x 8 threads on CPUS (REGS_ONLY="R1 R2": a test on those regions, into graph.SET.test)
#   syng CPUS          tux07, 4 jobs x 8 threads
#   keep SET[.impgw]|syng  copy outputs (calls, logs, steps, GAFs) to M/cnvar, done files per variant and region
#   score SET          tux07: 07-score.py, methods graph.cn.{0,a,b,ab} (FastGA), graph.cnw.{0,a,b,ab} (wfmash) and syng.cn.{0,a,b,ab}
set -euxo pipefail
S0=$(cd "$(dirname "$0")" && pwd)
export TZ=America/Phoenix; log() { echo "[$(date -Is)] $*" >&2; }
L=/scratch/guarracino/tmp/impg-paper/holdout; W=$L/in; R=$W/cosigt-run/results; RES=$L/scripts/resources; N=$L/cnvar; T=8
M0=/moosefs/guarracino/impg-paper/genotype-human-rerun461; M=$M0/cnvar; LB=/mnt/nvme3n1/guarracino/impg-paper/yeast235
XB=$L/wrap/bwa-mem2; XG=$L/wrap/gfainject; PILOT="HG00438 HG00621 HG00673 HG00733 HG00735"
VARS="0:sqrt-idf a:sqrt-idf-copy b:sqrt-idf ab:sqrt-idf-copy"
case $1 in
push)
  mkdir -p "$M"; cp "$LB/impg-cn-edges.bin" "$M/impg"; echo "22ea631+523c1d7 proto/syng-cn-edges" > "$M/commit"
  log "push: $(cat "$M/commit") md5 $(md5sum < "$M/impg" | cut -c1-8)";;
node)
  mkdir -p "$N/bin"; cp "$M/impg" "$M/commit" "$N/bin/"
  printf '#!/bin/bash\nexec singularity -s exec -B /scratch /scratch/guarracino/tmp/impg-paper/fair-tux/ubuntu2404 env LD_LIBRARY_PATH=%s/lib PATH=/usr/bin:/bin %s/bin/impg "$@"\n' "$L" "$N" > "$N/wrap"; chmod +x "$N/wrap"
  log "node $(hostname -s): $("$N/wrap" --version) $(cat "$N/bin/commit") md5 $(md5sum < "$N/bin/impg" | cut -c1-8); variants: $("$N/wrap" genotype cos --help | grep -c 'edge-gaf') edge-gaf lines";;
graph)
  SET=$2; CPUS=$3; ALN=${4:-impgd}; HN=$([ "$ALN" = impgd ] && echo tux07 || echo tux08); SFX=$([ "$ALN" = impgd ] || echo ".$ALN")
  case $SET in pilot) SS=$PILOT; GD=$M0/tux09/pilot/$ALN;; holdout) SS=$(cat "$L/samples.txt"); GD=$M0/$HN/run/$ALN;; *) log "unknown set $SET"; exit 1;; esac
  O=$N/graph.$SET$SFX${REGS_ONLY:+.test}; mkdir -p "$O/logs" "$O/steps"; export O GD SS XB XG N T R W PILOT S0
  log "start graph $SET $ALN ($GD) on $(hostname -s), cores $CPUS: $(ls -d "$GD"/chr*_* | wc -l) regions, samples $SS"
  awk '{print $3 - $2, $1 "_" $2 "_" $3}' "$RES/cmrgs_refined.hprcy1.bed" | sort -k1,1nr | cut -d' ' -f2 | { if [ -n "${REGS_ONLY:-}" ]; then grep -xF -f <(tr ' ' '\n' <<< "$REGS_ONLY"); else cat; fi; } | taskset -c "$CPUS" xargs -P 4 -I{} bash -c 'set -euo pipefail; r={}; C=${r%%_*}; D=$O/run/$r
    [ ! -s "$D/done" ] || exit 0; mkdir -p "$D"; cd "$D"; cp "$GD/$r/g.gfa" g.gfa
    tm() { local n=$1 s=$2 rc=0; shift 2; /usr/bin/time -f "%e\t%U\t%S\t%M" -o ".t" "$@" || rc=$?; printf "%s\t%s\t%s\t%s\t%s\n" "$r" "$s" "$n" "$rc" "$(tail -1 .t)" >> "$O/steps/$r.tsv"; rm .t; return $rc; }
    python3 -I "$S0/gfa_paths.py" g.gfa > paths.fa; tm bwa_index - "$XB" index -p paths.fa paths.fa > bwa_index.log 2>&1
    for s in $SS; do
      case " $PILOT " in *" $s "*) rd="$R/samtools/fasta/$s/$C/$r/$r.mapped.fasta.gz $R/kfilt/$s/$C/$r/$r.unmapped.fasta.gz";; *) rd="$W/recruit/$s/$r.mapped.fa.gz $W/recruit/$s/$r.unmapped.fa.gz";; esac
      ok=0; for c in 500 250 125 62; do tm bwa.c$c $s bash -c "set -o pipefail; zcat $rd | $XB mem -t $T -p -h 10000 -c $c paths.fa /dev/stdin 2> $s.bwa.log | $XG --gfa g.gfa --sam - --alt-hits 10000 > $s.gaf 2> $s.gfainject.log" && { ok=1; break; }; done
      [ $ok = 1 ]
      tm project $s "$N/wrap" project --gfa g.gfa --gaf $s.gaf --graph-contribution-model length-normalized --weight-queries -o pack-tsv -O $s.pack.tsv -t $T > $s.project.log 2>&1
      e=0; cmp -s $s.pack.tsv <(zcat "$GD/$r/$s.pack.tsv.gz") || e=$?; printf "%s\t%s\t%s\n" "$r" "$s" "$e" >> "$O/pack_check.tsv"
      for v in 0:sqrt-idf a:sqrt-idf-copy b:sqrt-idf ab:sqrt-idf-copy; do n=${v%%:*}; fl=(); case $n in b|ab) fl=(--edge-gaf $s.gaf);; esac; mkdir -p "$O/$n/$r"
        tm cos.$n $s "$N/wrap" genotype cos --graph g.gfa -p $s.pack.tsv --ploidy 2 --top-n 1 --graph-contribution-model length-normalized --node-weight ${v#*:} "${fl[@]}" -t $T > "$O/$n/$r/$s.cos.tsv" 2> "$O/$n/$r/$s.cos.log"
      done
      gzip -1 $s.gaf; rm $s.pack.tsv
    done
    rm -f paths.fa* g.gfa; echo 0 > done' > "$O/logs/graph.log" 2>&1
  log "end graph $SET $ALN: $(ls "$O"/run/*/done | wc -l) regions done; pack equal to r461 (cmp exit): $(cut -f3 "$O/pack_check.tsv" | sort | uniq -c | tr '\n' ' ')";;
syng)
  CPUS=$2; D=$L/r461/run/syng; O=$N/syng; mkdir -p "$O/steps" "$O/logs"; export D O N L T
  log "start syng on $(hostname -s), cores $CPUS: $(ls "$D"/chr*/done | wc -l) chromosomes"
  ls "$D" | grep '^chr' | taskset -c "$CPUS" xargs -P 4 -I{} bash -c 'set -euo pipefail; C={}; mkdir -p "$O/$C"
    for f in "$D/$C"/*.pack; do s=$(basename "$f" .pack)
      for v in 0:sqrt-idf a:sqrt-idf-copy b:sqrt-idf ab:sqrt-idf-copy; do n=${v%%:*}; fl=(); case $n in b|ab) fl=(--edge-features);; esac
        /usr/bin/time -f "%e\t%U\t%S\t%M" -o "$O/$C/.$s.$n.time" "$N/wrap" genotype-infer -a "$D/$C/panel" -p "$f" --gaf "$D/$C/$s.gaf" --target-bed "$D/$C/targets.bed" --ploidy 2 --stitch none \
          --sequence-files "$L/in/partitions/$C.fa.gz" "$L/in/graph-ref/$C.grch38.fa.gz" --node-weight ${v#*:} "${fl[@]}" -t $T -O "$O/$C/$s.$n.calls.tsv" > "$O/$C/$s.$n.log" 2>&1
        printf "cnvar.%s\t%s\t%s\tinfer\t0\t%s\n" "$n" "$C" "$s" "$(tail -1 "$O/$C/.$s.$n.time")" >> "$O/steps/$C.tsv"; rm "$O/$C/.$s.$n.time"
      done
      e=0; cmp -s <(grep -v "^#" "$O/$C/$s.0.calls.tsv") <(grep -v "^#" "$L/r461/syngidf.run/$C/$s.sqrt-idf.calls.tsv") || e=$?
      printf "%s\t%s\t%s\n" "$C" "$s" "$e" >> "$O/baseline_check.tsv"
    done; echo 0 > "$O/$C/done"' > "$O/logs/syng.log" 2>&1
  log "end syng: variant 0 = r461 proto sqrt-idf calls (cmp exit) $(cut -f3 "$O/baseline_check.tsv" | sort | uniq -c | tr '\n' ' ')";;
keep)
  mkdir -p "$M"; case $2 in syng) rsync -a "$N/syng" "$M/";; *) rsync -a "$N/graph.$2" "$M/"
    for d in "$M/graph.$2"/run/*/done; do r=$(basename "$(dirname "$d")"); for n in 0 a b ab; do echo 0 > "$M/graph.$2/$n/$r/done"; done; done;; esac
  log "keep $2: $(du -sh "$M" | cut -f1)";;
score)
  # tux07: 07-score.py on the r461 score mirror (81-rerun461.sh score), methods graph.cn.N (FastGA graphs of SET) and syng.cn.N
  SET=$2; SW=$L/r461/score/W; S=$L/r461/score/tux; B=$L/r461/score/bin
  case $SET in pilot) SS=$PILOT;; holdout) SS=$(cat "$L/samples.txt");; *) log "unknown set $SET"; exit 1;; esac
  X=""; for n in 0 a b ab; do ln -sfn "$M/graph.$SET/$n" "$SW/fair/cn.$SET.$n"; ln -sfn "$M/graph.$SET.impgw/$n" "$SW/fair/cnw.$SET.$n"; X="$X graph.cn.$n=cn.$SET.$n graph.cnw.$n=cnw.$SET.$n syng.cn.$n=syng:cnsyng/$n"; done
  ln -sfn "$M/syng" "$SW/fair/cnsyng"; export PATH=$B:$PATH; cd "$SW"
  SCORE_W=$SW FULL=1 FAIR=1 FAIR_EXTRA="$X" FULL_SAMPLES="$SS" taskset -c 24-39,72-87 python3 -I "$L/r461/scripts/07-score.py" "$SW/fair/score/cnvar.$SET.score.tsv" 16 2> "$SW/fair/score/cnvar.$SET.score.log"
  tail -1 "$SW/fair/score/cnvar.$SET.score.log"; mkdir -p "$M/score"; cp "$SW/fair/score/cnvar.$SET.score.tsv" "$SW/fair/score/cnvar.$SET.score.log" "$M/score/";;
*) log "unknown mode $1"; exit 1;;
esac
