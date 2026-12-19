#!/usr/bin/env bash
# SIFT's IDF node weight in impg genotype cos (user 2026-12-19): on the holdout graphs of 54-holdout-run.sh (impg 32933b8, --deterministic),
# per region and sample: bwa-mem2 + gfainject + impg project as 54-holdout-run.sh (the holdout deleted its packs), then impg genotype cos
# (proto/genotype-idf = main 831df81 + --node-weight) once per variant: none (baseline), idf, sqrt-idf, idf with --node-mask none.
# Tools: impgd (FastGA default, graphs on tux07) and impgw (wfmash, graphs copied from tux05 to tux09). Packs kept, GAFs deleted.
# Layout as the holdout: 2 runners per node (24-39,72-87 and 0-15,48-63), 4 jobs x 8 threads, GNU time per step into
# L/idf/steps/TOOL.KEY.tsv: tool, key, sample, step, exit, wall s, user s, sys s, peak RSS KiB.
# Usage: 75-idf-run.sh setup TOOL | run TOOL CPUS | job TOOL KEY
set -euxo pipefail
S0=$(cd "$(dirname "$0")" && pwd)
export TZ=America/Phoenix; log() { echo "[$(date -Is)] $*" >&2; }
L=/scratch/guarracino/tmp/impg-paper/holdout; W=$L/in; R=$W/cosigt-run/results; I=$L/idf; M=/moosefs/guarracino/impg-paper/genotype-human-idf
XB=$L/wrap/bwa-mem2; XG=$L/wrap/gfainject; B=$I/wrap-impg; T=8; NJ=4
PILOT="HG00438 HG00621 HG00673 HG00733 HG00735"; SAMPLES="$PILOT $(cat "$L/samples.txt")"
VARIANTS="none idf sqrt-idf idf.nomask"
vflags() { case $1 in none) echo "--node-weight none";; idf) echo "--node-weight idf";; sqrt-idf) echo "--node-weight sqrt-idf";; idf.nomask) echo "--node-weight idf --node-mask none";; *) log "unknown variant $1"; exit 1;; esac; }
reads() { case " $PILOT " in *" $1 "*) echo "$R/samtools/fasta/$1/$C/$r/$r.mapped.fasta.gz $R/kfilt/$1/$C/$r/$r.unmapped.fasta.gz";; *) echo "$W/recruit/$1/$r.mapped.fa.gz $W/recruit/$1/$r.unmapped.fa.gz";; esac; }
MODE=$1; TOOL=$2
case $MODE in
setup)
  mkdir -p "$I/bin" "$I/$TOOL" "$I/steps" "$I/logs"; cp "$M/bin/impg" "$I/bin/impg"; md5sum "$I/bin/impg"
  printf '#!/bin/bash\n# impg proto/genotype-idf (lambda01 build) in the Ubuntu 24.04 sandbox of the holdout runs\nexec singularity -s exec -B /scratch /scratch/guarracino/tmp/impg-paper/fair-tux/ubuntu2404 env LD_LIBRARY_PATH=%s/lib %s/bin/impg "$@"\n' "$L" "$I" > "$B"; chmod +x "$B"
  "$B" genotype cos --help | grep -q sqrt-idf
  # graphs: the holdout run dir of TOOL on this node, or copied from tux05 (impgw)
  if [ ! -d "$L/run/$TOOL" ]; then rsync -a --include '*/' --include 'g.gfa' --include 'paths.fa' --include 'done' --include '*.cos.tsv' --exclude '*' "tux05:$L/run/$TOOL/" "$L/run/$TOOL/"; fi
  log "setup $TOOL on $(hostname -s): $(ls "$L"/run/$TOOL/*/g.gfa | wc -l) graphs, $(ls "$L"/run/$TOOL/*/paths.fa | wc -l) paths.fa";;
run)
  CPUS=$3; FL=$I/logs/$TOOL.${CPUS//,/_}.failed.tsv; : > "$FL"
  log "start idf $TOOL on $(hostname -s): cores $CPUS ($(taskset -c "$CPUS" nproc) CPUs), $NJ jobs x $T threads, variants $VARIANTS, samples $SAMPLES"
  awk '{print $3 - $2, $1 "_" $2 "_" $3}' "$L/scripts/resources/cmrgs_refined.hprcy1.bed" | sort -k1,1nr | cut -d' ' -f2 |
    taskset -c "$CPUS" xargs -P "$NJ" -I{} bash -c 'bash "'"$S0"'/75-idf-run.sh" job '"$TOOL"' {} > "'"$I/logs"'/'"$TOOL"'.{}.log" 2>&1 || echo -e "{}\t$?" >> "'"$FL"'"'
  nf=$(wc -l < "$FL"); log "end idf $TOOL: $nf failed jobs"; [ "$nf" -eq 0 ];;
job)
  KEY=$3; r=$KEY; C=${KEY%%_*}; G=$L/run/$TOOL/$r; O=$I/$TOOL/$r; TAB=$I/steps/$TOOL.$KEY.tsv
  [ ! -s "$O/done" ] || { log "$TOOL $KEY done before, kept"; exit 0; }
  mkdir -p "$I/$TOOL"; mkdir "$O" 2> /dev/null || { log "$TOOL $KEY started by another runner, skipped"; exit 0; }
  : > "$TAB"; cd "$O"
  step() {   # step SAMPLE NAME COMMAND
    local rc=0 tf=$O/.$1.$2.time
    /usr/bin/time -f '%e\t%U\t%S\t%M' -o "$tf" bash -c "set -euo pipefail; $3" || rc=$?
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$TOOL" "$KEY" "$1" "$2" "$rc" "$(tail -1 "$tf")" >> "$TAB"
    log "$TOOL $KEY $1 $2: exit $rc, wall/user/sys/RSS $(tail -1 "$tf" | tr '\t' ' ')"; rm -f "$tf"; return "$rc"; }
  log "start $TOOL $KEY: CPUs $(taskset -cp $$ | sed 's/.*: //'), graph $(md5sum < "$G/g.gfa" | cut -c1-8)"
  step - bwa_index "$XB index -p $O/paths.fa $G/paths.fa 2> $O/bwa_index.log"
  for s in $SAMPLES; do
    ok=0; for c in 500 250 125 62; do
      step "$s" "bwa.c$c" "zcat $(reads $s) | $XB mem -t $T -p -h 10000 -c $c $O/paths.fa /dev/stdin 2> $O/$s.bwa.log | $XG --gfa $G/g.gfa --sam - --alt-hits 10000 > $O/$s.gaf 2> $O/$s.gfainject.log" && { ok=1; break; }; done
    [ "$ok" = 1 ]
    step "$s" project "$B project --gfa $G/g.gfa --gaf $O/$s.gaf --graph-contribution-model length-normalized --weight-queries -o pack-tsv -O $O/$s.pack.tsv -t $T > $O/$s.project.log 2>&1"
    for v in $VARIANTS; do
      mkdir -p "$O/$v"
      step "$s" "cos.$v" "$B genotype cos --graph $G/g.gfa -p $O/$s.pack.tsv --ploidy 2 --top-n 1 --graph-contribution-model length-normalized $(vflags $v) -t $T > $O/$v/$s.cos.tsv 2> $O/$v/$s.cos.log"
    done
    # baseline check: the none call against the holdout's call of the same graph
    e=0; cmp -s <(grep -v '^#' "$O/none/$s.cos.tsv") <(grep -v '^#' "$G/$s.cos.tsv") || e=$?
    printf '%s\t%s\t%s\n' "$r" "$s" "$e" >> "$O/baseline_check.tsv"
    log "$r $s: $(wc -l < "$s.gaf") GAF records, none = holdout call: exit $e; calls $(for v in $VARIANTS; do grep -v '^#' "$v/$s.cos.tsv" | head -1 | cut -f9; done | tr '\n' ' ')"
    rm "$s.gaf"
  done
  rm -f paths.fa.*; for v in $VARIANTS; do echo 0 > "$v/done"; done; echo 0 > "$O/done"; log "end $TOOL $KEY";;
*) log "unknown mode $MODE"; exit 1;;
esac
