#!/usr/bin/env bash
# Same calls with a later impg main? (user 2026-12-26) FastGA, wfmash and SYNG on the 5 pilot people, 326 CMRG regions, 30X, --deterministic graphs,
# with impg COMMIT, against the 38-person run of impg 9d150ec (91-full38.sh), which holds the same 5 people. Same scripts, inputs and nodes, no timing.
#   build           lambda01: impg COMMIT in its own clone, binaries to M/impg
#   submit          octopus01: one Slurm job per tool on the node of the 38-person run (its inputs are there), 32 CPUs
#   task TOOL       tux node: 54-holdout-run.sh graph and sample phase, calls and graph checksums to M/TOOL
#   check           graphs with the same md5 and call files with the same rows as the 38-person run -> M/check.tsv
set -euxo pipefail
C=46ffa187482172f0ab481c863f9a390ee36347d4; S0=$(cd "$(dirname "$0")" && pwd); P="HG00438 HG00621 HG00673 HG00733 HG00735"
M=/moosefs/guarracino/impg-paper/genotype-human-main-${C:0:7}; O=/moosefs/guarracino/impg-paper/genotype-human-full38; L=/scratch/guarracino/tmp/impg-paper/holdout; N=$L/main-${C:0:7}
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }; mkdir -p "$M/logs"
case $1 in
build)
  source /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/env.sh; D=$ROOT/impg-${C:0:7}
  [ -d "$D" ] || git clone -q https://github.com/pangenome/impg.git "$D"; git -C "$D" checkout -q --detach "$C"; git -C "$D" submodule update --init --recursive -q
  cd "$D"; log "build $C"; taskset -c 64-127,192-255 nice cargo build --release -j 32; mkdir -p "$M/impg"
  for b in impg ALNtoPAF FAtoGDB FastGA GIXmake GIXrm ONEview PAFtoALN gfaffix wfmash; do cp "target/release/$b" "$M/impg/"; done
  git rev-parse HEAD > "$M/impg.commit"; log "built $("$M/impg/impg" --version), md5 $(md5sum < "$M/impg/impg" | cut -c1-8)";;
submit)
  mkdir -p "$M/scripts"; cp "$S0"/54-holdout-run.sh "$S0"/gfa_paths.py "$S0"/112-rerun-main.sh "$M/scripts/"; [ "$(cat "$M/impg.commit")" = "$C" ]
  for x in impgd:tux09 impgw:tux08 syng:tux09; do t=${x%:*}
    sbatch --parsable -p tux -w "${x#*:}" -c 32 --mem 120G -t 12:00:00 -J "main.$t" -o "$M/logs/$t.log" --wrap "bash $M/scripts/112-rerun-main.sh task $t"; done;;
task)
  T=$2; mkdir -p "$N/$T/wrap"; rsync -a "$M/impg" "$M/impg.commit" "$N/$T/"; df -h /scratch >&2
  printf '#!/bin/bash\nexec singularity -s exec -B /scratch /scratch/guarracino/tmp/impg-paper/fair-tux/ubuntu2404 env LD_LIBRARY_PATH=%s/lib PATH=%s/impg:/usr/bin:/bin %s/impg/impg "$@"\n' "$L" "$N/$T" "$N/$T" > "$N/$T/wrap/impg"; chmod +x "$N/$T/wrap/impg"
  export RUN=$N/$T/run IMPGB=$N/$T/wrap/impg IMPGC=$N/$T/impg.commit COSGAF=1 SAMPLES_ONLY="$P"; cp=$(taskset -cp $$ | sed 's/.*: //'); log "start $T on $(hostname -s), CPUs $cp"
  for ph in graph sample; do bash "$M/scripts/54-holdout-run.sh" run "$T" "$cp" $ph; done
  [ "$T" = syng ] || (cd "$N/$T/run/$T"; for r in chr*_*/; do md5sum "$r/g.gfa"; done) > "$M/$T.gfa.md5"
  rsync -a --exclude 'paths.fa*' --exclude 'panel.*' --exclude '*.gaf*' --exclude '*.gfa' --exclude '*.pack*' "$N/$T/run/" "$M/$T/"; log "end $T";;
check)
  { printf 'method\tgraphs\tgraphs_same_md5\tcall_files\tcall_files_same\trows\trows_same\n'
  for x in impgd:tux09 impgw:tux08 syng:tux09; do t=${x%:*}; h=${x#*:}; g=NA; e=NA
    [ "$t" = syng ] || { g=$(wc -l < "$M/$t.gfa.md5"); e=$(comm -12 <(sort "$M/$t.gfa.md5") <(sort "$O/$h/$t.gfa.md5") | wc -l); }
    f=0; fs=0; r=0; rs=0
    for c in $(cd "$M/$t/$t"; for s in $P; do ls */"$s".cos.tsv */"$s".default.calls.tsv 2> /dev/null || [ $? = 2 ]; done); do
      read -r n s < <(awk 'NR == FNR {a[FNR] = $0; next} {n++; s += ($0 == a[FNR])} END {print n + 0, s + 0}' <(grep -v '^#' "$O/$h/run/$t/$c") <(grep -v '^#' "$M/$t/$t/$c"))
      f=$((f + 1)); fs=$((fs + (n == s && n > 0))); r=$((r + n)); rs=$((rs + s)); done
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$t" "$g" "$e" $f $fs $r $rs; done; } > "$M/check.tsv"; column -t "$M/check.tsv";;
*) log "unknown mode $1"; exit 1;;
esac
