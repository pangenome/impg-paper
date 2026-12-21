#!/usr/bin/env bash
# Index build cost on octopus07: impg over 466 TPA (-t 1 and -t 48), Shredtools multi-index over the HPRC r2 bumbl (single-threaded Python),
# impg over the 466 merged PAF (-t 48, for E1). GNU time -v per run; table $R/tables/index.tsv
set -euxo pipefail
source $(dirname $0)/config.sh
mkdir -p $R/idx $R/tables $R/time
T=$R/tables/index.tsv
[ -f $T ] || echo -e "run\ttool\tinput\tthreads\twall_s\tuser_s\tsys_s\tmax_rss_kb\texit\tindex_bytes\tside_index_bytes" > $T
# impg writes one .tpa.idx per TPA file (record offsets) beside the input on first read: delete them before each impg TPA run so every run builds them
clean_side() { log "side files to delete: $(ls $R/tpa/ | grep -c '\.tpa\.idx$' || true)"; find $R/tpa -maxdepth 1 -name '*.tpa.idx' -delete; }
side_bytes() { find $1 -maxdepth 1 -name "$2" -printf '%s\n' | awk '{s+=$1} END{print s+0}'; }
run() { # name tool input threads index_file side_dir side_glob cmd...
  local name=$1 tool=$2 input=$3 th=$4 idx=$5 sd=$6 sg=$7; shift 7
  log "start $name on $(hostname), load $(cut -d" " -f1-3 /proc/loadavg): $*"
  set +e; $TIME -v -o $R/time/$name.time "$@" > $R/logs/$name.out 2> $R/logs/$name.err; ec=$?; set -e
  log "end $name exit $ec, load $(cut -d" " -f1-3 /proc/loadavg)"; tail -5 $R/logs/$name.err
  w=$(awk -F': ' '/Elapsed \(wall clock\)/{n=split($2,a,":"); s=0; for(i=1;i<=n;i++) s=s*60+a[i]; print s}' $R/time/$name.time)
  u=$(awk -F': ' '/User time/{print $2}' $R/time/$name.time); s=$(awk -F': ' '/System time/{print $2}' $R/time/$name.time)
  m=$(awk -F': ' '/Maximum resident/{print $2}' $R/time/$name.time)
  echo -e "$name\t$tool\t$input\t$th\t$w\t$u\t$s\t$m\t$ec\t$(stat -c %s $idx)\t$(side_bytes $sd "$sg")" >> $T
  [ $ec -eq 0 ]
}
STEP=${1:-all}
if [[ $STEP == tpa48 ]]; then
  # 48 threads with the 466 .tpa.idx present (built serially by an earlier run): with none present, 48 threads rebuild the same .tpa.idx
  # concurrently (octopus07 attempt 2026-12-21: GRCh38 .tpa.idx rebuilt 1,826 times in 7 min, 0 bytes when stopped)
  [ $(ls $R/tpa | grep -c '\.tpa\.idx$') -eq 466 ]
  run impg.tpa.t48.warm impg tpa466_idx_present 48 $R/idx/tpa.t48.impg $R/tpa '*.tpa.idx' $IMPG index --alignment-list $R/lists/tpa.txt -i $R/idx/tpa.t48.impg -t 48 -v 1
fi
if [[ $STEP == tpa1 ]]; then
  # 1 thread from scratch (.tpa.idx deleted first), then the index must equal the 48-thread one
  clean_side; run impg.tpa.t1 impg tpa466 1 $R/idx/tpa.t1.impg $R/tpa '*.tpa.idx' $IMPG index --alignment-list $R/lists/tpa.txt -i $R/idx/tpa.t1.impg -t 1 -v 1
  log "md5 t1 vs t48"; md5sum $R/idx/tpa.t1.impg $R/idx/tpa.t48.impg
fi
if [[ $STEP == all || $STEP == shred ]]; then
  cp $R/shred/$BUMBL.bumbl.bi $R/shred/$BUMBL.bumbl.bi.published
  run shred.index shredtools bumbl_${BUMBL} 1 $R/shred/$BUMBL.bumbl.bi.rebuilt $R/shred none env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 $ENV/bin/shredtools index --multi $R/shred/$BUMBL.bumbl -o $R/shred/$BUMBL.bumbl.bi.rebuilt -v
  log "md5 rebuilt vs published"; md5sum $R/shred/$BUMBL.bumbl.bi.rebuilt $R/shred/$BUMBL.bumbl.bi.published
fi
if [[ $STEP == all || $STEP == paf ]]; then
  # PAF symlinked into $R/paf so any side file (.gzi) lands in scratch, not in the shared data directory
  mkdir -p $R/paf; while read f; do ln -sf $f $R/paf/; done < $R/lists/paf.txt; ls $R/paf/*.paf.gz > $R/lists/paf.local.txt
  run impg.paf.t48 impg paf466 48 $R/idx/paf.t48.impg $R/paf '*.gzi' $IMPG index --alignment-list $R/lists/paf.local.txt -i $R/idx/paf.t48.impg -t 48 -v 1
fi
log done
