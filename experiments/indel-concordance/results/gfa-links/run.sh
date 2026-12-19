#!/usr/bin/env bash
# impg graph wrote paths that step one node twice (>n >n) with no L line for that self-loop, so gfa2vcf and vg validate reject the GFA.
# Cause: gfasort unchop merges a chain (e.g. 2,3) but drops the edge from its last to its first node (3->2) as "internal",
# so the path 2,3,2,3 becomes N,N with no N->N link. Build impg at BASE and at FIX (same code, gfasort with the fix, pangenome/gfasort#9),
# build each failing yeast12nd chrV graph and the default one with both, and record vg validate, gfa2vcf and the GFA md5 in $W/BASE7-FIX7/.
# (fa5e6f1 ran this with FIX = a7afac0 + local [patch] of gfasort, results in a7afac0/.) Usage: run.sh BASE FIX   (on octopus01, the node with a C++ compiler; inputs in $G/in copied from octopus01 /tmp/impg-paper/filter-paths and octopus07 pafchainer-bridges)
set -euxo pipefail
export TZ=CET-1   # the laptop's zone (CET, UTC+1)
BASE=$1; FIX=$2; G=/moosefs/guarracino/tmp/impg-paper/gfa-links; SRC=$G/impg-src; DEPS=$G/deps; T=24; W=$G/${BASE:0:7}-${FIX:0:7}
VG=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin/vg
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
export PATH=$HOME/.local/bin:$DEPS/bin:$HOME/.cargo/bin:$PATH
export LIBCLANG_PATH=/usr/lib/llvm-7/lib BINDGEN_EXTRA_CLANG_ARGS="-I/usr/lib/llvm-7/lib/clang/7.0.1/include"
export CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib"
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib" LD_LIBRARY_PATH=$DEPS/lib CMAKE_POLICY_VERSION_MINIMUM=3.5
export XDG_CACHE_HOME=$G/xdg PORTABLE=1 CARGO_TARGET_DIR=$G/target
mkdir -p $W; cd $G
log "start: host $(hostname), base $BASE, fix $FIX, threads $T, output $W"
md5sum in/chrV.fa.gz in/flank_d1000.paf in/pafchainer-best.paf
[ -d $SRC ] || git clone -q --recursive https://github.com/pangenome/impg $SRC
git -C $SRC fetch -q origin '+refs/heads/*:refs/remotes/origin/*'
build() {   # build impg commit $2 into bin-$1
  [ -x $W/bin-$1/impg ] && return 0
  git -C $SRC checkout -q -f --detach $2; git -C $SRC submodule update -q --init --recursive
  log "build $1 start: impg $(git -C $SRC rev-parse --short HEAD), gfasort $(grep -A2 'name = "gfasort"' $SRC/Cargo.lock | grep source)"
  (cd $SRC && cargo build --release -j $T) > $W/build-$1.log 2>&1
  mkdir -p $W/bin-$1; for f in impg gfaffix FastGA FAtoGDB GIXmake GIXrm ONEview ALNtoPAF PAFtoALN; do cp $CARGO_TARGET_DIR/release/$f $W/bin-$1/; done
  log "build $1 end"
}
build base $BASE
build fix $FIX
printf 'graph\tbuild\toptions\tgfa_md5\tnodes\tlinks\tpath_pairs_without_link\tvg_validate\tgfa2vcf_exit\tvcf_records\n' > $W/gfa-links.tsv
for st in "default|" "sf11|--scaffold-filter 1:1" "seqwish|--gfa-engine seqwish" "flank_d1000|--paf-file $G/in/flank_d1000.paf --no-filter" "pafchainer_best|--paf-file $G/in/pafchainer-best.paf --no-filter"; do
  n=${st%%|*}; read -r -a opt <<< "${st#*|}"
  for b in base fix; do
    D=$W/out/$n.$b; mkdir -p $D
    if [ ! -s $D/impg.gfa ]; then
      t0=$(date +%s)
      PATH=$W/bin-$b:$PATH impg graph --sequence-files $G/in/chrV.fa.gz -g $D/impg.gfa --temp-dir $D --deterministic "${opt[@]}" -t $T > $D/graph.log 2>&1
      log "$n $b: graph in $(($(date +%s) - t0)) s"
    fi
    miss=$(awk -F'\t' 'BEGIN {f["+"] = "-"; f["-"] = "+"} $1 == "L" {l[$2 $3 ">" $4 $5]; l[$4 f[$5] ">" $2 f[$3]]}
      $1 == "P" {k = split($3, s, ","); for (i = 1; i < k; i++) if (!((s[i] ">" s[i + 1]) in l)) m++} END {print m + 0}' $D/impg.gfa)
    vrc=0; $VG validate $D/impg.gfa > $D/vg-validate.log 2>&1 || vrc=$?; vgv="exit $vrc: $(tail -1 $D/vg-validate.log)"
    rc=0; PATH=$W/bin-$b:$PATH impg gfa2vcf -g $D/impg.gfa -r S288C#0#chrV -o $D/impg.vcf -t $T > $D/gfa2vcf.log 2>&1 || rc=$?
    rec=NA; [ $rc = 0 ] && rec=$(grep -vc '^#' $D/impg.vcf)
    log "$n $b: missing links $miss, vg '$vgv', gfa2vcf exit $rc $(tail -1 $D/gfa2vcf.log)"
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' $n $b "${opt[*]:-none}" $(md5sum < $D/impg.gfa | cut -c1-32) $(grep -c '^S' $D/impg.gfa) $(grep -c '^L' $D/impg.gfa) $miss "$vgv" $rc $rec >> $W/gfa-links.tsv
  done
done
cat $W/gfa-links.tsv >&2
log "end"
