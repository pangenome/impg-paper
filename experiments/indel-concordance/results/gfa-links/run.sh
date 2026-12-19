#!/usr/bin/env bash
# impg graph wrote paths that step one node twice (>n >n) with no L line for that self-loop, so gfa2vcf and vg validate reject the GFA.
# Cause: gfasort unchop merges a chain (e.g. 2,3) but drops the edge from its last to its first node (3->2) as "internal",
# so the path 2,3,2,3 becomes N,N with no N->N link. Build impg a7afac0 as is (base) and with the gfasort fix (fix, local [patch]),
# build each failing yeast12nd chrV graph and the default one with both, and record vg validate, gfa2vcf and the GFA md5.
# Usage: run.sh   (on octopus01, the node with a C++ compiler; inputs in $W/in copied from octopus01 /tmp/impg-paper/filter-paths and octopus07 pafchainer-bridges)
set -euxo pipefail
export TZ=CET-1   # the laptop's zone (CET, UTC+1)
W=/moosefs/guarracino/tmp/impg-paper/gfa-links; SRC=$W/impg-src; GFASORT=$W/gfasort; DEPS=$W/deps; T=24
VG=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin/vg
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
export PATH=$HOME/.local/bin:$DEPS/bin:$HOME/.cargo/bin:$PATH
export LIBCLANG_PATH=/usr/lib/llvm-7/lib BINDGEN_EXTRA_CLANG_ARGS="-I/usr/lib/llvm-7/lib/clang/7.0.1/include"
export CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib"
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib" LD_LIBRARY_PATH=$DEPS/lib CMAKE_POLICY_VERSION_MINIMUM=3.5
export XDG_CACHE_HOME=$W/xdg PORTABLE=1 CARGO_TARGET_DIR=$W/target
cd $W
log "start: host $(hostname), gfasort fix $(git -C $GFASORT rev-parse HEAD) + diff $(git -C $GFASORT diff HEAD | md5sum | cut -c1-8), threads $T"
md5sum in/chrV.fa.gz in/flank_d1000.paf in/pafchainer-best.paf
[ -d $SRC ] || git clone -q --recursive https://github.com/pangenome/impg $SRC
git -C $SRC checkout -q -f --detach a7afac0; git -C $SRC submodule update -q --init --recursive
build() {   # build impg into bin-$1
  [ -x $W/bin-$1/impg ] && return 0
  log "build $1 start: impg $(git -C $SRC rev-parse --short HEAD), gfasort $(grep -A2 'name = "gfasort"' $SRC/Cargo.lock | grep source)"
  (cd $SRC && cargo build --release -j $T) > $W/build-$1.log 2>&1
  mkdir -p $W/bin-$1; for f in impg gfaffix FastGA FAtoGDB GIXmake GIXrm ONEview ALNtoPAF PAFtoALN; do cp $CARGO_TARGET_DIR/release/$f $W/bin-$1/; done
  log "build $1 end"
}
ctest() {   # cargo test of the current source; a failing suite is logged and compared between base and fix
  [ -s $W/cargo-test-$1.log ] || { rc=0; (cd $SRC && cargo test --release -j $T) > $W/cargo-test-$1.log 2>&1 || rc=$?; echo $rc > $W/cargo-test-$1.exit; }
  log "cargo test ($1): exit $(cat $W/cargo-test-$1.exit), $(grep -c '^test result: ok' $W/cargo-test-$1.log) suites ok, failed: $(grep -h '^    [a-z_]*$' $W/cargo-test-$1.log | tr -d ' ' | tr '\n' ' ')"
}
build base
ctest base
grep -q 'patch."https://github.com/pangenome/gfasort"' $SRC/Cargo.toml || printf '\n[patch."https://github.com/pangenome/gfasort"]\ngfasort = { path = "%s" }\n' $GFASORT >> $SRC/Cargo.toml
build fix
ctest fix
printf 'graph\tbuild\toptions\tgfa_md5\tnodes\tlinks\tpath_pairs_without_link\tvg_validate\tgfa2vcf_exit\tvcf_records\n' > $W/gfa-links.tsv
for st in "default|" "sf11|--scaffold-filter 1:1" "seqwish|--gfa-engine seqwish" "flank_d1000|--paf-file $W/in/flank_d1000.paf --no-filter" "pafchainer_best|--paf-file $W/in/pafchainer-best.paf --no-filter"; do
  n=${st%%|*}; read -r -a opt <<< "${st#*|}"
  for b in base fix; do
    D=$W/out/$n.$b; mkdir -p $D
    if [ ! -s $D/impg.gfa ]; then
      t0=$(date +%s)
      PATH=$W/bin-$b:$PATH impg graph --sequence-files $W/in/chrV.fa.gz -g $D/impg.gfa --temp-dir $D --deterministic "${opt[@]}" -t $T > $D/graph.log 2>&1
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
