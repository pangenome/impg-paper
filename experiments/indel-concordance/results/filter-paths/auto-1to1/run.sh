#!/usr/bin/env bash
# impg PR auto-1to1-both-aligners: --num-mappings auto becomes 1:1 for wfmash too (was many:many).
# Build impg BEFORE (origin/main) and AFTER (the PR commit) on octopus01, run on yeast12 chrV: impg graph (wfmash, FastGA)
# and impg align --aligner wfmash, compare md5 before/after, then run the CI test suite on AFTER.
# Usage: 27-auto-1to1.sh BEFORE_COMMIT AFTER_COMMIT THREADS   (on octopus01; output in /tmp/impg-paper/auto11)
set -euxo pipefail
export TZ=CET-1   # the laptop's zone (CET, UTC+1)
B=$1; A=$2; T=$3
W=/tmp/impg-paper/auto11; SRC=$W/impg-src; DEPS=/tmp/impg-paper/seedfilter/deps/prefix
FA=/tmp/impg-paper/filter-paths/in/chrV.fa.gz
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
export PATH=$HOME/.local/bin:$DEPS/bin:$HOME/.cargo/bin:$PATH
export LIBCLANG_PATH=/usr/lib/llvm-7/lib BINDGEN_EXTRA_CLANG_ARGS="-I/usr/lib/llvm-7/lib/clang/7.0.1/include"
export CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib"
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib" LD_LIBRARY_PATH=$DEPS/lib CMAKE_POLICY_VERSION_MINIMUM=3.5
export XDG_CACHE_HOME=$W/xdg-cache PORTABLE=1 CARGO_TARGET_DIR=$W/target
mkdir -p $W $XDG_CACHE_HOME
log "start: host $(hostname), before $B, after $A, threads $T, input $FA"
echo "0697a49b18a2063053b81a545f5c1651  $FA" | md5sum -c
[ -d $SRC ] || git clone --recursive https://github.com/pangenome/impg $SRC
git -C $SRC fetch -q origin '+refs/heads/*:refs/remotes/origin/*'
for tag in before after; do
  c=$B; [ $tag = after ] && c=$A
  if [ ! -x $W/bin-$tag/impg ]; then
    git -C $SRC checkout -q -f --detach $c; git -C $SRC submodule update --init --recursive
    log "build $tag start $(git -C $SRC rev-parse HEAD)"
    (cd $SRC && cargo build --release -j 24)
    mkdir -p $W/bin-$tag; for f in impg gfaffix wfmash FastGA FAtoGDB GIXmake GIXrm ONEview ALNtoPAF PAFtoALN; do cp $CARGO_TARGET_DIR/release/$f $W/bin-$tag/; done
    git -C $SRC rev-parse HEAD > $W/bin-$tag/COMMIT
    log "build $tag end"
  fi
  for run in graph_wfmash graph_fastga align_wfmash; do
    D=$W/$tag/$run; rm -rf $D; mkdir -p $D; t0=$(date +%s)
    case $run in
      graph_wfmash) PATH=$W/bin-$tag:$PATH impg graph --sequence-files $FA -g $D/impg.gfa --temp-dir $D --aligner wfmash --deterministic -t $T -v 1 > $D/run.log 2>&1 ;;
      graph_fastga) PATH=$W/bin-$tag:$PATH impg graph --sequence-files $FA -g $D/impg.gfa --temp-dir $D --deterministic -t $T -v 1 > $D/run.log 2>&1 ;;
      align_wfmash) PATH=$W/bin-$tag:$PATH impg align --format paf --sequence-files $FA -o $D/out --aligner wfmash -t $T -v 1 > $D/run.log 2>&1 ;;
    esac
    f=$D/impg.gfa; [ $run = align_wfmash ] && f=$D/out/alignments.paf
    log "$tag $run in $(($(date +%s) - t0)) s: $(grep -o 'num-mappings [^ ,]*' $D/run.log | sort -u | tr '\n' ' ')records $(wc -l < $f), md5 $(md5sum < $f | cut -c1-32)"
    printf "%s\t%s\t%s\t%s\t%s\n" $tag $run "$(cat $W/bin-$tag/COMMIT)" "$(wc -l < $f)" "$(md5sum < $f | cut -c1-32)" >> $W/md5.tsv
  done
done
log "md5 table:"; cat $W/md5.tsv >&2
log "cargo test start (CI flags) on after"
git -C $SRC checkout -q -f --detach $A; git -C $SRC submodule update --init --recursive
CFG=(--config 'profile.release.package.impg.overflow-checks=true')
(cd $SRC && cargo test --release "${CFG[@]}" --lib --bins --tests -- --test-threads=1 && cargo test --release "${CFG[@]}" --doc) > $W/cargo-test.log 2>&1
log "cargo test end: $(grep -c '^test result: ok' $W/cargo-test.log) ok result lines, $(grep -c 'FAILED' $W/cargo-test.log) FAILED lines"
log "done"
