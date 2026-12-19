#!/usr/bin/env bash
# sweepga golden checksum for PR A: run sweepga main and PR A on data/scerevisiae8.fa.gz as tests/test_golden_checksums.rs does
# (gunzipped test_input.fa, `sweepga test_input.fa --paf`), print both sha256, record counts by strand and the records that differ.
# octopus01, builds in 38-invpr-build.sh's sweepga clone with its own /dev/shm target. Usage: 40-invpr-golden.sh SWEEPGA_MAIN SWEEPGA_A
set -euxo pipefail
SM=$1; SA=$2
W=/moosefs/guarracino/tmp/impg-paper/invpr; TD=/dev/shm/guarracino-invpr; DEPS=/tmp/impg-paper/seedfilter/deps/prefix
log() { echo "[$(date '+%F %T %Z')] $*"; }
export PATH=$HOME/.local/bin:$DEPS/bin:$HOME/.cargo/bin:$PATH
export LIBCLANG_PATH=/usr/lib/llvm-7/lib BINDGEN_EXTRA_CLANG_ARGS="-I/usr/lib/llvm-7/lib/clang/7.0.1/include"
export CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib"
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib" LD_LIBRARY_PATH=$DEPS/lib CMAKE_POLICY_VERSION_MINIMUM=3.5
export XDG_CACHE_HOME=$W/xdg-cache PORTABLE=1 CARGO_TARGET_DIR=$TD/sweepga/target   # sweepga finds FastGA by walking up to a dir named target
G=$W/golden; mkdir -p $G; cd $W/sweepga-src
log "start 40-invpr-golden.sh: host $(hostname), sweepga main $SM, PR A $SA, expected checksum on main $(cat tests/golden_data/checksums.txt)"
for v in main:$SM A:$SA; do
  n=${v%%:*}; git checkout -q -f --detach ${v#*:}
  cargo build --release -j 24 > $G/build.$n.log 2>&1
  rm -rf $TD/golden.$n; mkdir -p $TD/golden.$n; cp data/scerevisiae8.fa.gz $TD/golden.$n/test_input.fa.gz; gunzip $TD/golden.$n/test_input.fa.gz
  $CARGO_TARGET_DIR/release/sweepga $TD/golden.$n/test_input.fa --paf > $G/golden.$n.paf 2> $G/golden.$n.log
  log "$n: sha256 $(sha256sum < $G/golden.$n.paf | cut -d' ' -f1), $(wc -l < $G/golden.$n.paf) records, $(awk -F'\t' '{c[$5]++} END {for (s in c) printf "%s %d ", s, c[s]}' $G/golden.$n.paf)"
done
k() { cut -f1-12 "$1" | sort; }
comm -3 <(k $G/golden.main.paf) <(k $G/golden.A.paf) > $G/golden.diff.tsv
log "records only in main: $(comm -23 <(k $G/golden.main.paf) <(k $G/golden.A.paf) | wc -l) (strands $(comm -23 <(k $G/golden.main.paf) <(k $G/golden.A.paf) | cut -f5 | sort | uniq -c | tr '\n' ' ')), only in PR A: $(comm -13 <(k $G/golden.main.paf) <(k $G/golden.A.paf) | wc -l)"
log "end 40-invpr-golden.sh"
