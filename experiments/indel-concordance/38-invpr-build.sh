#!/usr/bin/env bash
# Build impg for the two inversion PRs on octopus01 (target dirs in /dev/shm: /tmp is 97% full, lld bus-errors on moosefs), from GitHub commits:
# main = impg main, A = impg main + sweepga PR A (flank 2 kb inversion rescue), B = impg PR B (smoothing in node orientation),
# AB = impg PR B + sweepga PR A. The sweepga rev is set in Cargo.toml for the build only, not committed.
# Also runs rustfmt --check on the sweepga changed files and the new test of each PR on its branch and on main (expected to fail on main).
# Binaries go to $W/bin/<name>/. Usage: 38-invpr-build.sh IMPG_MAIN IMPG_B SWEEPGA_MAIN SWEEPGA_A   (full SHAs)
set -euxo pipefail
IM=$1; IB=$2; SM=$3; SA=$4
W=/moosefs/guarracino/tmp/impg-paper/invpr; TD=/dev/shm/guarracino-invpr; DEPS=/tmp/impg-paper/seedfilter/deps/prefix
G=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin
log() { echo "[$(date '+%F %T %Z')] $*"; }
export PATH=$HOME/.local/bin:$DEPS/bin:$HOME/.cargo/bin:$PATH
export LIBCLANG_PATH=/usr/lib/llvm-7/lib BINDGEN_EXTRA_CLANG_ARGS="-I/usr/lib/llvm-7/lib/clang/7.0.1/include"
export CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib"
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib" LD_LIBRARY_PATH=$DEPS/lib CMAKE_POLICY_VERSION_MINIMUM=3.5
export XDG_CACHE_HOME=$W/xdg-cache PORTABLE=1
mkdir -p $W/bin $W/logs; cd $W
log "start 38-invpr-build.sh: host $(hostname), impg main $IM, PR B $IB, sweepga main $SM, PR A $SA, $(cargo --version)"
[ -d impg-src ] || git clone -q https://github.com/pangenome/impg impg-src
[ -d sweepga-src ] || git clone -q https://github.com/pangenome/sweepga sweepga-src
git -C impg-src fetch -q origin; git -C sweepga-src fetch -q origin

# sweepga: new test on PR A, then the same test file on main
cd $W/sweepga-src; export CARGO_TARGET_DIR=$TD/target-sweepga
git checkout -q -f --detach $SA; rustfmt +1.87 --edition 2021 --check src/paf_filter.rs tests/test_inversion_rescue.rs
log "sweepga PR A: rustfmt 1.87 --check of the changed files passed (stable here has no rustfmt, main is not rustfmt-1.87 clean)"
cargo test --release --test test_inversion_rescue > $W/logs/test.sweepga.A.log 2>&1
log "sweepga PR A test: $(grep 'test result' $W/logs/test.sweepga.A.log)"
git checkout -q -f --detach $SM; git show $SA:tests/test_inversion_rescue.rs > tests/test_inversion_rescue.rs
e=0; cargo test --release --test test_inversion_rescue > $W/logs/test.sweepga.main.log 2>&1 || e=$?
log "sweepga main with the PR A test: exit $e (expected non-zero), $(grep -E 'test result|panicked' $W/logs/test.sweepga.main.log | tr '\n' ' ')"
rm tests/test_inversion_rescue.rs

# impg: four builds
cd $W/impg-src; export CARGO_TARGET_DIR=$TD/target-impg
build() {  # NAME IMPG_SHA SWEEPGA_SHA
  git checkout -q -f --detach $2; git submodule update -q --init --recursive
  sed -i "s|pangenome/sweepga\", rev = \"[0-9a-f]*\"|pangenome/sweepga\", rev = \"$3\"|" Cargo.toml
  grep -n 'pangenome/sweepga' Cargo.toml
  log "build $1 start: impg $2, sweepga $3"
  cargo build --release -j 24 > $W/logs/build.$1.log 2>&1
  grep -A2 'name = "sweepga"' Cargo.lock
  local O=$W/bin/$1; mkdir -p $O
  for f in impg gfaffix wfmash FastGA FAtoGDB GIXmake GIXrm ONEview ALNtoPAF PAFtoALN; do cp $CARGO_TARGET_DIR/release/$f $O/; done
  echo "impg $2 + sweepga $3, built $(date '+%F %T %Z') on $(hostname)" > $O/BUILD.txt
  log "build $1 end: $(cat $O/BUILD.txt)"
  git checkout -q -f Cargo.toml Cargo.lock
}
build main $IM $SM
build B $IB $SM
build AB $IB $SA
build A $IM $SA

# impg: new test on PR B, then the same test inserted into main's smooth.rs
T=smooth::tests::test_smooth_gfa_keeps_inverted_path_reverse
git checkout -q -f --detach $IB   # no rustfmt check: impg main itself is not rustfmt-1.87 clean in smooth.rs, CI does not check it
cargo test --release --lib $T > $W/logs/test.impg.B.log 2>&1
log "impg PR B test: $(grep 'test result' $W/logs/test.impg.B.log)"
git checkout -q -f --detach $IM
git show $IB:src/smooth.rs | $G/python3 -I -c '
import sys, re
b = sys.stdin.read(); m = open("src/smooth.rs").read(); k = "    fn keyed_path_sequences(gfa: &str)"
t = b[b.index("    #[test]\n    fn test_smooth_gfa_keeps_inverted_path_reverse"):b.index(k)]
assert m.count(k) == 1; open("src/smooth.rs", "w").write(m.replace(k, t + k))'
e=0; cargo test --release --lib $T > $W/logs/test.impg.main.log 2>&1 || e=$?
log "impg main with the PR B test: exit $e (expected non-zero), $(grep -E 'test result|panicked' $W/logs/test.impg.main.log | tr '\n' ' ')"
git checkout -q -f src/smooth.rs
log "end 38-invpr-build.sh, moosefs $(du -sh $W | cut -f1)"
