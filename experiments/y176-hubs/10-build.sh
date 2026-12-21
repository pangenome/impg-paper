#!/usr/bin/env bash
# Build impg 9d150ec (pangenome/impg main) on octopus01 with the stage_dump9 debug driver as an example (no impg source change),
# in the build env of fig3-impg-main/build.sh, so the binaries run on every octopus node.
# Usage: W=... 10-build.sh   (on octopus01); binaries in $W/target/release/{impg,gfaffix,examples/stage_dump9}
set -euxo pipefail
export TZ=CET-1   # the laptop's zone; octopus lacks the tzdata zone files
W=${W:-/moosefs/guarracino/tmp/impg-paper/y176-hubs-9d150ec}; S=$(dirname "$(readlink -f "$0")"); C=9d150eceb12466aadcfa43a4e135ab757fd69c43
SRC=$W/impg-src; DEPS=/tmp/impg-paper/seedfilter/deps/prefix
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
export PATH=$HOME/.local/bin:$DEPS/bin:$HOME/.cargo/bin:$PATH
export LIBCLANG_PATH=/usr/lib/llvm-7/lib BINDGEN_EXTRA_CLANG_ARGS="-I/usr/lib/llvm-7/lib/clang/7.0.1/include"
export CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig
export CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib"
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib" LD_LIBRARY_PATH=$DEPS/lib CMAKE_POLICY_VERSION_MINIMUM=3.5
export XDG_CACHE_HOME=$W/xdg-cache PORTABLE=1 CARGO_TARGET_DIR=$W/target
mkdir -p "$W" "$XDG_CACHE_HOME"
[ -d "$SRC" ] || git clone -q --recursive https://github.com/pangenome/impg "$SRC"
git -C "$SRC" fetch -q origin; git -C "$SRC" checkout -q -f --detach $C; git -C "$SRC" submodule update -q --init --recursive
[ -z "$(git -C "$SRC" status --porcelain --untracked-files=no)" ] || { log "tracked files changed in $SRC"; exit 1; }
cp "$S/stage_dump9.rs" "$SRC/examples/stage_dump9.rs"
cd "$SRC"; log "build start impg $(git rev-parse HEAD), $(cargo --version), host $(hostname)"
cargo build --release --locked -j 24 --bins --example stage_dump9
# run_gfaffix looks for gfaffix next to the running executable
ln -sf ../gfaffix "$CARGO_TARGET_DIR/release/examples/gfaffix"
log "build end: $("$CARGO_TARGET_DIR/release/impg" --version), $(ls -la "$CARGO_TARGET_DIR/release/examples/stage_dump9")"
