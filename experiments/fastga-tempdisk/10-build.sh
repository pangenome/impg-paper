#!/usr/bin/env bash
# Builds the sweepga CLI at 81ee448 (the rev impg 9d150ec pins; it runs the same FastGA binary, md5 8d744479) and mashdist
# (sweepga's Mash sketches, as `--sparsify tree/giant` computes them). Usage: 10-build.sh   (on lambda01)
source "$(dirname "$0")/alt.sh"
C=~/.cargo/bin/cargo
# htslib and jemalloc from yeast235/scripts/00-build.sh (lambda01 has no system copy), as for the impg builds
DEPS=$ROOT/deps/prefix
export CPATH=$DEPS/include LIBRARY_PATH=$DEPS/lib PKG_CONFIG_PATH=$DEPS/lib/pkgconfig CFLAGS="-I$DEPS/include" CXXFLAGS="-I$DEPS/include" \
  LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib" RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib"
taskset -c $BUILD_CPUS $C install --locked --git https://github.com/pangenome/sweepga --rev 81ee4488bd85215fa695e0bf7723b2550d889998 --root "$W/sweepga-81ee448" --target-dir "$W/sweepga-target"
# fastga-rs looks for FastGA next to the executable first (as impg's build.rs copies it): link the utilities there
for b in "$W"/sweepga-target/release/build/fastga-rs-*/out/{FastGA,ALNtoPAF,FAtoGDB,GIXmake,GIXrm,ONEview,PAFtoALN}; do [ -x "$b" ] && ln -sf "$b" "$W/sweepga-81ee448/bin/"; done
(cd "$W/scripts/mashdist" && CARGO_TARGET_DIR=$W/mashdist-target taskset -c $BUILD_CPUS $C build --release)
"$SWEEPGA" --version; ls -l "$MASHDIST"
log "FastGA binaries: $(md5sum ~/.cache/sweepga/*/FastGA "$W/sweepga-81ee448/bin/FastGA" "$IMPG_DIR/target/release/FastGA" | tr '\n' ' ')"
