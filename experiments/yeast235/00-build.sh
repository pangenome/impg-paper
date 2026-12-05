#!/usr/bin/env bash
# Step 0: build htslib and jemalloc (lambda01 has no system copy), then impg at the pinned commit.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
mkdir -p "$ROOT/deps/src" "$ROOT/logs"
cd "$ROOT/deps/src"
if [ ! -f "$DEPS/lib/libhts.a" ]; then
  curl -fsSL -o htslib-$HTSLIB_VERSION.tar.bz2 https://github.com/samtools/htslib/releases/download/$HTSLIB_VERSION/htslib-$HTSLIB_VERSION.tar.bz2
  tar xjf htslib-$HTSLIB_VERSION.tar.bz2
  (cd htslib-$HTSLIB_VERSION && ./configure --prefix="$DEPS" --disable-libcurl --disable-gcs --disable-s3 --with-libdeflate && make -j"$THREADS" && make install)
fi
if [ ! -f "$DEPS/lib/libjemalloc.a" ]; then
  curl -fsSL -o jemalloc-$JEMALLOC_VERSION.tar.bz2 https://github.com/jemalloc/jemalloc/releases/download/$JEMALLOC_VERSION/jemalloc-$JEMALLOC_VERSION.tar.bz2
  tar xjf jemalloc-$JEMALLOC_VERSION.tar.bz2
  (cd jemalloc-$JEMALLOC_VERSION && ./configure --prefix="$DEPS" && make -j"$THREADS" && make install)
fi
[ -d "$IMPG_DIR" ] || git clone "$IMPG_REPO" "$IMPG_DIR"
git -C "$IMPG_DIR" fetch origin
git -C "$IMPG_DIR" checkout --detach "$IMPG_COMMIT"
git -C "$IMPG_DIR" submodule update --init --recursive
cd "$IMPG_DIR"
"$HERE/prof.sh" build "$ROOT/logs" cargo build --release
{ echo "impg_commit $(git rev-parse HEAD)"; echo "htslib $HTSLIB_VERSION jemalloc $JEMALLOC_VERSION"; rustc --version; cargo --version; gcc --version | head -1; "$IMPG" --version; uname -a; nproc; free -g | sed -n 2p; } | tee "$ROOT/logs/versions.${IMPG_COMMIT:0:7}.txt"
ldd "$IMPG" | tee -a "$ROOT/logs/versions.${IMPG_COMMIT:0:7}.txt"
