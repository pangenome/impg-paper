#!/usr/bin/env bash
# SIMD trees: AVX2 (avx.rs) natively on lambda01 and NEON (neon.rs) as aarch64 musl binaries under qemu-user.
# Base = 05a282d, candidate = d07c152 (475a7ca + avx commit + neon commit).
# 1. coitrees test suite, debug and release, base and simd worktrees, for each target
# 2. property check (harness prop) base vs candidate, release and debug, for each target
# Output: logs/tests.{avx2,neon}.*, logs/prop.{avx2,neon}-simd.*, done file logs/13-simd.done
set -euxo pipefail
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/coitrees
source "$W/../env.sh"
rm -f "$W/logs/13-simd.done"
J=8   # keep compile jobs low: lambda01 is shared and other benchmarks may be running
# --- AVX2
echo "[$(date -Is)] start AVX2 tests"
CARGO_BUILD_JOBS=$J bash "$W/scripts/02-tests.sh" avx2 "-C target-feature=+avx2" base simd
for wt in base simd; do
  # the test binaries must contain AVXCOITree code, proof that avx.rs was compiled and used
  bin=$(find "$W/target-tests/avx2-$wt/debug/deps" -maxdepth 1 -name 'query-*' -type f -perm -u+x)
  n=$(nm -C $bin | grep -c 'AVXCOITree')
  echo "avx2 $wt: AVXCOITree symbols in debug query test binary: $n"; [ "$n" -gt 0 ]
done
[ -d "$W/h-simd" ] || bash "$W/scripts/03-make-variant.sh" simd d07c152
CARGO_BUILD_JOBS=$J bash "$W/scripts/04-build-harness.sh" simd avx2 "-C target-feature=+avx2"
w=$("$W/hb-avx2-simd/target/release/coitrees-harness" which); echo "$w"; grep -q 'AVXCOITree' <<< "$w"
bash "$W/scripts/05-prop.sh" "$W/hb-avx2-simd" avx2-simd
# --- NEON under qemu
Q=$W/qemu/root/usr/bin/qemu-aarch64-static
"$Q" --version | head -1
export CARGO_TARGET_AARCH64_UNKNOWN_LINUX_MUSL_LINKER=rust-lld CARGO_TARGET_AARCH64_UNKNOWN_LINUX_MUSL_RUNNER=$Q
unset RUSTFLAGS   # env.sh adds a -Wl,-rpath link arg that rust-lld rejects
for wt in base simd; do
  for prof in debug release; do
    flag=""; [ "$prof" = release ] && flag="--release"
    echo "[$(date -Is)] start neon test $wt $prof"
    (cd "$W/$wt" && CARGO_TARGET_DIR="$W/target-tests/neon-$wt" cargo test -j $J --target aarch64-unknown-linux-musl $flag 2>&1) | tee "$W/logs/tests.neon.$wt.$prof.log"
    echo "[$(date -Is)] end neon test $wt $prof: $(grep -E '^test result' "$W/logs/tests.neon.$wt.$prof.log" | awk '{p+=$4; f+=$6} END{print p" passed, "f" failed"}')"
  done
  bin=$(find "$W/target-tests/neon-$wt/aarch64-unknown-linux-musl/debug/deps" -maxdepth 1 -name 'query-*' -type f -perm -u+x)
  n=$(nm -C $bin | grep -c 'NeonCOITree')
  echo "neon $wt: NeonCOITree symbols in debug query test binary: $n"; [ "$n" -gt 0 ]
done
d=$W/hb-neon-simd
rm -rf "$d"; mkdir -p "$d"; cp -r "$W/scripts/harness/src" "$d/"
sed "s#@BASE@#$W/h-base#; s#@NEW@#$W/h-simd#" "$W/scripts/harness/Cargo.toml.in" > "$d/Cargo.toml"
(cd "$d" && cargo build -j $J --release --target aarch64-unknown-linux-musl && cargo build -j $J --target aarch64-unknown-linux-musl)
mkdir -p "$d/target/release" "$d/target/debug"
# 05-prop.sh runs DIR/target/{release,debug}/coitrees-harness: wrap the aarch64 binaries in qemu
for p in release debug; do
  printf '#!/usr/bin/env bash\nexec %s %s "$@"\n' "$Q" "$d/target/aarch64-unknown-linux-musl/$p/coitrees-harness" > "$d/target/$p/coitrees-harness"
  chmod +x "$d/target/$p/coitrees-harness"
done
w=$("$d/target/release/coitrees-harness" which); echo "$w"; grep -q 'NeonCOITree' <<< "$w"   # not tee /dev/stderr: it truncates a redirected log
bash "$W/scripts/05-prop.sh" "$d" neon-simd
echo "[$(date -Is)] end 13-simd"
touch "$W/logs/13-simd.done"
