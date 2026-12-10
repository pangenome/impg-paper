#!/usr/bin/env bash
# Tests and property checks on the final branch tip (default dfcd765 = 475a7ca + avx + neon + hybrid), base 05a282d:
# nosimd and AVX2 natively, NEON as aarch64 musl under qemu-user. Output: logs/*.final*, logs/20-final.done
set -euxo pipefail
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/coitrees
C=${1:-dfcd765}
source "$W/../env.sh"
rm -f "$W/logs/20-final.done"
J=16
[ -d "$W/final" ] || git -C "$W/repo" worktree add -q --detach "$W/final" "$C"
[ "$(git -C "$W/final" rev-parse --short=7 HEAD)" = "$C" ]
CARGO_BUILD_JOBS=$J bash "$W/scripts/02-tests.sh" nosimd "" final
CARGO_BUILD_JOBS=$J bash "$W/scripts/02-tests.sh" avx2 "-C target-feature=+avx2" final
[ -d "$W/h-final" ] || bash "$W/scripts/03-make-variant.sh" final "$C"
CARGO_BUILD_JOBS=$J bash "$W/scripts/04-build-harness.sh" final nosimd ""
CARGO_BUILD_JOBS=$J bash "$W/scripts/04-build-harness.sh" final avx2 "-C target-feature=+avx2"
w=$("$W/hb-avx2-final/target/release/coitrees-harness" which); echo "$w"; grep -q AVXCOITree <<< "$w"
bash "$W/scripts/05-prop.sh" "$W/hb-nosimd-final" nosimd-final &
p1=$!
bash "$W/scripts/05-prop.sh" "$W/hb-avx2-final" avx2-final &
p2=$!
# NEON
Q=$W/qemu/root/usr/bin/qemu-aarch64-static
export CARGO_TARGET_AARCH64_UNKNOWN_LINUX_MUSL_LINKER=rust-lld CARGO_TARGET_AARCH64_UNKNOWN_LINUX_MUSL_RUNNER=$Q
unset RUSTFLAGS   # env.sh adds a -Wl,-rpath link arg that rust-lld rejects
for prof in debug release; do
  flag=""; [ "$prof" = release ] && flag="--release"
  (cd "$W/final" && CARGO_TARGET_DIR="$W/target-tests/neon-final" cargo test -j $J --target aarch64-unknown-linux-musl $flag 2>&1) > "$W/logs/tests.neon.final.$prof.log"
  echo "[$(date -Is)] neon test final $prof: $(grep -E '^test result' "$W/logs/tests.neon.final.$prof.log" | awk '{p+=$4; f+=$6} END{print p" passed, "f" failed"}')"
done
d=$W/hb-neon-final
rm -rf "$d"; mkdir -p "$d"; cp -r "$W/scripts/harness/src" "$d/"
sed "s#@BASE@#$W/h-base#; s#@NEW@#$W/h-final#" "$W/scripts/harness/Cargo.toml.in" > "$d/Cargo.toml"
(cd "$d" && cargo build -j $J --release --target aarch64-unknown-linux-musl && cargo build -j $J --target aarch64-unknown-linux-musl)
mkdir -p "$d/target/release" "$d/target/debug"
for p in release debug; do
  printf '#!/usr/bin/env bash\nexec %s %s "$@"\n' "$Q" "$d/target/aarch64-unknown-linux-musl/$p/coitrees-harness" > "$d/target/$p/coitrees-harness"
  chmod +x "$d/target/$p/coitrees-harness"
done
w=$("$d/target/release/coitrees-harness" which); echo "$w"; grep -q NeonCOITree <<< "$w"
bash "$W/scripts/05-prop.sh" "$d" neon-final
wait "$p1"; wait "$p2"
for l in nosimd-final avx2-final neon-final; do tail -n 1 "$W/logs/prop.$l.release.log" "$W/logs/prop.$l.debug.log"; done
for f in "$W"/logs/tests.*.final.*.log; do echo "$f $(grep -E '^test result' "$f" | awk '{p+=$4; f+=$6} END{print p" passed, "f" failed"}')"; done
echo "[$(date -Is)] end 20-final"
touch "$W/logs/20-final.done"
