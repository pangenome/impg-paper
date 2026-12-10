#!/usr/bin/env bash
# Build the comparison harness: base = h-base, candidate = h-NEW. Builds release and debug.
# Usage: 04-build-harness.sh NEW LABEL "RUSTFLAGS_EXTRA"   -> $W/hb-LABEL-NEW/target/{release,debug}/coitrees-harness
set -euxo pipefail
E=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/env.sh; if [ -f "$E" ]; then source "$E"; fi
W=${W:-/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/coitrees}
new=$1; label=$2; extra=$3
d=$W/hb-$label-$new
rm -rf "$d"; mkdir -p "$d"
cp -r "$W/scripts/harness/src" "$d/"
sed "s#@BASE@#$W/h-base#; s#@NEW@#$W/h-$new#" "$W/scripts/harness/Cargo.toml.in" > "$d/Cargo.toml"
cd "$d"
echo "[$(date -Is)] build harness $label base=h-base new=h-$new RUSTFLAGS_extra='$extra'"
RUSTFLAGS="${RUSTFLAGS:-} $extra" cargo build --release 2>&1 | tail -5
RUSTFLAGS="${RUSTFLAGS:-} $extra" cargo build 2>&1 | tail -5
"$d/target/release/coitrees-harness" which
echo "[$(date -Is)] built $d"
