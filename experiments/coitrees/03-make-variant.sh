#!/usr/bin/env bash
# Make a harness copy of one coitrees commit: a git worktree at h-NAME with the test-only raw_dump
# accessor appended to nosimd.rs, avx.rs and neon.rs, and the package version set to 0.4.0-hNAME. The accessor only reads fields; it is the same
# for every variant, and it is never committed.
# Usage: 03-make-variant.sh NAME COMMIT   (run inside $W; W defaults to the lambda01 work dir)
set -euxo pipefail
W=${W:-/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/coitrees}
name=$1; commit=$2
S=$W/scripts
cd "$W/repo"
git worktree add --detach "$W/h-$name" "$commit"
cat "$S/accessor-nosimd.rs" >> "$W/h-$name/src/nosimd.rs"
cat "$S/accessor-avx.rs" >> "$W/h-$name/src/avx.rs"
cat "$S/accessor-neon.rs" >> "$W/h-$name/src/neon.rs"
# distinct version per copy, so two copies can sit in one Cargo.lock
sed -i "0,/^version = \"0.4.0\"/s//version = \"0.4.0-h${name//[^a-zA-Z0-9]/}\"/" "$W/h-$name/Cargo.toml"
grep -m1 "^version" "$W/h-$name/Cargo.toml"
echo "[$(date -Is)] made h-$name at $(git -C "$W/h-$name" rev-parse --short HEAD)"
git -C "$W/h-$name" diff --stat
