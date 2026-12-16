#!/usr/bin/env bash
# Build impg 4c9ab4f (pangenome/impg main) on lambda01 with the stage_dump debug driver as an example (no impg source change).
# Usage: W=... 00-build.sh   (on lambda01); binaries in $W/impg-4c9ab4f/target/release/{impg,examples/stage_dump}
set -euxo pipefail
export TZ=MST7
W=${W:-/scratch/guarracino/tmp/impg-paper/y176-hubs}; S=$(dirname "$(readlink -f "$0")"); C=4c9ab4f1e3decdf689d92b72e97a17bb21fb983e
B=$W/impg-4c9ab4f
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p "$W"
[ -d "$B" ] || git clone -q https://github.com/pangenome/impg "$B"
git -C "$B" fetch -q origin; git -C "$B" checkout -q -f --detach $C; git -C "$B" submodule update -q --init --recursive
[ -z "$(git -C "$B" status --porcelain --untracked-files=no)" ] || { log "tracked files changed in $B"; exit 1; }
cp "$S/stage_dump.rs" "$B/examples/stage_dump.rs"
log "build start impg $(git -C "$B" rev-parse HEAD)"
cd "$B"; source /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/env.sh   # lambda01 build env (the Guix daemon refuses connections)
cargo build --release --locked -j 48 --bins --example stage_dump
# impg looks for gfaffix and the FastGA utilities next to its own executable
for f in gfaffix wfmash FastGA FAtoGDB GIXmake GIXrm ONEview ALNtoPAF PAFtoALN; do ln -sf ../$f target/release/examples/$f; done
log "build end: $(target/release/impg --version), $(ls -la target/release/examples/stage_dump)"
