#!/usr/bin/env bash
# Builds impg at IMPG_COMMIT (config.sh) in its own checkout with the lambda01 build env (ci-tmp/env.sh, not Guix),
# and pulls the two COSIGT 4b345e6 containers not in the genotype-check cache (bwa 0.7.18 for the read realignment,
# edlib 1.2.7 with compute_qv for the benchmark module).
# Usage: 00-build.sh
set -euxo pipefail
source "$(dirname "$0")/config.sh"
source "$ROOT/ci-tmp/env.sh"
D=$IMPG_DIR
[ -d "$D" ] || git clone -q https://github.com/pangenome/impg.git "$D"
git -C "$D" fetch -q origin; git -C "$D" checkout -q --detach "$IMPG_COMMIT"
git -C "$D" submodule update --init --recursive -q
log "building impg $(git -C "$D" rev-parse HEAD) in $D, cargo $(cargo --version)"
# full run: rust-lld crashes when it links on /moosefs (2026-12-16, strum_macros), so the target directory is on the local nvme3n1
# and IMPG_BIN points there (impg finds the FastGA binaries of fastga-rs in it)
[ -z "${FULL:-}" ] || export CARGO_TARGET_DIR=$W/impg-target-$IMPG_COMMIT
cd "$D"; timed "$(dirname "$D")/build.tsv" "impg-$IMPG_COMMIT" cargo build --release
"$IMPG_BIN" --version
[ -n "${FULL:-}" ] && exit 0   # the full run uses the pilot containers in $W/containers
mkdir -p "$W/containers"; cd "$W/containers"
for u in docker://davidebolo1993/bwa:0.7.18 docker://davidebolo1993/edlib:1.2.7; do
  f=$(printf '%s' "$u" | md5sum | cut -c1-32).simg
  [ -s "$f" ] || timed "$(dirname "$D")/build.tsv" "pull $u" apptainer pull "$f" "$u"
  log "$u -> $W/containers/$f"
done
