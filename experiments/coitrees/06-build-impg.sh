#!/usr/bin/env bash
# Build impg main (4c02c5c) with a chosen coitrees. Usage: 06-build-impg.sh NAME SPEC
#   SPEC = crates   : coitrees 0.4.0 from crates.io (impg main as is)
#   SPEC = fork     : [patch.crates-io] coitrees = { git = fork, branch = veb-order-no-clone }
#   SPEC = /abs/dir : [patch.crates-io] coitrees = { path = dir }  (improvement variants)
#   SPEC = diff:/abs/file.diff : impg source patch applied with git apply
#   SPEC = rev:SHA  : [patch.crates-io] coitrees = { git = fork, rev = SHA }
# Output: $W/impg-NAME/target/release/impg, logs/06-build-impg.NAME.log
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/env.sh
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/coitrees
IMPG_COMMIT=4c02c5c
name=$1; spec=$2
d=$W/impg-$name
if [ ! -d "$W/impg-src" ]; then
  git clone https://github.com/pangenome/impg.git "$W/impg-src"
  git -C "$W/impg-src" checkout --detach "$IMPG_COMMIT"
  git -C "$W/impg-src" submodule update --init --recursive
fi
[ "$(git -C "$W/impg-src" rev-parse --short=7 HEAD)" = "$IMPG_COMMIT" ]
rm -rf "$d"
cp -a "$W/impg-src" "$d"
cd "$d"
case "$spec" in
  crates) ;;
  # impg already has a [patch.crates-io] table (handlegraph): add the line inside it
  fork) sed -i '/^\[patch.crates-io\]/a coitrees = { git = "https://github.com/AndreaGuarracino/coitrees", branch = "veb-order-no-clone" }' Cargo.toml ;;
  /*) sed -i "/^\[patch.crates-io\]/a coitrees = { path = \"$spec\" }" Cargo.toml ;;
  diff:*) git apply "${spec#diff:}"; git diff --stat ;;
  rev:*) sed -i "/^\[patch.crates-io\]/a coitrees = { git = \"https://github.com/AndreaGuarracino/coitrees\", rev = \"${spec#rev:}\" }" Cargo.toml ;;
  *) echo "unknown SPEC $spec" >&2; exit 1 ;;
esac
grep -n -A3 "^\[patch.crates-io\]" Cargo.toml
echo "[$(date -Is)] start build impg-$name spec=$spec"
cargo build --release
echo "[$(date -Is)] end build impg-$name"
# which coitrees did cargo resolve
cargo tree -i coitrees --offline | head -3
grep -A3 'name = "coitrees"' Cargo.lock
./target/release/impg --version
