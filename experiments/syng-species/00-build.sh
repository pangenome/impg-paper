#!/usr/bin/env bash
# Build impg at a given commit in WORK/impg-<short> on lambda01, plus the syncmer dump helper (syncmers.c linked to the vendored syng seqhash.c).
# Usage: 00-build.sh WORK COMMIT
set -euxo pipefail
W=$1; C=$2
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/env.sh
export TMPDIR=$W/tmp; mkdir -p "$TMPDIR"
D=$W/impg-${C:0:7}
echo "[$(date -Is)] start build impg $C in $D"
[ -d "$D" ] || git clone https://github.com/pangenome/impg.git "$D"
git -C "$D" fetch origin
git -C "$D" checkout --detach "$C"
git -C "$D" submodule update --init --recursive
(cd "$D" && /usr/bin/time -v cargo build --release) 2> "$W/logs/build-impg.time"
"$D/target/release/impg" --version
echo "[$(date -Is)] end build impg; syng vendor $(git -C "$D/vendor/syng" rev-parse HEAD)"
gcc -O3 -o "$W/syncmers" "$(dirname "$0")/syncmers.c" "$D/vendor/syng/seqhash.c" "$D/vendor/syng/utils.c" -I"$D/vendor/syng" -lz -lpthread -lm
echo "[$(date -Is)] built $W/syncmers"
