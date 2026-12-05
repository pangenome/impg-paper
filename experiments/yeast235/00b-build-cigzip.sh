#!/usr/bin/env bash
# Step 0b: build cigzip (PAF -> TPA) at the pinned commit.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
[ -d "$ROOT/cigzip" ] || git clone "$CIGZIP_REPO" "$ROOT/cigzip"
git -C "$ROOT/cigzip" fetch origin
git -C "$ROOT/cigzip" checkout --detach "$CIGZIP_COMMIT"
cd "$ROOT/cigzip"
"$HERE/prof.sh" build-cigzip "$ROOT/logs" cargo build --release
{ echo "cigzip_commit $(git rev-parse HEAD)"; "$CIGZIP" --version; } | tee -a "$ROOT/logs/versions.txt"
