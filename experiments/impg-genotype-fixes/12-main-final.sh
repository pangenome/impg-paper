#!/usr/bin/env bash
# Rerun the reproductions of defects (a), (b), (c) and (d) with one impg build, into OUTDIR.
# Usage: 12-main-final.sh IMPG OUTDIR   (lambda01)
set -euxo pipefail
S=$(cd "$(dirname "$0")" && pwd); BIN=$1; O=$2; mkdir -p "$O"
bash "$S/02-tpa-subset.sh" "$BIN" "$O"
bash "$S/03-agc21.sh" "$BIN" "$O"
bash "$S/04-cos-target-path.sh" "$BIN" "$O"
bash "$S/07-weight-queries.sh" "$BIN" "$O/d" 1
