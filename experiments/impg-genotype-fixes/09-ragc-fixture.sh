#!/usr/bin/env bash
# Build the ragc test fixture: two small samples compressed by agc 2.1 (archive format 2) with -k 17 -s 1000 -t 1, so
# contigs span several segments and both raw and LZ groups.
# Usage: 09-ragc-fixture.sh OUTDIR   (lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
S=$(cd "$(dirname "$0")" && pwd); O=$1; mkdir -p "$O"; cd "$O"
python3 -I "$S/ragc_fixture.py" "$O"
"$AGC21" create -k 17 -s 1000 -t 1 -d -o agc21.agc s1.fa s2.fa
log "fixture: $(stat -c %s agc21.agc) bytes, FASTA $(stat -c %s s1.fa) + $(stat -c %s s2.fa) bytes"
