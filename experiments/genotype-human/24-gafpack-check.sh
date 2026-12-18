#!/usr/bin/env bash
# impg project -o gafpack|gafpack-column against gafpack (pangenome/gafpack HEAD built in $W/gafpack-src) on COSIGT's
# graphs and GAFs of one region, every sample, all 8 modes (-l, -w, -c on or off), byte for byte. Also against the
# gafpack output COSIGT stored (-l -w). Writes $O/REGION.tsv: region, sample, mode, identical (1/0).
# Usage: IMPG_GAFPACK_BIN=... 24-gafpack-check.sh REGION
set -euxo pipefail
source "$(dirname "$0")/config.sh"
r=$1; C=${r%%_*}; R=$W/cosigt-run/results; O=$W/cosigt-mode/gafpack-check; B=$IMPG_GAFPACK_BIN; GP=$W/gafpack-src/target/release/gafpack
mkdir -p "$O"; X=/dev/shm/guarracino-gafpack-check/$r; rm -rf "$X"; mkdir -p "$X"; trap 'rm -rf "$X"' EXIT
g=$R/odgi/view/$C/$r/$r.gfa.gz; : > "$O/$r.tsv"
for s in $PILOT; do
  a=$R/gfainject/$s/$C/$r/$r.gaf.gz
  for l in "" -l; do for w in "" -w; do for c in "" -c; do
    m="gafpack${l}${w}${c}"
    "$GP" --gfa "$g" --gaf "$a" $l $w $c > "$X/gp"
    "$B" project --gfa "$g" --gaf "$a" -o gafpack$([ -z "$c" ] || echo -column) ${l:+--len-scale} ${w:+--weight-queries} -O "$X/impg" -t 1 2> "$X/log"
    echo -e "$r\t$s\t$m\t$(cmp -s "$X/gp" "$X/impg" && echo 1 || echo 0)" >> "$O/$r.tsv"
  done; done; done
  "$B" project --gfa "$g" --gaf "$a" -o gafpack --len-scale --weight-queries -O "$X/impg" -t 1 2> "$X/log"
  echo -e "$r\t$s\tcosigt_stored-l-w\t$(cmp -s <(zcat "$R/gafpack/$s/$C/$r/$r.gafpack.gz") "$X/impg" && echo 1 || echo 0)" >> "$O/$r.tsv"
done
echo 0 > "$O/$r.done"
