#!/usr/bin/env bash
# odgi unchop (as PGGB after gfaffix: odgi build, odgi unchop, odgi sort -p Ygs) of the impg 4c9ab4f1 graph of one region,
# to $W/cosigt-mode/graph-unchop/REGION/g.gfa, logging node counts before and after.
# Usage: 26-unchop-graphs.sh REGION
set -euxo pipefail
source "$(dirname "$0")/config.sh"
r=$1; F=/moosefs/guarracino/impg-paper/genotype-human-full; O=$W/cosigt-mode/graph-unchop/$r
ODGI=$CS/0e337caa17af96219156ee4b1ba6847f.simg
mkdir -p "$O"; cd "$O"
apptainer exec -B "$F" -B "$W" "$ODGI" odgi build -g "$F/graph/$r/g.gfa" -o g.og
apptainer exec -B "$W" "$ODGI" odgi unchop -i g.og -o u.og
apptainer exec -B "$W" "$ODGI" odgi sort -p Ygs -i u.og -o s.og
apptainer exec -B "$W" "$ODGI" odgi view -i s.og -g > g.gfa
log "$r: nodes $(grep -c '^S' "$F/graph/$r/g.gfa") -> $(grep -c '^S' g.gfa), paths $(grep -c '^P' g.gfa)"
rm g.og u.og s.og; echo 0 > done
