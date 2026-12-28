#!/usr/bin/env bash
# The homologs of impg against homologs that we project through the CIGAR of the PAF without impg (projection.cpp) and join up to 25 kb. Usage: 29-projection.sh build (octopus01); 29-projection.sh run
set -euxo pipefail
source /moosefs/guarracino/tmp/impg-paper/similarity-check/scripts/config.sh
if [ $1 = build ]; then /usr/bin/g++ -O2 -std=c++14 $W/scripts/projection.cpp -o $W/bin/projection; exit; fi
timed projection $W/bin/projection <(cat $W/bed/genes.bed $W/bed/windows.bed) < $PAF > $L/projection.tsv
$PY $W/scripts/29-projection.py $W $L
