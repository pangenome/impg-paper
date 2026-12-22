#!/usr/bin/env bash
# octopus09: exact 200 bp queries at the two ends of every region of hprc-index (400 regions), what an edge-only TPA mode would align
set -euo pipefail
cd /scratch/guarracino/tmp/impg-paper/hprc-index/tpaoff; source scripts/config.sh; mkdir -p edge400; export IMPG_AFTER R
one() { $IMPG_AFTER query -i idx/after.t48.impg --alignment-list lists/tpa.txt --sequence-list $R/lists/fa.txt -r $2 -o bed -d 0 -t 1 -v 0 > edge400/$1.tmp && mv edge400/$1.tmp edge400/$1.bed; }
export -f one
tail -n +2 $R/lists/regions.tsv | awk -F'\t' '{print $1".left", $3":"$4"-"$4+200; print $1".right", $3":"$5-200"-"$5}' | xargs -P 20 -L 1 bash -c 'one $0 $1'
echo "files $(ls edge400/*.bed | wc -l)"
