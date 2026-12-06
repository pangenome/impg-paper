#!/bin/bash
# Place SGD R64 candidate genes on S288C#0 by sequence (exact match, else anchored edit distance).
set -euxo pipefail
source "$(dirname "$0")/config.sh"
log "start gene placement"
mkdir -p $SGD
cd $SGD
[ -s saccharomyces_cerevisiae.gff.gz ] || curl -sS -fL -O http://sgd-archive.yeastgenome.org/curation/chromosomal_feature/saccharomyces_cerevisiae.gff.gz
zcat saccharomyces_cerevisiae.gff.gz | grep -E '^#!(assembly|date-produced)'
md5sum saccharomyces_cerevisiae.gff.gz
GENES=CUP1-1,CUP1-2,ENA1,ENA2,ENA5,ASP3-1,ASP3-2,ASP3-3,ASP3-4,MAL11,MAL12,MAL13,MAL31,MAL32,MAL33,FLO1,FLO5,FLO9,FLO10,FLO11,PAU3,ARR1,ARR2,ARR3,SUC2
python3 -I $W/scripts/place_genes.py $SGD/saccharomyces_cerevisiae.gff.gz $FA 'S288C#0#' $GENES $W/genes.S288C.tsv
cat $W/genes.S288C.tsv
log "end gene placement"
