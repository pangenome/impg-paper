#!/usr/bin/env bash
# Every step after the impg runs of 02-impg.sh, on the node that holds their output.
# Usage: sbatch -p highmem -w octopus02 -c 24 --mem 200G --dependency=afterok:JOB --wrap "bash $W/scripts/20-all.sh 24"
set -euxo pipefail
source /moosefs/guarracino/tmp/impg-paper/similarity-check/scripts/config.sh
rm -f $W/20.done $W/20.failed; trap 'touch $W/20.failed' ERR; S=$W/scripts; T=$1
log "start on $(hostname): $($IMPG --version), odgi $(odgi version), $(Rscript --version 2>&1), $($PY -c 'import numpy, sys; print("numpy", numpy.__version__, "python", sys.version.split()[0])')"
bash $S/04-odgi.sh $T
bash $S/03-pairs.sh $T
timed checks $PY $S/11-checks.py $W $L $FA $T
timed strand $PY $S/12-strand.py $W $L
bash $S/29-projection.sh run
timed testA $PY $S/06-odgi-compare.py $W $L $T
timed cmdscale Rscript $S/07-cmdscale.R $W $L $W/cmdscale.tsv
timed testC $PY $S/07-pca.py $W $L $W/cmdscale.tsv
timed eigen $PY $S/17-eigen.py $W $L $W/bin/eigen-0.33.3 $W/bin/eigen-0.34.2
timed join $PY $S/08-pairs-join.py $W $L $SPECIES $T
timed testB $PY $S/09-identity.py $W $L
timed haplotypes $PY $S/13-haplotypes.py $W $L
timed jaccard_identity $PY $S/24-jaccard-identity.py $W $L
while read -r c a b n; do $IMPG query -a $PAF -i $IDX --sequence-files $FA -r "$c:$a-$b" -d 0 -o paf -t 1 > $L/fig2.$n.paf 2> $L/fig2.$n.paf.log; done < $W/bed/genes.bed  # the command of panel b
timed fig2 $PY $S/14-fig2.py $W $L
bash $S/05-known.sh
bash $S/10-signs.sh
bash $S/10-signs-yeast.sh $T
bash $S/15-alone.sh $T
bash $S/15-longest.sh $T 190
bash $S/21-spoa.sh run $T 200
timed spoa $PY $S/21-spoa.py $W $L
bash $S/21-spoa.sh vector
bash $S/25-alone-all.sh $T 195
bash $S/26-second.sh run $T; bash $S/26-second.sh table
bash $S/27-vector.sh $T 195
bash $S/28-truth.sh $((T / 3))
bash $S/22-gfaffix.sh $((T / 2))
bash $S/23-threads.sh
bash $S/19-defects.sh
$PY $S/18-runs.py $W
touch $W/20.done; log done
