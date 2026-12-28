#!/usr/bin/env bash
# The best rules of the four ideas again on the four CMRG depths, calls in again/
set -euxo pipefail
B=/moosefs/guarracino/impg-paper/genotype-above-2x; A=$B/rule/again; n=$SLURM_CPUS_PER_TASK; P=$B/env/bin/python
for t in cmrg-1X cmrg-2X cmrg-5X cmrg-hprc; do
  (cd $B/ideas/ties/scripts; for i in impgd syng; do $P call.py $n $i $t $A/ties/mate-pairs.$i.$t.tsv.gz mate-pairs; done)
  (cd $B/ideas/depth/scripts; for i in impgd syng; do $P depth.py points $i $t $n > $A/depth/points.$i.$t.tsv 2> $A/depth/points.$i.$t.log; done)
  (cd $B/ideas/two-inputs/scripts; $P two.py $t two $n $A/two/two.$t.tsv.gz; $P two.py $t one.syng $n $A/two/one.syng.$t.tsv.gz)
done
cd $A/reads/scripts; for i in impgd syng; do bash make.sh $i tune cmrg-1X cmrg-2X cmrg-5X cmrg-hprc; done
