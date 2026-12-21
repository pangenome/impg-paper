#!/usr/bin/env bash
# tux05: sub48 FastGA alignment twice with impg main (new FastGA f43c3a3), against the PAF of impg 9d150ec behind the sub48 results.
# Usage: sbatch -w tux05 -c 32 03-align.sh SCRIPTS_DIR
set -euxo pipefail
source $1/config.sh
A=$N/align; T=/scratch/guarracino/tmp/impg-paper/night-recheck; mkdir -p $A $T
while [ ! -e $N/build-${MAIN:0:7}.done ] || [ ! -e $N/input.done ]; do sleep 30; done
df -h $T
s() { LC_ALL=C sort -S 20G -T $T --parallel 16 $1 | md5sum | cut -c1-32; }
echo -e "run\trecords\tsorted_md5\twall_s\tuser_s\tmax_rss_kb" > $A/align.tsv
echo -e "stored_9d150ec\t$(wc -l < $N/input/sub48.paf)\t$(s $N/input/sub48.paf)\t770\tNA\tNA" >> $A/align.tsv
for k in 1 2; do
  $TIME -f '%e\t%U\t%M' -o $A/$k.time ${BIN[main]} align --sequence-files $N/input/sub48.fa --format paf --aligner fastga --sparsify none -o $T/run$k --temp-dir $T -t 32 -v 2 > $A/$k.log 2>&1
  echo -e "main_run$k\t$(wc -l < $T/run$k/alignments.paf)\t$(s $T/run$k/alignments.paf)\t$(tail -1 $A/$k.time)" >> $A/align.tsv
done
cp $T/run1/alignments.paf $A/sub48.main.paf; cat $A/align.tsv; touch $N/03.done; log done
