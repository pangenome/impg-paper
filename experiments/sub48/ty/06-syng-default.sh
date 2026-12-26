#!/usr/bin/env bash
# octopus05, after 01-run.sh: the SYNG tiles again with the default search of impg 46ffa18 (4, then 3, then 2 syncmers in a row, #470) next to e6a5f90 (5 in a row, the numbers of unique.tsv).
# Usage: sbatch -w octopus05 -c 16 --wrap "bash 06-syng-default.sh"
set -euxo pipefail
W=/scratch/guarracino/tmp/impg-paper/ty48; M=/moosefs/guarracino/tmp/impg-paper; S=$M/ty48/scripts; O=$M/ty48/default; mkdir -p $O; cd $W
for b in e6a5f90 46ffa18; do export I=/moosefs/guarracino/tools/impg-main-$b/impg b; $I --version; md5sum $I; mkdir -p proj/syng.$b
  echo "[$(date '+%F %T %Z')] $b start"
  awk '{print NR-1 "\t" $1}' windows.tsv | xargs -P 16 -L1 bash -c '$I query -a sub48.syng --syng-max-chain-gap 30000 -r "$1" -d 0 -o bed -t 1 --sequence-files sub48.fa > proj/syng.$b/$0.bed 2> proj/syng.$b/$0.err || { echo "failed $b $0"; exit 255; }'
  python3 -I $S/classify_rows.py windows.tsv repeats.bed saccharomyces_cerevisiae.gff.gz s288c0_vs_r64.paf proj/syng.$b syng.$b $O/rows.syng.$b.tsv
  echo "[$(date '+%F %T %Z')] $b $(cat proj/syng.$b/*.bed | wc -l) rows, $(cat proj/syng.$b/*.bed | awk '{n += $3 - $2} END {print n}') bp"; done
python3 -I 03-unique.py repeats.bed syng.e6a5f90=$O/rows.syng.e6a5f90.tsv syng.46ffa18=$O/rows.syng.46ffa18.tsv | tee $O/unique.tsv
cmp $O/rows.syng.e6a5f90.tsv rows.syng.tsv && echo "e6a5f90 gives the rows of 01-run.sh again" || echo "rows differ from 01-run.sh (method name column)"
echo ok > $O/done
