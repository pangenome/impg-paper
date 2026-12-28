#!/usr/bin/env bash
# impg partition of the 48 haplotypes on the alignments of each filter: do more copies of a gene pull different chromosomes into one partition?
# Usage: partition.sh NAME...   (lambda01, after run.sh; writes $W/part/NAME/partitions.bed and $W/partition.tsv)
set -euxo pipefail
source "$(dirname "$0")/../supp-correctness-cost/config.sh"
W=$Y/ci-tmp/align-filter; FA=$Y/ci-tmp/sub48/input/sub48.fa; H="$(cd "$(dirname "$0")" && pwd)"; mkdir -p $W/part; export W IMPG FA
[ -s $FA.fai ]; ls -l $FA
one() { local O=$W/part/$1; [ ! -e $O/done ] || return 0; mkdir -p $O; /usr/bin/time -v $IMPG partition -a $W/paf/$1.paf -i $W/index/$1.impg --sequence-files $FA -w 100000 -d 25k -o bed --output-folder $O -t 16 -v 1 2> $O/log; [ -s $O/partitions.bed ]; echo ok > $O/done; }; export -f one
printf '%s\n' "$@" | taskset -c $CORES nice -n 10 xargs -P 5 -L 1 bash -euo pipefail -c 'one "$@"' _
taskset -c $CORES python3 -I $H/partition.py $FA.fai $(for n in $(cd $W/part; ls); do echo $n=$W/part/$n/partitions.bed; done) > $W/partition.tsv; column -t -s$'\t' $W/partition.tsv
