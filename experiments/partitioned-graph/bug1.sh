#!/usr/bin/env bash
# Bug 1: impg graph on all-N input, before (d98a430) and after (fix1), FastGA and wfmash.
# Inputs: n.fa (AIS#2#chrIV:997514-1002513, 5,000 N) and mixed.fa (n.fa + two 20 kb S. cerevisiae chrV regions).
set -euxo pipefail
Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235
S=$Y/ci-tmp/partfix
B=$S/bug1; mkdir -p $B; cd $B
export PATH=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin:$PATH
cp $Y/analysis/yeast12/graph/allN-repro/n.fa n.fa
{ cat n.fa; samtools faidx $Y/input/yeast12.fa 'S288C#0#chrV:100001-120000' 'AIS#1#chrV:100001-120000' 2>/dev/null || samtools faidx $Y/input/yeast12.fa $(grep -m2 '#chrV' $Y/input/yeast12.fa.fai | awk '{print $1":100001-120000"}'); } > mixed.fa
grep '>' mixed.fa
for v in d98a430 fix1; do
  IMPG=$S/target-$v/release/impg; [ $v = d98a430 ] && IMPG=$Y/impg-d98a430/target/release/impg
  for a in fastga wfmash; do
    for in in n mixed; do
      o=$B/$v.$a.$in; rm -rf $o.tmp; mkdir -p $o.tmp
      set +e
      /usr/bin/time -f '%e %M' -o $o.time taskset -c 0-31 $IMPG graph --sequence-files $B/$in.fa -g $o.gfa --aligner $a --temp-dir $o.tmp -t 8 > $o.log 2>&1
      rc=$?
      set -e
      echo "RESULT $v $a $in exit $rc wall_s,maxrss_kib $(tail -1 $o.time)"
      if [ $rc -eq 0 ]; then python3 -I $Y/scripts/gfa_check.py $o.gfa $B/$in.fa 2> $o.check.log | tail -1 | sed "s/^/CHECK $v $a $in /"; else grep -m3 -i 'error' $o.log | sed "s/^/ERR $v $a $in /"; fi
    done
  done
done
touch $B/done
