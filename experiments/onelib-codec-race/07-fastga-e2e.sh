#!/usr/bin/env bash
# Usage: W=... 07-fastga-e2e.sh. FastGA end to end with b (fork head 7d8b5e0) and pr (onelib-ae38ddc), each in its own directory
# with its own .1gdb/.gix: AIC_0 vs ASG_0 and y9 vs y9, -T32, as .1aln (-1:) and as PAF (-pafx). Compares md5 of the sorted
# PAF, of the sorted .1aln records (ONEview.b, lines ! and < dropped) and of the sorted ALNtoPAF -x -T1 round trip.
set -euxo pipefail
W=${W:-/scratch/guarracino/tmp/impg-paper/onelib-pr}; B=$W/bin
log() { echo "[$(date '+%F %T %Z')] $*"; }
log "start 07-fastga-e2e on $(hostname), load $(cut -d' ' -f1-3 /proc/loadavg)"
out=$W/res/e2e.tsv; mkdir -p $W/res; echo -e "variant\tcase\tform\trc\twall_s\trecords\tmd5_sorted" > $out
for v in b pr; do D=$W/e2e/$v; rm -rf $D; mkdir -p $D; cp $W/in/AIC_0.fa $W/in/ASG_0.fa $W/in/y9.fa $D/
  ( cd $D; export PATH=$W/src/$v:$PATH TMPDIR=$D
    for c in "aic_asg AIC_0 ASG_0" "y9 y9 y9"; do set -- $c
      rc=0; /usr/bin/time -f %e -o $1.1aln.time FastGA -1:$1.1aln -T32 $2.fa $3.fa 2> $1.1aln.err || rc=$?
      m=$($B/ONEview.b $1.1aln | grep -v '^[!<]' | sort | md5sum | cut -c1-12); n=$($B/ONEview.b $1.1aln | grep -c '^A')
      echo -e "$v\t$1\t1aln\t$rc\t$(tail -1 $1.1aln.time)\t$n\t$m" >> $out
      m=$($B/ALNtoPAF.b -x -T1 $1.1aln | sort | md5sum | cut -c1-12)
      echo -e "$v\t$1\t1aln_roundtrip\t$rc\tNA\t$n\t$m" >> $out
      rc=0; /usr/bin/time -f %e -o $1.paf.time FastGA -pafx -T32 $2.fa $3.fa > $1.paf 2> $1.paf.err || rc=$?
      echo -e "$v\t$1\tpafx\t$rc\t$(tail -1 $1.paf.time)\t$(wc -l < $1.paf)\t$(sort $1.paf | md5sum | cut -c1-12)" >> $out
      log "variant $v case $1 done"
    done )
done
column -t $out
for f in 1aln 1aln_roundtrip pafx; do for c in aic_asg y9; do
  log "$c $f: distinct md5 over b and pr: $(awk -F'\t' -v c=$c -v f=$f '$2==c && $3==f {print $7}' $out | sort -u | wc -l)"; done; done
log "end 07-fastga-e2e"
