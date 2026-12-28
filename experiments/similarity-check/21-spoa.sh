#!/usr/bin/env bash
# Does the POA library of impg return its best alignment? The same sequences in the same order through four builds of SPOA (spoa.cpp):
#   plain  the commit that impg uses (08957f6), no vector instructions, as in the binary of this experiment (built with PORTABLE=1)
#   native the same commit with -march=native, as cargo build --release compiles it by default
#   new    SPOA 4.1.6 with -march=native, which has the correction of the vector traceback (commit 7bb70e7)
#   fixed  plain with spoa.patch: the traceback follows one state of the gap
# Usage: 21-spoa.sh build (octopus01, which has a compiler); 21-spoa.sh run CPUS GB (octopus02), one and pair are its single steps; 21-spoa.sh vector
# compares native with the vector build of impg 46ffa18, a copy of lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/impg-46ffa18/target/release/impg
set -euxo pipefail
[[ $1 != one && $1 != pair ]] || set +x
source /moosefs/guarracino/tmp/impg-paper/similarity-check/scripts/config.sh
O=$L/spoa; V="fixed plain native new"
case $1 in
build)
  cd $W/src
  for x in old:08957f6b87ce4262358a88c6b2c3c7860cf60239 new:c987896674; do
    [ -e spoa-${x%:*}/src/graph.cpp ] || { mkdir -p spoa-${x%:*}; curl -fsSL https://github.com/rvaser/spoa/archive/${x#*:}.tar.gz | tar xz -C spoa-${x%:*} --strip-components 1; }
  done
  [ -e spoa-fixed/src/graph.cpp ] || { cp -r spoa-old spoa-fixed; patch -p1 -d spoa-fixed < $W/scripts/spoa.patch; }
  for x in plain:old: native:old:-march=native new:new:-march=native fixed:fixed:; do
    IFS=: read -r v s f <<< $x; mkdir -p spoa-build-$v; [ -e spoa-build-$v/spoa_config.h ] || sed 's/@SPOA_VERSION@/x/' spoa-$s/src/spoa_config.h.in > spoa-build-$v/spoa_config.h
    /usr/bin/g++ -std=c++17 -O3 -DNDEBUG $f -w -Ispoa-$s/include -Ispoa-build-$v $W/scripts/spoa.cpp spoa-$s/src/{alignment_engine,graph,sisd_alignment_engine,simd_alignment_engine_dispatch,simd_alignment_engine_dispatcher,version}.cpp -o $W/bin/spoa-$v
  done;;
one) # REGION VERSION: all homologs of a region
  o=$O/$2.$3; $W/bin/spoa-$3 < $L/impg/$2/maf > $o.maf 2> $o.score
  if [ $3 = plain ]; then cmp $o.maf $L/impg/$2/maf; fi # the control: the alignment of impg, byte by byte
  echo -e "$2\t$o.maf" | $W/bin/pairs 1 msa 2> $o.log | tail -n +2 > $o.pairs; rm $o.maf;;
pair) # REGION HAPLOTYPE: S288C and one other sequence alone
  o=$O/pair/$2.$3; awk -v h="$3#" '$1 != "s" || index($2, "S288C#0#") == 1 || index($2, h) == 1' $L/impg/$2/maf > $o.maf
  for v in $V; do $W/bin/spoa-$v < $o.maf 2> $o.$v.score > $o.$v.maf; echo -e "$2 $3 $v $(cut -f3- $o.$v.score | tr '\t' ' ')\t$o.$v.maf"; done | $W/bin/pairs 1 msa 2> $o.log | tail -n +2 > $o.pairs; rm $o.maf $o.*.maf $o.*.score;;
vector) # the control of native, byte by byte in the five gene regions
  while read -r c a b n; do
    $W/bin/impg-vector query -a $PAF -i $IDX --sequence-files $FA -r "$c:$a-$b" -d $D -t 1 -o maf --force-large-region > $O/$n.vector.maf 2> $O/$n.vector.log
    $W/bin/spoa-native < $L/impg/$n/maf 2> $O/$n.vector.score | cmp - $O/$n.vector.maf; log "$n: the vector build of impg writes the alignment of native"
  done < $W/bed/genes.bed;;
run)
  rm -f $W/21.done $W/21.failed; trap 'touch $W/21.failed' ERR; rm -rf $O; mkdir -p $O/pair; log "start on $(hostname)"
  awk -F'\t' '$3 == 1 {print "0.7\tbash '$W'/scripts/21-spoa.sh pair", $1, $2}' $W/tables/b.alone.tsv > $O/pair.list
  awk -F'\t' '$2 == "maf" {print $7 * 1.05 / 1048576, $1}' $W/runs.tsv | sort -gr | awk -v s=$W/scripts/21-spoa.sh '{print ($2 ~ /^w/) "\t" $1 "\tbash " s " one " $2}' > $O/regions.list
  for v in $V; do awk -F'\t' -v v=$v '!$1 {print $2 "\t" $3 " " v}' $O/regions.list; done > $O/run.list; for v in $V; do awk -F'\t' -v v=$v '$1 {print $2 "\t" $3 " " v}' $O/regions.list; done >> $O/run.list
  timed spoa_pairs $PY $W/scripts/sched.py $2 $3 < $O/pair.list
  timed spoa_regions $PY $W/scripts/sched.py $2 $3 < $O/run.list
  touch $W/21.done; log done;;
esac
