#!/usr/bin/env bash
# Why does a near-identical target sequence (S288C#0 itself, or ABA#0) remove FastGA's S288C#0-to-S. kudriavzevii (CR85#0) alignments?
# FastGA keeps, for each query k-mer, only the target k-mers sharing its LONGEST prefix (adaptive seed), FastGA.c new_merge_thread.
# Test: cap the longest prefix by indexing with a shorter k (GIXmake -k K); if the mechanism is right, CR85 coverage returns next to ABA.
# Builds AndreaGuarracino/FASTGA at 9263a1f (the commit fastga-rs 0a0a2b9 vendors, impg main 0c18dc1), then runs on octopus01:
#   minimal reproducer (whole genome and chrV): pair = S288C.fa vs CR85.fa; one-file = S288C_CR85.fa vs itself; near = S288C.fa vs CR85_ABA.fa
#   k test: pair and near with indices built at k = 40 (default), 32, 24, 20, 16
# Output: $W/runs/NAME.paf/.time/.log, $W/res/11-*.tsv; $W/mech.done at the end.
set -euxo pipefail
W=/tmp/impg-paper/fastga-ctx
K=/tmp/impg-paper/kudria
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
T=32   # GIXmake refuses more than 32 threads
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
mkdir -p $W/res $W/runs $W/tmp
log "build FASTGA 9263a1f"
[ -d $W/FASTGA ] || git clone -q -b pangenome https://github.com/AndreaGuarracino/FASTGA $W/FASTGA
git -C $W/FASTGA checkout -q 9263a1fb16e7cc0f320be4c510bf15598742e0c2
make -C $W/FASTGA -j16 FAtoGDB GIXmake GIXrm FastGA ALNtoPAF > $W/build.log 2>&1   # all targets: BEDtoANO fails to link on octopus01 (no -lpthread)
B=$W/FASTGA; export PATH=$B:$PATH   # FastGA runs FAtoGDB, GIXmake, GIXrm, ALNtoPAF from PATH
log "built: $(git -C $B rev-parse HEAD)"
F=$W/fa; rm -rf $F; mkdir -p $F
cp $K/fa/S288C.fa $K/fa/CR85.fa $K/ctx/fa/ABA.fa $F/
cat $F/S288C.fa $F/CR85.fa > $F/S288C_CR85.fa
cat $F/CR85.fa $F/ABA.fa > $F/CR85_ABA.fa
for s in S288C CR85 ABA; do awk -v h=">$s#" '/^>/{k=(index($0,h)==1 && $1 ~ /#chrV$/)} k' $F/$s.fa > $F/chrV_$s.fa; done
cat $F/chrV_S288C.fa $F/chrV_CR85.fa > $F/chrV_S288C_CR85.fa
cat $F/chrV_CR85.fa $F/chrV_ABA.fa > $F/chrV_CR85_ABA.fa
for f in $F/*.fa; do log "$(basename $f): $(grep -c '>' $f) sequences, $(grep -v '>' $f | tr -d '\n' | wc -c) bp"; done
# run NAME DIR QUERY TARGET: FastGA -pafx -f11 in DIR (indices found there or built by FastGA)
run() { n=$1; d=$2; shift 2; log "start $n in $d: FastGA -pafx -T$T -f11 $*"
  (cd $d && $TIME -v -o $W/runs/$n.time $B/FastGA -pafx -T$T -f11 -P$W/tmp "$@" > $W/runs/$n.paf 2> $W/runs/$n.log)
  log "end $n: $(wc -l < $W/runs/$n.paf) records, wall $(grep Elapsed $W/runs/$n.time | awk '{print $NF}'), maxRSS $(grep Maximum $W/runs/$n.time | awk '{print $NF}') KiB"; }
for p in "" chrV_; do
  run ${p}pair $F ${p}S288C.fa ${p}CR85.fa
  run ${p}onefile $F ${p}S288C_CR85.fa ${p}S288C_CR85.fa
  run ${p}near $F ${p}S288C.fa ${p}CR85_ABA.fa
done
for k in 40 32 24 20 16; do
  d=$W/k$k; rm -rf $d; mkdir -p $d; cp $F/S288C.fa $F/CR85.fa $F/CR85_ABA.fa $d/
  for s in S288C CR85 CR85_ABA; do
    log "index $s k=$k"
    (cd $d && $B/FAtoGDB $s.fa && $B/GIXmake -T$T -P$W/tmp -k$k $s.1gdb) >> $d/index.log 2>&1
  done
  run k${k}_pair $d S288C.1gdb CR85.1gdb
  run k${k}_near $d S288C.1gdb CR85_ABA.1gdb
done
L="pair onefile near chrV_pair chrV_onefile chrV_near"; for k in 40 32 24 20 16; do L="$L k${k}_pair k${k}_near"; done
python3 -I $K/scripts/08-loss.py $W/res/11-mechanism.raw.tsv $(for n in $L; do echo $n=$W/runs/$n.paf; done)
# chrV runs: 08-loss.py divides by the whole S288C#0 (12,242,942 bp); rescale to S288C#0 chrV (583,092 bp)
awk -F'\t' -v OFS='\t' 'NR==1{print; next} $1~/^chrV_/{for(i=5;i<=7;i++) $i=sprintf("%.4f",$i*12242942/583092)} $3=="CR85#0"' $W/res/11-mechanism.raw.tsv > $W/res/11-mechanism.tsv
( echo -e "run\twall\tuser_s\tsys_s\tmaxrss_kib"
  for n in $L; do echo -e "$n\t$(grep Elapsed $W/runs/$n.time | awk '{print $NF}')\t$(grep 'User time' $W/runs/$n.time | awk '{print $NF}')\t$(grep 'System time' $W/runs/$n.time | awk '{print $NF}')\t$(grep Maximum $W/runs/$n.time | awk '{print $NF}')"; done ) > $W/res/11-mechanism.time.tsv
cat $W/res/11-mechanism.tsv $W/res/11-mechanism.time.tsv
touch $W/mech.done
log done
