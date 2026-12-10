#!/usr/bin/env bash
# 15-fastga-selfmode.sh stopped at self1_yeast11 on octopus01: FastGA "IO write ... _pair.*.C failed", /tmp had 4.5 GB free.
# The same yeast11 comparison on lambda01 (NVMe): FastGA with yeast11 given twice (two-genome mode, what fastga-rs runs) or once (true self mode,
# FastGA.c SELF = (argc == 2)), each with the default k=40 index and with a k=16 index (GIXmake -k16). FASTGA 9263a1f, -pafx -T32 -f11.
# Output: $W/runs/NAME.{paf,time,log}, $W/res/16-selfmode-yeast11.tsv (13-loss-all.py), $W/res/16-selfmode-yeast11.time.tsv; $W/selfy11.done at the end.
set -euxo pipefail
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/fastga-ctx/mech
Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235/input/yeast11.fa
T=32
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
mkdir -p $W/runs $W/res $W/tmp $W/k40 $W/k16
log "build FASTGA 9263a1f"
[ -d $W/FASTGA ] || git clone -q -b pangenome https://github.com/AndreaGuarracino/FASTGA $W/FASTGA
git -C $W/FASTGA checkout -q 9263a1fb16e7cc0f320be4c510bf15598742e0c2
make -C $W/FASTGA -j16 FAtoGDB GIXmake GIXrm FastGA ALNtoPAF > $W/build.log 2>&1
B=$W/FASTGA; export PATH=$B:$PATH   # FastGA runs FAtoGDB, GIXmake, GIXrm, ALNtoPAF from PATH
log "built: $(git -C $B rev-parse HEAD)"
for k in 40 16; do cp $Y $W/k$k/yeast11.fa; log "index yeast11 k=$k: $(grep -c '>' $W/k$k/yeast11.fa) sequences"
  (cd $W/k$k && $B/FAtoGDB yeast11.fa && /usr/bin/time -v -o $W/runs/idx_k$k.time $B/GIXmake -T$T -P$W/tmp -k$k yeast11.1gdb) > $W/k$k/index.log 2>&1
  log "indexed k=$k: wall $(grep Elapsed $W/runs/idx_k$k.time | awk '{print $NF}')"; done
run() { n=$1; d=$2; shift 2; log "start $n in $d: FastGA -pafx -T$T -f11 $*"
  (cd $d && /usr/bin/time -v -o $W/runs/$n.time $B/FastGA -pafx -T$T -f11 -P$W/tmp "$@" > $W/runs/$n.paf 2> $W/runs/$n.log)
  log "end $n: $(wc -l < $W/runs/$n.paf) records, wall $(grep Elapsed $W/runs/$n.time | awk '{print $NF}'), maxRSS $(grep Maximum $W/runs/$n.time | awk '{print $NF}') KiB"; }
for k in 40 16; do
  run twoarg_k$k $W/k$k yeast11.1gdb yeast11.1gdb
  run self1_k$k $W/k$k yeast11.1gdb
done
L="twoarg_k40 self1_k40 twoarg_k16 self1_k16"
python3 -I $W/../scripts/13-loss-all.py $W/res/16-selfmode-yeast11.tsv $(for n in $L; do echo $n=$W/runs/$n.paf; done)
( echo -e "run\twall\tuser_s\tsys_s\tmaxrss_kib"
  for n in idx_k40 idx_k16 $L; do f=$W/runs/$n.time; echo -e "$n\t$(grep Elapsed $f | awk '{print $NF}')\t$(grep 'User time' $f | awk '{print $NF}')\t$(grep 'System time' $f | awk '{print $NF}')\t$(grep Maximum $f | awk '{print $NF}')"; done ) > $W/res/16-selfmode-yeast11.time.tsv
for n in $L; do log "$n: $(awk -F'\t' '$1==$6 && $3==$8 && $4==$9' $W/runs/$n.paf | wc -l) identity-diagonal records"; done
cat $W/res/16-selfmode-yeast11.tsv $W/res/16-selfmode-yeast11.time.tsv
touch $W/selfy11.done
log done
