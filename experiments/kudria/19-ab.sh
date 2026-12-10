#!/usr/bin/env bash
# A/B of the FastGA fixes on lambda01 (octopus01 has lower load, but 13 GB free in /tmp, where 15 already failed, and no yeast50 input).
#   A = impg main 0c18dc1 as is (fastga-rs 0a0a2b9, FASTGA 9263a1f), built by 12-allpairs.sh.
#   B = the same impg with a cargo [patch] to fastga-rs 0a0a2b9 + "FastGA self mode when query and target are the same file",
#       whose deps/fastga is FASTGA 9263a1f + "GIXmake: lcp of equal k-mers is KMER" + "FastGA: choose adaptive seeds per target haplotype".
# Runs, 32 threads, load average logged before each:
#   impg align --aligner fastga --sparsify none --format paf (filter on), yeast11 (main case) and yeast50 (holdout, time and memory), order A B A B;
#   FastGA alone on yeast11 -pafx -f11: A and B binaries, file given twice and once, order A2 B1 B2 A1 A2 B1 B2 A1.
# Output: $W/runs/NAME/, $W/res/19-*.tsv; $W/ab.done at the end.
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh   # deps env, PATH with cargo
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/fastga-ctx/ab
P=$W/patches
I=/mnt/nvme3n1/guarracino/impg-paper/yeast235/input
PROF=/mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/prof.sh
S=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/fastga-ctx/scripts
A=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/fastga-ctx/impg-0c18dc1/target/release
B=$W/impg-B/target/release
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
mkdir -p $W/runs $W/res $W/tmp
export TMPDIR=$W/tmp
GIT="git -c user.name=AndreaGuarracino -c user.email=AndreaGuarracino@users.noreply.github.com"
log "build B"
rm -rf $W/fastga-rs $W/impg-B
git clone -q https://github.com/pangenome/fastga-rs $W/fastga-rs
git -C $W/fastga-rs checkout -q -b fix/self-mode-one-arg 0a0a2b9aba5833ca0d5c009cec7b4374f45bd54c
$GIT -C $W/fastga-rs am -q $P/fgrs/*.patch
git -C $W/fastga-rs submodule update --init --recursive
git -C $W/fastga-rs/deps/fastga checkout -q -b fix/group-seeds 9263a1fb16e7cc0f320be4c510bf15598742e0c2
$GIT -C $W/fastga-rs/deps/fastga am -q $P/*.patch
log "fastga-rs $(git -C $W/fastga-rs log --oneline -1), FASTGA $(git -C $W/fastga-rs/deps/fastga log --oneline -1)"
git clone -q https://github.com/pangenome/impg $W/impg-B
git -C $W/impg-B checkout -q --detach 0c18dc133b8ba4566159b0f408402de03f00bb4e
git -C $W/impg-B submodule update --init --recursive
printf '\n[patch."https://github.com/pangenome/fastga-rs"]\nfastga-rs = { path = "%s" }\n' $W/fastga-rs >> $W/impg-B/Cargo.toml
(cd $W/impg-B && XDG_CACHE_HOME=$W/impg-B/.xdg-cache cargo build --release > $W/build-B.log 2>&1)
grep -A2 'name = "fastga-rs"' $W/impg-B/Cargo.lock
for d in $A $B; do log "$d: $(md5sum $d/impg | cut -c1-32) impg, $(md5sum $d/FastGA | cut -c1-32) FastGA, $(md5sum $d/GIXmake | cut -c1-32) GIXmake"; done
load() { echo "load $(cut -d' ' -f1-3 /proc/loadavg) of $(nproc) cores"; }
impg() { n=$1; bin=$2; fa=$3; o=$W/runs/$n; rm -rf $o; mkdir -p $o/tmp; log "start $n: $bin/impg on $fa; $(load)"
  XDG_CACHE_HOME=$o/.xdg-cache TMPDIR=$o/tmp $PROF align $o $bin/impg align --sequence-files $fa --format paf --aligner fastga --sparsify none -o $o/aln --temp-dir $o/tmp -t 32 -v 2
  ln -s aln/alignments.paf $o/out.paf
  log "end $n: $(wc -l < $o/out.paf) records, md5 $(md5sum < $o/out.paf | cut -c1-32); $(tail -1 $o/prof/align.summary.tsv); FastGA calls: $(grep -c 'Calling FastGA' $o/prof/align.log)"
  grep -m2 'Calling FastGA' $o/prof/align.log; }
fastga() { n=$1; bin=$2; shift 2; o=$W/runs/$n; rm -rf $o; mkdir -p $o/tmp; log "start $n: $bin/FastGA -pafx -T32 -f11 $*; $(load)"
  ln -s $I/yeast11.fa $o/yeast11.fa   # FastGA writes a probe file in its working directory: not in the shared input directory
  (cd $o && PATH=$bin:$PATH /usr/bin/time -v -o $o/time $bin/FastGA -v -pafx -T32 -f11 -P$o/tmp "$@" > $o/out.paf 2> $o/log)
  log "end $n: $(wc -l < $o/out.paf) records, md5 $(md5sum < $o/out.paf | cut -c1-32), wall $(grep Elapsed $o/time | awk '{print $NF}'), user $(grep 'User time' $o/time | awk '{print $NF}') s, maxRSS $(grep Maximum $o/time | awk '{print $NF}') KiB"; }
for r in 1 2; do
  impg y11_A_$r $A $I/yeast11.fa
  impg y11_B_$r $B $I/yeast11.fa
done
for r in 1 2; do
  fastga fg_A_twoarg_$r $A yeast11.fa yeast11.fa
  fastga fg_B_onearg_$r $B yeast11.fa
  fastga fg_B_twoarg_$r $B yeast11.fa yeast11.fa
  fastga fg_A_onearg_$r $A yeast11.fa
done
for r in 1 2; do
  impg y50_A_$r $A $I/yeast50.fa
  impg y50_B_$r $B $I/yeast50.fa
done
for n in y11_A y11_B fg_A_twoarg fg_B_onearg fg_B_twoarg fg_A_onearg y50_A y50_B; do
  if cmp $W/runs/${n}_1/out.paf $W/runs/${n}_2/out.paf; then log "$n: PAF byte-identical across 2 runs"; else log "$n: PAF DIFFERS across 2 runs"; fi; done
L="y11_A=$W/runs/y11_A_1/out.paf y11_B=$W/runs/y11_B_1/out.paf fg_A_twoarg=$W/runs/fg_A_twoarg_1/out.paf fg_A_onearg=$W/runs/fg_A_onearg_1/out.paf fg_B_twoarg=$W/runs/fg_B_twoarg_1/out.paf fg_B_onearg=$W/runs/fg_B_onearg_1/out.paf"
python3 -I $S/13-loss-all.py $W/res/19-frac.tsv $L
python3 -I $S/18-idsyn.py $W/res/19-idsyn.tsv $L
( echo -e "run\twall\tuser_s\tsys_s\tmaxrss_kib\tpeak_tree_rss_kib"
  for o in $W/runs/*/; do n=$(basename $o)
    if [ -f $o/prof/align.summary.tsv ]; then tail -1 $o/prof/align.summary.tsv | awk -v n=$n -F'\t' -v OFS='\t' '{print n,$3,$4,$5,$6,$7}'
    else echo -e "$n\t$(grep Elapsed $o/time | awk '{print $NF}')\t$(grep 'User time' $o/time | awk '{print $NF}')\t$(grep 'System time' $o/time | awk '{print $NF}')\t$(grep Maximum $o/time | awk '{print $NF}')\tNA"; fi; done ) > $W/res/19-time.tsv
cat $W/res/19-frac.tsv $W/res/19-idsyn.tsv $W/res/19-time.tsv
touch $W/ab.done
log done
