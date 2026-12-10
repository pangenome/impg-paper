#!/usr/bin/env bash
# The per-haplotype seed rule behind an option, on lambda01, 32 threads, load logged before each run.
#   A = impg main 0c18dc1 as is (fastga-rs 0a0a2b9, FASTGA 9263a1f), built by 12-allpairs.sh.
#   C = impg 0c18dc1 + "align: --fastga-haplotype-seeds", with cargo [patch] to
#       sweepga 4f8ebd1 + "--fastga-haplotype-seeds" and fastga-rs 0a0a2b9 + "haplotype_seeds" (FastGA -H, and one file argument when query == target),
#       whose deps/fastga is FASTGA 9263a1f + GIXmake KMER fix + per-haplotype seeds + "-H: only with the option".
# Runs, all impg align --aligner fastga --sparsify none --format paf:
#   default C vs A, yeast11 and yeast50, 2 runs each (byte-identity, time, RSS);
#   C with --fastga-haplotype-seeds (H), H + --fastga-frequency 10, H + --num-mappings 1:1, H + --scaffold-filter 1:1, and A with the same two filters, yeast11;
#   H and H + --fastga-frequency 10 on yeast50 (time and RSS).
# Output: $W/runs/NAME/, $W/res/21-*.tsv; $W/opt.done at the end.
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh   # deps env, PATH with cargo
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/fastga-ctx/opt
P=$W/patches
I=/mnt/nvme3n1/guarracino/impg-paper/yeast235/input
PROF=/mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/prof.sh
S=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/fastga-ctx/scripts
A=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/fastga-ctx/impg-0c18dc1/target/release
C=$W/impg-C/target/release
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
mkdir -p $W/runs $W/res $W/tmp
export TMPDIR=$W/tmp
GIT="git -c user.name=AndreaGuarracino -c user.email=AndreaGuarracino@users.noreply.github.com"
log "build C"
rm -rf $W/fastga-rs $W/sweepga $W/impg-C
git clone -q https://github.com/pangenome/fastga-rs $W/fastga-rs
git -C $W/fastga-rs checkout -q -b feat/haplotype-seeds 0a0a2b9aba5833ca0d5c009cec7b4374f45bd54c
$GIT -C $W/fastga-rs am -q $P/fgrs/*.patch
git -C $W/fastga-rs submodule update --init --recursive
git -C $W/fastga-rs/deps/fastga checkout -q -b feat/haplotype-seeds 9263a1fb16e7cc0f320be4c510bf15598742e0c2
$GIT -C $W/fastga-rs/deps/fastga am -q $P/fastga/*.patch
git clone -q https://github.com/pangenome/sweepga $W/sweepga
git -C $W/sweepga checkout -q -b feat/fastga-haplotype-seeds 4f8ebd14b1199a35fe4e5cc6a302b1b5467eae44
$GIT -C $W/sweepga am -q $P/sweepga/*.patch
git clone -q https://github.com/pangenome/impg $W/impg-C
git -C $W/impg-C checkout -q -b feat/fastga-haplotype-seeds 0c18dc133b8ba4566159b0f408402de03f00bb4e
$GIT -C $W/impg-C am -q $P/impg/*.patch
git -C $W/impg-C submodule update --init --recursive
printf '\n[patch."https://github.com/pangenome/fastga-rs"]\nfastga-rs = { path = "%s" }\n[patch."https://github.com/pangenome/sweepga"]\nsweepga = { path = "%s" }\n' $W/fastga-rs $W/sweepga >> $W/impg-C/Cargo.toml
for r in fastga-rs fastga-rs/deps/fastga sweepga impg-C; do log "$r: $(git -C $W/$r log --oneline -1)"; done
(cd $W/impg-C && XDG_CACHE_HOME=$W/impg-C/.xdg-cache cargo build --release > $W/build-C.log 2>&1)
grep -A2 'name = "fastga-rs"\|name = "sweepga"' $W/impg-C/Cargo.lock
$C/impg align --help | grep -A3 -- --fastga-haplotype-seeds
$C/FastGA > $W/fastga-usage.txt 2>&1 || log "FastGA without arguments prints its usage and exits $?"
grep -- '-vkMSH' $W/fastga-usage.txt
for d in $A $C; do log "$d: $(md5sum $d/impg | cut -c1-32) impg, $(md5sum $d/FastGA | cut -c1-32) FastGA, $(md5sum $d/GIXmake | cut -c1-32) GIXmake"; done
load() { echo "load $(cut -d' ' -f1-3 /proc/loadavg) of $(nproc) cores"; }
impg() { local n=$1 bin=$2 fa=$3; shift 3; local o=$W/runs/$n; rm -rf $o; mkdir -p $o/tmp; log "start $n: $bin/impg on $fa, extra options: $*; $(load)"
  XDG_CACHE_HOME=$o/.xdg-cache TMPDIR=$o/tmp $PROF align $o $bin/impg align --sequence-files $fa --format paf --aligner fastga --sparsify none -o $o/aln --temp-dir $o/tmp -t 32 -v 2 "$@"
  ln -s aln/alignments.paf $o/out.paf
  log "end $n: $(wc -l < $o/out.paf) records, md5 $(md5sum < $o/out.paf | cut -c1-32); $(tail -1 $o/prof/align.summary.tsv); FastGA calls: $(grep -c 'Calling FastGA' $o/prof/align.log)"
  grep -m2 'Calling FastGA\|FastGA.*-f' $o/prof/align.log | cut -c1-400
  rm -rf $o/tmp; }
H=--fastga-haplotype-seeds
for r in 1 2; do
  impg y11_A_$r $A $I/yeast11.fa
  impg y11_C_$r $C $I/yeast11.fa
done
impg y11_CH $C $I/yeast11.fa $H
impg y11_CH_f10 $C $I/yeast11.fa $H --fastga-frequency 10
impg y11_CH_nm11 $C $I/yeast11.fa $H --num-mappings 1:1
impg y11_CH_sf11 $C $I/yeast11.fa $H --scaffold-filter 1:1
impg y11_A_nm11 $A $I/yeast11.fa --num-mappings 1:1
impg y11_A_sf11 $A $I/yeast11.fa --scaffold-filter 1:1
for r in 1 2; do
  impg y50_A_$r $A $I/yeast50.fa
  impg y50_C_$r $C $I/yeast50.fa
done
impg y50_CH_f10 $C $I/yeast50.fa $H --fastga-frequency 10
impg y50_CH $C $I/yeast50.fa $H
for p in "y11_A_1 y11_A_2" "y11_C_1 y11_C_2" "y11_A_1 y11_C_1" "y50_A_1 y50_A_2" "y50_C_1 y50_C_2" "y50_A_1 y50_C_1"; do set -- $p
  if cmp $W/runs/$1/out.paf $W/runs/$2/out.paf; then log "$1 vs $2: PAF byte-identical"; else log "$1 vs $2: PAF DIFFERS"; fi; done
L=$(for n in y11_A_1 y11_C_1 y11_CH y11_CH_f10 y11_CH_nm11 y11_CH_sf11 y11_A_nm11 y11_A_sf11; do echo -n "$n=$W/runs/$n/out.paf "; done)
python3 -I $S/13-loss-all.py $W/res/21-frac.tsv $L
python3 -I $S/18-idsyn.py $W/res/21-idsyn.tsv $L
( echo -e "run\twall\tuser_s\tsys_s\tmaxrss_kib\tpeak_tree_rss_kib"
  for o in $W/runs/*/; do n=$(basename $o); tail -1 $o/prof/align.summary.tsv | awk -v n=$n -F'\t' -v OFS='\t' '{print n,$3,$4,$5,$6,$7}'; done ) > $W/res/21-time.tsv
cat $W/res/21-frac.tsv $W/res/21-idsyn.tsv $W/res/21-time.tsv
touch $W/opt.done
log done
