#!/usr/bin/env bash
# Does aligning each haplotype pair in its own FastGA run restore S288C#0-to-S. kudriavzevii coverage on yeast11, and at what cost?
# On lambda01, 32 threads (as yeast235/scripts/02-align.sh), filter on (impg defaults), impg main 0c18dc1 and sweepga 4f8ebd1 (the rev impg 0c18dc1 pins):
#   default  : impg align --aligner fastga --sparsify none (one FastGA run, all 11 haplotypes)
#   batch1   : the same plus --batch-bytes 1, so every haplotype is its own batch: 11 x 11 FastGA runs (impg hides sweepga's --all-pairs)
#   allpairs : sweepga --all-pairs --paf (batch size 1 genome)
# Output: $W/runs/NAME/{out.paf (impg: -> aln/alignments.paf),prof/}, $W/res/12-allpairs.tsv (13-loss-all.py), $W/res/12-allpairs.time.tsv; $W/allpairs.done at the end.
set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/config.sh   # deps env, PATH with cargo
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/fastga-ctx
Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235/input/yeast11.fa
PROF=/mnt/nvme3n1/guarracino/impg-paper/yeast235/scripts/prof.sh
S=$W/scripts
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
mkdir -p $W/res $W/runs $W/tmp
export TMPDIR=$W/tmp
log "input $Y: $(md5sum < $Y | cut -c1-32), $(grep -c '>' $Y) sequences"
for r in impg:0c18dc133b8ba4566159b0f408402de03f00bb4e sweepga:4f8ebd14b1199a35fe4e5cc6a302b1b5467eae44; do
  n=${r%%:*}; c=${r#*:}; d=$W/$n-${c:0:7}
  [ -d $d ] || git clone -q https://github.com/pangenome/$n $d
  git -C $d checkout -q --detach $c
  git -C $d submodule update --init --recursive
  log "build $n $(git -C $d rev-parse HEAD)"
  (cd $d && XDG_CACHE_HOME=$d/.xdg-cache cargo build --release --locked > $W/build-$n.log 2>&1)
  log "built $n: $(md5sum $d/target/release/$n)"
done
IMPG=$W/impg-0c18dc1/target/release/impg; SW=$W/sweepga-4f8ebd1/target/release/sweepga
run() { n=$1; shift; o=$W/runs/$n; rm -rf $o; mkdir -p $o/tmp; log "start $n: $*"
  XDG_CACHE_HOME=$o/.xdg-cache TMPDIR=$o/tmp $PROF align $o "$@"
  [ -f $o/out.paf ] || ln -s aln/alignments.paf $o/out.paf
  log "end $n: $(wc -l < $o/out.paf) records; $(tail -1 $o/prof/align.summary.tsv)"; }
run default  $IMPG align --sequence-files $Y --format paf --aligner fastga --sparsify none -o $W/runs/default/aln --temp-dir $W/runs/default/tmp  -t 32 -v 2
run batch1   $IMPG align --sequence-files $Y --format paf --aligner fastga --sparsify none -o $W/runs/batch1/aln  --temp-dir $W/runs/batch1/tmp   -t 32 -v 2 --batch-bytes 1
run allpairs $SW $Y --all-pairs --paf --output-file $W/runs/allpairs/out.paf --temp-dir $W/runs/allpairs/tmp -t 32
python3 -I $S/13-loss-all.py $W/res/12-allpairs.tsv default=$W/runs/default/out.paf batch1=$W/runs/batch1/out.paf allpairs=$W/runs/allpairs/out.paf
( head -1 $W/runs/default/prof/align.summary.tsv | sed 's/^name/run/'
  for n in default batch1 allpairs; do tail -1 $W/runs/$n/prof/align.summary.tsv | sed "s/^align/$n/"; done ) > $W/res/12-allpairs.time.tsv
cat $W/res/12-allpairs.tsv $W/res/12-allpairs.time.tsv
touch $W/allpairs.done
log done
