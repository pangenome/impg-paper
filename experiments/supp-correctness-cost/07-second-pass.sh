#!/usr/bin/env bash
# Why the exact mode took longer with a5e607e than with 46ffa18 in experiments/hprc-index/scripts/14-main.sh: the 400 regions once more on octopus09 with no other job, right after that run,
# so that the sequences (416 GB of FASTA on network storage) are in the page cache. Per region Shredtools, approximate, exact, and exact with impg 46ffa18, one at a time, 1 thread, with CPU time.
# Usage: 07-second-pass.sh submit JOB (octopus01, starts when JOB has ended) | 07-second-pass.sh run (octopus09). Table $D/second-pass.tsv, exit status in $D/second-pass.done
set -euxo pipefail
D=/moosefs/guarracino/tmp/impg-paper/hprc-index/main-a5e607e
if [[ $1 == submit ]]; then cp $0 $D/; rm -f $D/second-pass.done; sbatch --parsable -p workers -w octopus09 --exclusive -d afterok:$2 -J h2.second -o $D/second-pass.log --wrap "bash $D/07-second-pass.sh run"; exit; fi
trap 'echo $? > $D/second-pass.done' EXIT
source $D/config.sh; O=$R/second-pass; mkdir -p $O; T=$D/second-pass.tsv; echo -e "id\tsize\tregion\tsetting\twall_s\tuser_s\tsys_s\tmax_rss_kb\texit\tsame_as_first" > $T
q() { # SETTING ID SIZE REGION FIRST_OUTPUT command
  local s=$1 i=$2 z=$3 r=$4 f=$5 ec; shift 5
  set +e; $TIME -f '%e\t%U\t%S\t%M' -o $O/t "$@" -r $r > $O/o.bed 2> $O/o.err; ec=$?; set -e
  [ $ec -eq 0 ] || { [[ $s == shred ]] && grep -q '^No bounding MUMs found' $O/o.err; }
  echo -e "$i\t$z\t$r\t$s\t$(tail -1 $O/t)\t$ec\t$(cmp -s $O/o.bed $f && echo 1 || echo 0)" >> $T; }
im() { local c=$1 m=$2; shift 2; echo /moosefs/guarracino/tools/impg-main-$c/impg query -i $R/main-$c/tpa.1.impg --alignment-list $R/main-$c/tpa.txt -o bed -d 10000 -t 1 -v 0 $m "$@"; }
log "start on $(hostname), load $(cut -d' ' -f1-3 /proc/loadavg)"
while IFS=$'\t' read -r id size chrom start end; do r=$chrom:$start-$end; F=$R/main-a5e607e/out
  q shred $id $size $r $F/shred/$id.bed env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 $ENV/bin/shredtools extract $R/shred/$BUMBL.bumbl -s 0 -l $R/shred/hprcv2.lengths
  q approx $id $size $r $F/approx/$id.bed $(im a5e607e --approximate)
  q exact $id $size $r $F/exact/$id.bed $(im a5e607e --sequence-list $R/lists/fa.txt)
  q exact.46ffa18 $id $size $r $R/main-46ffa18/out/exact/$id.bed $(im 46ffa18 --sequence-list $R/lists/fa.txt)
done < <(tail -n +2 $R/lists/regions.tsv)
log "done: $(wc -l < $T) rows"
