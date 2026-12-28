#!/usr/bin/env bash
# What changes the time of a query, the merge distance or the network storage? The 400 regions of experiments/hprc-index/scripts/14-main.sh once more on the same node with no other job, right after that run,
# so that the sequences (416 GB of FASTA on network storage) are in the page cache. Per region Shredtools and impg a5e607e, approximate and exact, with -d 25000 and with -d 10000 (.d10k, these two in turn first),
# one at a time, 1 thread, with CPU time and the blocks of 512 bytes that came from storage. same_as_first: the answer is that of the first run with this distance (main-a5e607e.d25k, main-a5e607e).
# Usage: 07-second-pass.sh submit JOB (octopus01, starts when JOB has ended) | 07-second-pass.sh run (on the node of that run, octopus02). Table $D/second-pass.tsv, exit status in $D/second-pass.done
set -euxo pipefail
D=/moosefs/guarracino/tmp/impg-paper/hprc-index/main-a5e607e.d25k
if [[ $1 == submit ]]; then cp $0 $D/; rm -f /moosefs/guarracino/tmp/impg-paper/hprc-index/main-a5e607e.d25k/second-pass.done; sbatch --parsable -p workers -w octopus09 --exclusive -d afterok:$2 -J h2.second -o $D/second-pass.log --wrap "bash $D/07-second-pass.sh run"; exit; fi
trap 'echo $? > $D/second-pass.done' EXIT
source $D/config.sh; ENV=$R/$(basename $ENV); I=$R/main-a5e607e; O=$I.d25k/second-pass; mkdir -p $O; T=$D/second-pass.tsv; echo -e "id\tsize\tregion\tsetting\twall_s\tuser_s\tsys_s\tmax_rss_kb\tread_512b\texit\tsame_as_first" > $T
q() { # SETTING ID SIZE REGION FIRST_OUTPUT command
  local s=$1 i=$2 z=$3 r=$4 f=$5 ec; shift 5
  set +e; $TIME -f '%e\t%U\t%S\t%M\t%I' -o $O/t "$@" -r $r > $O/o.bed 2> $O/o.err; ec=$?; set -e
  [ $ec -eq 0 ] || { [[ $s == shred ]] && grep -q '^No bounding MUMs found' $O/o.err; }
  echo -e "$i\t$z\t$r\t$s\t$(tail -1 $O/t)\t$ec\t$(cmp -s $O/o.bed $f && echo 1 || echo 0)" >> $T; }
im() { local d=$1; shift; echo /moosefs/guarracino/tools/impg-main-a5e607e/impg query -i $I/tpa.1.impg --alignment-list $I/tpa.txt -o bed -d $d -t 1 -v 0 "$@"; }
log "start on $(hostname), load $(cut -d' ' -f1-3 /proc/loadavg)"
n=0; while IFS=$'\t' read -r id size chrom start end; do r=$chrom:$start-$end
  q shred $id $size $r $I.d25k/out/shred/$id.bed env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 $ENV/bin/python3.11 $ENV/bin/shredtools extract $R/shred/$BUMBL.bumbl -s 0 -l $R/shred/hprcv2.lengths
  [ $((n++ % 2)) -eq 0 ] && ds="25000 10000" || ds="10000 25000"
  for d in $ds; do [ $d -eq 25000 ] && { F=$I.d25k/out; s=; } || { F=$I/out; s=.d10k; }
    q approx$s $id $size $r $F/approx/$id.bed $(im $d --approximate)
    q exact$s $id $size $r $F/exact/$id.bed $(im $d --sequence-list $R/lists/fa.txt); done
done < <(tail -n +2 $R/lists/regions.tsv)
log "done: $(wc -l < $T) rows"
