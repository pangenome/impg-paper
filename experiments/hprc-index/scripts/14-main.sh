#!/usr/bin/env bash
# H2 numbers of the paper: impg COMMIT (built by 00-build.sh) on the 466 HPRC r2 TPA against Shredtools v0.2.0, octopus09 with no other job (Slurm --exclusive).
# Index with 48 threads 3 times (run 1 with the input files out of the page cache), then one query per region, one at a time, 1 thread, GNU time.
# With NAME only the queries, on the index of main-COMMIT, into main-COMMIT.NAME: we read both indexes and the TPA files into the page cache and drop the sequences from it.
# Usage: 14-main.sh submit COMMIT [NAME] (octopus01) | 14-main.sh run COMMIT [NAME] (on the node, for "a5e607e d25k" octopus02). Tables in $O/tables, load in $O/tables/load.tsv, exit status in $W/$N/run.done
set -euxo pipefail
W=/moosefs/guarracino/tmp/impg-paper/hprc-index; C=${2:0:7}; N=main-$C${3:+.$3}
if [[ $1 == submit ]]; then mkdir -p $W/$N; cp $(dirname $0)/{config.sh,14-main.sh} $W/$N/; rm -f $W/$N/run.done; sbatch --parsable -w octopus09 --exclusive -J h2.${N#main-} -o $W/$N/run.log --wrap "bash $W/$N/14-main.sh run $C ${3-}"; exit; fi
source $(dirname $0)/config.sh
IMPG=/moosefs/guarracino/tools/impg-main-$C/impg; O=$R/$N; I=$R/main-$C; mkdir -p $O/{tpa,tables,time,out,logs}; grep -q "^impg $C" $(dirname $IMPG)/BUILD.txt
log "start on $(hostname), $($IMPG --version), $(cat $(dirname $IMPG)/BUILD.txt), load $(cut -d' ' -f1-3 /proc/loadavg)"
(while [ ! -e $O/load.stop ]; do echo -e "$(date '+%F %T %Z')\t$(cut -d' ' -f1-3 /proc/loadavg)\t$(who | wc -l)"; sleep 30; done > $O/tables/load.tsv) & trap "echo \$? > $W/$N/run.done; touch $O/load.stop" EXIT
rsync -a $ENV $R/; ENV=$R/$(basename $ENV)   # Shredtools on the local disk: from the network storage it waits 0.2 s per query for its Python files
secs() { awk -F': ' '/Elapsed \(wall clock\)/ {n = split($2, a, ":"); s = 0; for (i = 1; i <= n; i++) s = s * 60 + a[i]; print s}' $1; }
g() { awk -F': ' -v k="$1" '$0 ~ k {print $2}' $2; }
cold() { python3 -c 'import os,sys
for p in open(sys.argv[1]): f = os.open(os.path.realpath(p.strip()), os.O_RDONLY); os.posix_fadvise(f, 0, 0, os.POSIX_FADV_DONTNEED); os.close(f)' $1; }
if [ $# -eq 3 ]; then cat $I/tpa.1.impg $(< $I/tpa.txt) $R/shred/$BUMBL.bumbl | wc -c; cold <(awk '{print; print $0 ".fai"; print $0 ".gzi"}' $R/lists/fa.txt)
else
# links in a directory without .tpa.idx, so a side file that impg reads or writes would show there
while read f; do ln -sfn $f $O/tpa/; done < $R/lists/tpa.txt; ls $O/tpa/*.tpa > $O/tpa.txt; [ $(wc -l < $O/tpa.txt) -eq 466 ]
echo -e "run\tcache\tthreads\twall_s\tuser_s\tsys_s\tmax_rss_kb\tindex_bytes\tmd5" > $O/tables/index.tsv
for n in 1 2 3; do c=warm; [ $n -gt 1 ] || { c=cold; cold $O/tpa.txt; }
  log "index $n $c"; $TIME -v -o $O/time/index.$n $IMPG index --alignment-list $O/tpa.txt -i $O/tpa.$n.impg -t 48 -v 1 > $O/logs/index.$n.out 2> $O/logs/index.$n.err
  echo -e "$n\t$c\t48\t$(secs $O/time/index.$n)\t$(g 'User time' $O/time/index.$n)\t$(g 'System time' $O/time/index.$n)\t$(g 'Maximum resident' $O/time/index.$n)\t$(stat -c %s $O/tpa.$n.impg)\t$(md5sum < $O/tpa.$n.impg | cut -c1-32)" >> $O/tables/index.tsv
  [ $n -eq 1 ] || rm $O/tpa.$n.impg; done
log "side files: $(find $O/tpa -name '*.idx' | wc -l)"
fi
query() { # SETTING SIZE command: one query per region of that size
  local s=$1 z=$2 T=$O/tables/query.$1.tsv; shift 2; mkdir -p $O/out/$s; [ -f $T ] || echo -e "id\tsize\tregion\tsetting\twall_s\tmax_rss_kb\texit\trows\tuser_s\tsys_s\tread_512b" > $T
  log "queries $s $z, load $(cut -d' ' -f1-3 /proc/loadavg)"
  while IFS=$'\t' read -r id size chrom start end; do [[ $size == $z ]] || continue
    set +e; $TIME -v -o $O/time/q "$@" -r $chrom:$start-$end > $O/out/$s/$id.bed 2> $O/out/$s/$id.err; ec=$?; set -e
    echo -e "$id\t$size\t$chrom:$start-$end\t$s\t$(secs $O/time/q)\t$(g 'Maximum resident' $O/time/q)\t$ec\t$(wc -l < $O/out/$s/$id.bed)\t$(g 'User time' $O/time/q)\t$(g 'System time' $O/time/q)\t$(g 'File system inputs' $O/time/q)" >> $T
    [ $ec -eq 0 ] || { [[ $s == shred ]] && grep -q '^No bounding MUMs found' $O/out/$s/$id.err; }; done < <(tail -n +2 $R/lists/regions.tsv); }
Q="$IMPG query -i $I/tpa.1.impg --alignment-list $I/tpa.txt -o bed -d 25000 -t 1 -v 0"
for z in 10000 100000 1000000 10000000; do
  query shred $z env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 $ENV/bin/python3.11 $ENV/bin/shredtools extract $R/shred/$BUMBL.bumbl -s 0 -l $R/shred/hprcv2.lengths
  query approx $z $Q --approximate; query exact $z $Q --sequence-list $R/lists/fa.txt; done
mkdir -p $W/$N/tables; cp $O/tables/*.tsv $W/$N/tables/; log "all done"
