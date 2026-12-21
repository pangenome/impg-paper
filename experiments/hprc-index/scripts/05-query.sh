#!/usr/bin/env bash
# One query per region (regions.tsv), serial, one thread, GNU time -v. Usage: 05-query.sh SETTING [SIZE]
# SETTING: impg.tpa (exact, sequences from FASTA), impg.tpa.approx (--approximate, no sequences), impg.paf, shred (extract, coordinates only)
set -euxo pipefail
source $(dirname $0)/config.sh
S=$1; SIZE=${2:-all}
mkdir -p $R/out/$S $R/tables $R/time/q
T=$R/tables/query.$S.tsv
[ -f $T ] || echo -e "id\tsize\tregion\tsetting\twall_s\tmax_rss_kb\texit\trows" > $T
tail -n +2 $R/lists/regions.tsv | while IFS=$'\t' read id size chrom start end; do
  [[ $SIZE == all || $SIZE == $size ]] || continue
  grep -q -P "^$id\t" $T && { log "skip $id (done)"; continue; }
  reg=$chrom:$start-$end
  case $S in
    impg.tpa) cmd=($IMPG query -i $R/idx/tpa.t48.impg --alignment-list $R/lists/tpa.txt --sequence-list $R/lists/fa.txt -r $reg -o bed -d 10000 -t 1 -v 0);;
    impg.tpa.approx) cmd=($IMPG query -i $R/idx/tpa.t48.impg --alignment-list $R/lists/tpa.txt --approximate -r $reg -o bed -d 10000 -t 1 -v 0);;
    impg.paf) cmd=($IMPG query -i $R/idx/paf.t48.impg --alignment-list $R/lists/paf.local.txt -r $reg -o bed -d 10000 -t 1 -v 0);;
    shred) cmd=(env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 $ENV/bin/shredtools extract $R/shred/$BUMBL.bumbl -s 0 -r $reg -l $R/shred/hprcv2.lengths);;
    *) echo "unknown setting $S" >&2; exit 1;;
  esac
  set +e; $TIME -v -o $R/time/q/$S.$id.time "${cmd[@]}" > $R/out/$S/$id.bed 2> $R/out/$S/$id.err; ec=$?; set -e
  w=$(awk -F': ' '/Elapsed \(wall clock\)/{n=split($2,a,":"); s=0; for(i=1;i<=n;i++) s=s*60+a[i]; print s}' $R/time/q/$S.$id.time)
  m=$(awk -F': ' '/Maximum resident/{print $2}' $R/time/q/$S.$id.time)
  echo -e "$id\t$size\t$reg\t$S\t$w\t$m\t$ec\t$(wc -l < $R/out/$S/$id.bed)" >> $T
  log "$S $id $reg wall $w s rss $m kB exit $ec rows $(wc -l < $R/out/$S/$id.bed)"
  # Shredtools exits 1 with "No bounding MUMs found" when no multi-MUM flanks the region: a query without an answer, kept in the table
  if [ $ec -ne 0 ]; then
    cat $R/out/$S/$id.err >&2
    [[ $S == shred ]] && grep -q "^No bounding MUMs found" $R/out/$S/$id.err && { log "$S $id no answer (no bounding MUMs)"; continue; }
    exit 1
  fi
done
log done
