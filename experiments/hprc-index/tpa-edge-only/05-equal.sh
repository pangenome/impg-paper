#!/usr/bin/env bash
# octopus09: every projected row (--no-merge, one row per alignment) of the 400 HPRC regions, full CIGAR (impg-tpaoff) against border-only (BUILD, default impg-tpaedge).
# Usage: 05-equal.sh JOBS [BUILD]; writes equal.hprc.BUILD.tsv: region, rows, md5 full, md5 border-only
set -euo pipefail
R=/scratch/guarracino/tmp/impg-paper/hprc-index; O=$R/tpaoff; E=$R/tpaedge; mkdir -p $E/full $E/edge; export R O E; export N=${2:-tpaedge}; mkdir -p $E/$N
one() { for b in full:impg-tpaoff $N:impg-$N; do n=${b%%:*}; [ -s $E/$n/$1.md5 ] && continue
  /moosefs/guarracino/tools/${b#*:}/impg query -i $O/idx/after.t48.impg --alignment-list $O/lists/tpa.txt --sequence-list $R/lists/fa.txt -r $2 --no-merge -o bed -t 1 -v 0 > $E/$n/$1.bed 2> $E/$n/$1.err || { echo "FAIL $n $1"; exit 255; }
  echo "$(wc -l < $E/$n/$1.bed) $(md5sum < $E/$n/$1.bed | cut -c1-32)" > $E/$n/$1.md5; done; }
export -f one
echo "[$(date '+%F %T %Z')] start, $(cat /moosefs/guarracino/tools/impg-$N/BUILD.txt)"
tail -n +2 $R/lists/regions.tsv | sort -k2,2nr | awk -F'\t' '{print $1, $3":"$4"-"$5}' | xargs -P $1 -L 1 bash -c 'one $0 $1'
for f in $E/full/*.md5; do i=$(basename $f .md5); echo -e "$i\t$(cut -d' ' -f1 $f)\t$(cut -d' ' -f2 $f)\t$(cut -d' ' -f2 $E/$N/$i.md5)"; done > $E/equal.hprc.$N.tsv
awk -F'\t' '{split($1,a,"_"); n[a[1]]++; r[a[1]]+=$2; s[a[1]]+=$3==$4} END{for(k in n) print k, "regions", n[k], "rows", r[k], "identical regions", s[k]}' $E/equal.hprc.$N.tsv | sort -n
echo "[$(date '+%F %T %Z')] done"
