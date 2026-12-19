#!/usr/bin/env bash
# pafcheck (guix pafcheck-github-0.1.0-6aad6af) on every PAF of the pafchainer tests on tux06: the 3 case regions (FastGA, wfmash, tagged,
# chained, best, bestraw of 62-pafchainer-case.sh) and the 326 regions of 65-breaks-all.sh (FastGA PAF and chained PAF).
# Usage: 67-pafcheck-human.sh CORES JOBS   (writes P/pafcheck.human.tsv: set, region, PAF kind, records, pafcheck exit, errors)
set -euxo pipefail
CPUS=$1; NJ=$2
export PC=/gnu/store/1lcgk7cf1s53gbd1m27qfxrd74dljgfz-pafcheck-github-0.1.0-6aad6af/bin/pafcheck
export F=/scratch/guarracino/tmp/impg-paper/fga-case P=/scratch/guarracino/tmp/impg-paper/pafchainer
one() {   # SET REGION KIND FASTA PAF
  local rc=0 lg=$P/pafcheck/$1.$2.$3.log; $PC -q $4 -p $5 -e report > $lg 2>&1 || rc=$?
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' $1 $2 $3 "$(wc -l < $5)" $rc "$(awk '/Error at line/ {n++} END {print n + 0}' $lg)"
}
export -f one
mkdir -p $P/pafcheck
{ for r in chr11_47354860_47378547 chr12_7685571_7705950 chr3_128619528_128681102; do
    echo "case $r default $F/$r.fa $F/$r.default/alignments.paf"; echo "case $r wfmash $F/$r.fa $F/$r.wfmash/alignments.paf"
    for k in tagged chained best bestraw; do echo "case $r $k $F/$r.fa $P/asis/$r.$k.paf"; done
  done
  for d in $P/breaks/reg/*/; do r=$(basename $d); echo "breaks $r default $d/seqs.fa $d/aln/alignments.paf"; echo "breaks $r chained $d/seqs.fa $d/chained.paf"; done
} | taskset -c $CPUS xargs -P $NJ -L 1 bash -c 'one "$@"' _ > $P/pafcheck.human.tsv
echo "[$(date -Is)] $(wc -l < $P/pafcheck.human.tsv) PAFs checked, $(awk -F'\t' '$5 != 0' $P/pafcheck.human.tsv | wc -l) rejected" >&2
