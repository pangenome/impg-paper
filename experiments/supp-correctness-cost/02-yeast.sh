#!/usr/bin/env bash
# Part A on lambda01, impg $C, default options and -d 10k. The regions, the truth and the commands are those of experiments/syng-vs-paf-settings/04-run.sh.
# index: the impg index of the FastGA alignments (PAF) and the SYNG index of the 48 haplotypes.
# run: impg query -o bed and impg refine --max-extension 0 (the haplotypes that span the region as given) on the 7,191 regions. r0.sup counts haplotypes,
#      rs.sup counts sequences, where refine never stops early (--pansn-mode stops when it has counted as many haplotypes as it can expect).
# Usage: 02-yeast.sh index THREADS | 02-yeast.sh run paf.d10k|syng.gGAP.d10k THREADS   (GAP is --syng-max-chain-gap, 50000 is the default of impg; writes $W/runs/NAME/ and NAME.done)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
tm() { local n=$1; shift; /usr/bin/time -f '%e\t%U\t%M' -o $O/$n.time taskset -c $CORES nice -n 10 "$@"; }   # wall s, user s, peak KiB
if [ $1 = index ]; then
  O=$W/index; rm -f $O.done; trap 'echo $? > $W/index.done' EXIT
  tm paf $IMPG index -a $PAF -i $IDX -f -t $2 -v 1 2> $O/paf.err; tm syng $IMPG syng -f $FA -o $SYNG -t $2 -v 1 2> $O/syng.err
  log "indexes: $(ls -l $O | awk 'NR > 1 {print $5, $NF}' | paste -sd' '), paf $(cat $O/paf.time), syng $(cat $O/syng.time)"; exit
fi
n=$2; t=$3; O=$W/runs/$n; mkdir -p $O; rm -f $O.done; trap 'echo $? > $O.done' EXIT
case $n in
  paf.d10k) IN="-a $PAF -i $IDX";;
  syng.g50000.d10k) IN="-a $SYNG --sequence-files $FA"; $IMPG query --help | grep -A 12 -e '--syng-max-chain-gap' | grep 'default: 50000';;
  syng.g*.d10k) g=${n#syng.g}; IN="-a $SYNG --sequence-files $FA --syng-max-chain-gap ${g%.d10k}";;
  *) echo "unknown run $n" >&2; exit 1;; esac
B=$S/regions/regions.bed; log "start $n: $IMPG ($(git -C $SRC rev-parse HEAD)), $IN -d 10k, threads $t, regions $(wc -l < $B)"
tm query $IMPG query $IN -b $B -d 10k -o bed -t $t -v 1 > $O/q.bed 2> $O/q.err
tm refine0 $IMPG refine $IN -b $B -d 10k --max-extension 0 --pansn-mode haplotype --support-output $O/r0.sup -t $t -v 1 > $O/r0.tsv 2> $O/r0.err
tm refines $IMPG refine $IN -b $B -d 10k --max-extension 0 --support-output $O/rs.sup -t $t -v 1 > $O/rs.tsv 2> $O/rs.err
for x in r0 rs; do awk -F'\t' 'NR > 1 && ($7 != 0 || $8 != 0) {n++} END {exit n + 0 != 0}' $O/$x.tsv; done   # refine keeps every region as given
log "end $n: q.bed $(wc -l < $O/q.bed) rows, r0.sup $(wc -l < $O/r0.sup), rs.sup $(wc -l < $O/rs.sup); wall s, user s, KiB: query $(cat $O/query.time), refine0 $(cat $O/refine0.time), refines $(cat $O/refines.time)"
