#!/usr/bin/env bash
# Diagnosis of the PAF-only intervals Rule 2c adds on the complex gene regions in haplotypes other than the query's (Rule 1 alone
# vs Rule 2c, FastGA 1:1 reference): for each, the competition chains of its haplotype (IMPG_CHAIN_DEBUG of build c2a), the
# syntenic chain (the one overlapping the PAF interval on its contig), whether a contig end cuts the 50 kb flank on the query or
# on the target side, and the chain that won. Diagnosis only. Usage: 19-chain-ends.sh <build name>
set -euxo pipefail
source "$(dirname "$0")/config.sh"
U=$W/bin/$1.impg; C=$W/classify; O=$W/chain-ends; mkdir -p $O
awk -F'\t' '$3=="PAF only"' $C/complex.rule1/intervals.fastga.tsv | cut -f1,2,4-7 | sort > $O/rule1.tsv
awk -F'\t' '$3=="PAF only"' $C/complex.c2/intervals.fastga.tsv | cut -f1,2,4-7 | sort > $O/c2.tsv
comm -13 $O/rule1.tsv $O/c2.tsv | awk -F'\t' '$2 != "S288C#0"' > $O/cases.tsv
log "start: $U, $(wc -l < $O/cases.tsv) cases in $(cut -f1 $O/cases.tsv | sort -u | wc -l) regions"
cut -f1 $O/cases.tsv | sort -u | while read -r n; do
  read -r c s e _ < <(awk -v n="$n" -F'\t' '$4==n' $C/complex.c2/regions.bed)
  IMPG_CHAIN_DEBUG=1 $U query -a $SYNG --syng-max-chain-gap $GAP --sequence-files $SFA -r $c:$s-$e -d 100 -o bed -t $THREADS \
    2> >(grep -a '^CHAINDBG' | sed "s/^CHAINDBG/$n/" > "$O/$n.chains.tsv") > /dev/null
done
sleep 1
/usr/bin/python3 -I $W/scripts/19-chain-ends.py $O $C/complex.c2/regions.bed $SFA.fai > $O/diagnosis.tsv
cat $O/diagnosis.tsv >&2
log end
