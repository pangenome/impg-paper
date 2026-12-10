#!/usr/bin/env bash
# 10 wfmash indels >= 15 kb between any two haplotypes (query = the PAF query side), queried at every gap in default mode (--syng-raw ignores the gap: 02-syng outputs identical at all gaps).
set -euxo pipefail
source "$(dirname "$0")/config.sh"
log "start 04-large-svs"
if [ $SET = yeast11 ]; then  # yeast11-cer reuses the yeast11 regions_large.tsv (00-setup-cer.sh)
python3 $S/find_svs.py $D/paf/wfmash.paf 15000 10000 10 "X#0#none:0-1" any > $W/svs_any.tsv 2> $W/svs_any.log
tail -n +2 $W/svs_any.tsv | awk -F'\t' -v OFS='\t' 'BEGIN {print "name\tquery\tkind\tother_hap\texpected\tref_indel_bp\tother_indel_bp"} {print "L"$1, $2, "sv_large", $3, $4, $5, $6}' > $W/regions_large.tsv
fi
cat $W/regions_large.tsv
[ "$(tail -n +2 $W/regions_large.tsv | wc -l)" -eq 10 ]
for al in fastga wfmash; do
  O=$W/out/paf/$al
  tail -n +2 $W/regions_large.tsv | while IFS=$'\t' read -r name r rest; do
    for d in 0 10000; do
      $IMPG query -a $D/paf/$al.paf -i $O/aln.impg -r "$r" -o bed -d $d --sequence-files $FA -t 1 > $O/regions/$name.d$d.bed 2> $O/regions/$name.d$d.err
    done
  done
done
for g in $GAPS; do
  O=$W/out/syng/default/gap$g
  tail -n +2 $W/regions_large.tsv | cut -f1,2 | $TS xargs -P 10 -L 1 bash -c \
    "python3 $S/timed.py $O/stats_large.tsv regions:\$0 $O/regions/\$0.bed $O/regions/\$0.err $IMPG query -a $SYNG -r \"\$1\" -o bed -d 0 --sequence-files $FA -t 1 --syng-max-chain-gap $g"
  log "gap $g: $(cat $O/regions/LSV*.bed | wc -l) rows, failed $(awk -F'\t' '$2!=0' $O/stats_large.tsv | wc -l)"
done
log "end 04-large-svs"
