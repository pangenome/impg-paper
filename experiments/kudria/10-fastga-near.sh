#!/usr/bin/env bash
# Follow-up of 09-fastga-context.sh: does a near-identical copy of the query in the target file suppress FastGA's S. kudriavzevii hits?
# S288C#0 (query) against kud3 plus one extra haplotype: CBS432#0 (S. paradoxus, ~0.87 identity) or ABA#0 (S. cerevisiae, ~0.99), FastGA -pafx -f11.
# Output: $W/ctx/NAME.paf, $W/res/10-fastga-near.tsv; $W/near.done at the end.
set -euxo pipefail
W=/tmp/impg-paper/kudria
BIN=/tmp/impg-paper/impg-2c123bf/xdg-cache/sweepga/0.2.0_f0a0a2b9a_we623b062
TIME=/gnu/store/3lmipky5pi3xvc2y37i1ck3g7rpymq9j-time-1.10/bin/time
Y=/tmp/impg-paper/sweepga-filter/input/yeast11.fa
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
C=$W/ctx
awk '/^>/{k=index($0,">ABA#0#")==1} k' $Y > $C/fa/ABA.fa
cat $C/fa/kud3.fa $W/fa/CBS432.fa > $C/fa/kud3_CBS432.fa
cat $C/fa/kud3.fa $C/fa/ABA.fa > $C/fa/kud3_ABA.fa
for n in kud3_CBS432 kud3_ABA; do
  log "start S288C_vs_$n: $(grep -c '>' $C/fa/$n.fa) target sequences"
  (cd $C/fa && $TIME -v -o $C/S288C_vs_$n.time $BIN/FastGA -pafx -T48 -f11 -P$C S288C.fa $n.fa > $C/S288C_vs_$n.paf 2> $C/S288C_vs_$n.log)
  log "end S288C_vs_$n: $(wc -l < $C/S288C_vs_$n.paf) records"
done
python3 -I $W/scripts/08-loss.py $W/res/10-fastga-near.tsv S288C_vs_kud3_CBS432=$C/S288C_vs_kud3_CBS432.paf S288C_vs_kud3_ABA=$C/S288C_vs_kud3_ABA.paf
touch $W/near.done
log done
