#!/bin/bash
# when the dumps of a test are complete: classes of the SYNG errors, reads missing on the true pair, reads by GC
set -euxo pipefail
cd /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new; L=/moosefs/guarracino/impg-paper/genotype-human-new/dump/logs; P="taskset -c 64-127,192-255 nice python3"
for x in cmrg-hgsvc:un64/cmrg-hgsvc.syng.score.tsv cmrg-hprc:../r38.score.tsv cmrg-new:unassigned/cmrg-new.syng.score.tsv sv-hgsvc:un64/sv-hgsvc.syng.score.tsv sv-hprc:../sv-hprc.syng.score.tsv sv-new:sv-new.syng.score.tsv; do
  t=${x%%:*}; f=${x#*:}
  set +x; until [ "$(cat "$L/$t".*.log 2>/dev/null | grep -c ' end: ')" -ge 22 ]; do sleep 20; done; set -x
  date; grep -h ' end: ' "$L/$t".*.log | awk '{split($0, a, "end: "); split(a[2], b, " of "); n += b[1]; m += b[2]} END {print n, "of", m; exit n != m}'
  $P syngcls.py "$t" "$f" 40 > "syngcls.$t.txt" 2>&1; $P drop.py "$t" > "drop.$t.txt" 2>&1
  [ "${t%-new}" != "$t" ] || $P gcnode.py "$t" "$f" 40 > "gcnode.$t.txt" 2>&1
  echo "done $t"
done; echo cause done
