set -euxo pipefail
# 2026-12-22: third round of main and of the settings that start from 5, because other work slowed two runs of round 2 (human adaptive54, yeast w5); load every 10 s
D=/scratch/guarracino/tmp/impg-paper/syng-timing; S=$(cd "$(dirname "$0")" && pwd)/25-timing-tux.sh; cd $D
(while [ ! -s $D/done3 ]; do echo "$(date '+%T') $(cut -d' ' -f1 /proc/loadavg) $(ps -eo pcpu,user,comm --sort=-pcpu --no-headers | head -4 | awk '{printf "%s:%s:%s ", $1, $2, $3}')"; sleep 10; done > $D/load3.log) &
side() { for x in "3 main" "3 w5" "3 adaptive54" "3 adaptive53"; do bash $S one $1 $x $2; done; }
side yeast 0-7 & p1=$!; side human 8-15 & p2=$!; wait $p1; wait $p2; cp time.tsv md5.tsv /moosefs/guarracino/impg-paper/syng-timing/; echo 0 > $D/done3
