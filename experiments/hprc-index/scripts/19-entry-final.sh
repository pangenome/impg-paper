#!/usr/bin/env bash
# Index of the 466 HPRC r2 TPA with the final code: impg main 5816381 (A) and the branch perf/index-entry-size a5e607e (C), octopus09 alone, in turn, 3 times each, files in the page cache.
# Usage: 19-entry-final.sh submit (octopus01) | run (octopus09)
set -euxo pipefail
W=/moosefs/guarracino/tmp/impg-paper/hprc-index; H=$W/entry28/final
if [[ $1 == submit ]]; then sbatch --parsable -w octopus09 --exclusive -J e28.final -o $H/run.log --wrap "bash $(realpath $0) run"; exit; fi
source $W/main-src/config.sh; O=$R/entry28.final; mkdir -p $O
declare -A X=([A]=/moosefs/guarracino/tools/impg-main5816381/impg [C]=/moosefs/guarracino/tools/impg-idx5816381/impg)
log "$(cat /moosefs/guarracino/tools/{impg-main5816381,impg-idx5816381}/BUILD.txt)"; S="--alignment-list $R/main-46ffa18/tpa.txt"; xargs cat < $R/main-46ffa18/tpa.txt > /dev/null
echo -e "binary\trun\twall_s\tuser_s\tsys_s\tmax_rss_kb\tmagic\tbytes\tload" > $H/hprc.tsv
for n in 1 2 3; do for b in $([ $((n % 2)) = 1 ] && echo A C || echo C A); do rm -f $O/$b.impg; l=$(cut -d' ' -f1 /proc/loadavg)
  $TIME -f '%e\t%U\t%S\t%M' -o $O/t ${X[$b]} index $S -i $O/$b.impg -f -t 48 -v 1 > $H/index.$b.$n.log 2>&1
  echo -e "$b\t$n\t$(tail -1 $O/t)\t$(head -c 8 $O/$b.impg)\t$(stat -c %s $O/$b.impg)\t$l" >> $H/hprc.tsv; done; done
rm -rf $O; log "all done"
