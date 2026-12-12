#!/usr/bin/env bash
# Where the realignment time goes: depth over S288C#0#chrIII (12 threads) and untangle -w auto of S288C#0#chrIII with the profiling
# build (prof/gap-timing, logs every BiWFA gap: both lengths and microseconds), then the time per gap class.
# Usage: 13-gap-prof.sh
set -euxo pipefail
source "$(dirname "$0")/config.sh"
U=$W/bin/profbin.impg; O=$W/prof/gaps; mkdir -p $O
grep -v '^S288C#' $CER > $O/r.txt
IMPG_GAP_PROF=1 taskset -c $CORES /usr/bin/time -f "%e %M" -o $O/depth.time $U depth -a $SYNG --sequence-files $SFA --syng-max-chain-gap $GAP \
  -r S288C#0#chrIII:0-341580 -O $O/depth -t $THREADS 2> $O/depth.err
log "depth chrIII: $(cat $O/depth.time)"
IMPG_GAP_PROF=1 taskset -c $CORES /usr/bin/time -f "%e %M" -o $O/auto.time $U untangle -a $SYNG --sequence-files $SFA --syng-max-chain-gap $GAP \
  -q S288C#0#chrIII -R $O/r.txt -w auto -m 1k -n 5 -t $THREADS > $O/auto.bedpe 2> $O/auto.err
log "untangle -w auto chrIII: $(cat $O/auto.time)"
for n in depth auto; do
  grep -a '^GAPPROF' $O/$n.err | /usr/bin/python3 -I -c '
import sys
cls = {}; top = []
for l in sys.stdin:
    _, a, b, us = l.split("\t"); a, b, us = int(a), int(b), int(us)
    d, m = abs(a - b), min(a, b)
    k = "sides differ < 63 bp" if d < 63 else ("mostly indel (diff > shorter side)" if d > m else "unequal, mostly alignable")
    c = cls.setdefault(k, [0, 0, 0]); c[0] += 1; c[1] += us; c[2] += a + b
    top.append((us, a, b))
tot = sum(c[1] for c in cls.values())
print("class\tgaps\tseconds\tshare\tbp")
for k, c in sorted(cls.items(), key=lambda x: -x[1][1]): print("%s\t%d\t%.1f\t%.3f\t%d" % (k, c[0], c[1] / 1e6, c[1] / tot, c[2]))
print("# 10 slowest gaps: seconds, homolog side bp, range side bp")
for us, a, b in sorted(top, reverse=True)[:10]: print("%.2f\t%d\t%d" % (us / 1e6, a, b))
' > $O/$n.gaps.tsv
  cat $O/$n.gaps.tsv >&2
done
log end
