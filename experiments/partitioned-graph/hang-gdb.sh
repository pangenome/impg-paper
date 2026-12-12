#!/usr/bin/env bash
# Run impg d98a430 partition -o gfa under gdb (ptrace_scope 1 forbids attach), stop it once it hangs, dump every thread's stack.
# Usage: hang-gdb.sh LABEL (wfmash.none.paf | wfmash.tree_5_2_0.05.paf)
set -euxo pipefail
Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235
S=$Y/ci-tmp/partfix
L=$1
IMPG=${IMPG:-$Y/impg-d98a430/target/release/impg}
read -r _ paf idx < <(awk -F'\t' -v l="$L" '$1 == l' $Y/analysis/yeast12/graph/inputs.tsv)
O=$S/hang/$L; rm -rf "$O"; mkdir -p "$O/gfa" "$O/tmp"
cd "$O/tmp"
echo "$(date -Is) start gdb run of $IMPG on $paf"
taskset -c 0-31 gdb -q -batch -nx \
  -ex 'set pagination off' -ex 'set print thread-events off' -ex 'set confirm off' \
  -ex 'handle SIGPIPE nostop noprint pass' -ex 'handle SIGINT stop print nopass' \
  -ex 'run' -ex 'info threads' -ex 'thread apply all bt 40' -ex 'kill' \
  --args "$IMPG" partition -a "$paf" -i "$idx" --sequence-files $Y/input/yeast12.fa -w 100000 -d 20k -o gfa --separate-files \
  --output-folder "$O/gfa" --deterministic -t 32 > "$O/gdb.out" 2> "$O/impg.log" &
gpid=$!
sleep 5
ipid=$(pgrep -P $gpid -x impg || pgrep -P $gpid)
echo "$(date -Is) gdb pid $gpid impg pid $ipid"
# Hang = the impg log has not grown for 180 s and the process used < 2 s of CPU in that time.
last=-1; idle=0
while kill -0 $ipid 2>/dev/null; do
  sz=$(stat -c %s "$O/impg.log"); cpu=$(awk '{print $14+$15}' /proc/$ipid/stat); thr=$(ls /proc/$ipid/task | wc -l); rss=$(awk '/VmRSS/{print $2}' /proc/$ipid/status)
  echo "$(date -Is) log_bytes $sz cpu_ticks $cpu threads $thr rss_kib $rss"
  if [ "$sz" = "$last" ] && [ $((cpu - lastcpu)) -lt 200 ]; then idle=$((idle + 30)); else idle=0; fi
  last=$sz; lastcpu=$cpu
  if [ $idle -ge 180 ]; then echo "$(date -Is) hang detected: SIGINT to $ipid"; kill -INT $ipid; break; fi
  sleep 30
done
wait $gpid || echo "gdb exit $?"
echo "$(date -Is) done"; grep -c '^Thread ' "$O/gdb.out" || true
touch "$O/done"
