#!/usr/bin/env bash
# Watch bench.sh on octopus01 every 60 s: print each new BENCH/RUNFAIL/start line, each new ERROR or panic line in any run's partition.log,
# and DIED if bench.sh is gone without bench.done. Exits after bench.done or DIED.
W=/tmp/impg-paper/partbench; seen=$(mktemp)
while true; do
  { grep -aE '^(BENCH|RUNFAIL)|^[0-9T:+-]+ start ' $W/logs/bench.log; grep -aHE 'ERROR|panicked' $W/run/*/partition.log 2>/dev/null | cut -c1-300; } | sort -u > $seen.new
  comm -13 $seen $seen.new; mv $seen.new $seen
  if [ -e $W/bench.done ]; then echo "DONE $(tail -1 $W/logs/bench.log)"; exit 0; fi
  if ! ps -u "$USER" -o args= | grep -qx 'bash ./bench.sh\|/bin/bash ./bench.sh'; then echo "DIED bench.sh is not running and bench.done is missing: $(tail -c 300 $W/logs/bench.log | tr '\n' ' ')"; exit 1; fi
  sleep 60
done
