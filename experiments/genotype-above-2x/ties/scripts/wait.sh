#!/usr/bin/env bash
# Waits for done files of run.sh, then prints the logs. Usage: wait.sh SECONDS NAME...
D=/moosefs/guarracino/impg-paper/genotype-above-2x/ideas/ties; T=$1; shift; for ((i = 0; i < T; i += 3)); do k=0; for n in "$@"; do [ -e "$D/done/$n.done" ] || k=1; done; [ $k = 0 ] && break; sleep 3; done
for n in "$@"; do echo "== $n $(cat "$D/done/$n.done" 2>/dev/null || echo running)"; cat "$D/logs/$n.log"; done
