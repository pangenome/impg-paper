#!/usr/bin/env bash
# Whole yeast11-cer sweep on octopus01, one step after the other; a done-file per step. Usage: nohup bash run-cer.sh > run-cer.log 2>&1 &
set -euxo pipefail
export SET=yeast11-cer
W=/tmp/impg-paper/syng-chain-gap-cer
cd $W
[ -e build.done ] || { bash scripts/00-build-cer.sh > build.log 2>&1; touch build.done; }
for s in 00-setup-cer 01-paf 02-syng 04-large-svs; do
  [ -e $s.done ] || { bash scripts/$s.sh > $s.log 2>&1; touch $s.done; }
done
mkdir -p fig
IMPG_COMMIT=$(cat bin/COMMIT) /tmp/impg-paper/syng-chain-gap/env/bin/python3 scripts/analyze.py $W $W/fig $SET > 03-analyze.log 2>&1
touch 03-analyze.done all.done
