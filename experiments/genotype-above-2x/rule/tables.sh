#!/usr/bin/env bash
# Tables of the fixed rule: TESTS="..." tables.sh [w]   (w = the wfmash calls). Calls of tune and hold of the CMRG depths are joined to all.*
set -euxo pipefail
R=/moosefs/guarracino/impg-paper/genotype-above-2x/rule; P=$R/../env/bin/python; w=${1:-}; T=${TESTS:-cmrg-1X cmrg-2X cmrg-5X cmrg-hprc cmrg-hgsvc cmrg-new sv-hprc sv-hgsvc sv-new}; i=impgd; p=fastga; [ "$w" = w ] && { i=impgw; p=wfmash; }; cd "$R"; h= ; a=
for t in $T; do for k in rule simple; do for x in $i syng $i+syng; do
  case $t in cmrg-1X|cmrg-2X|cmrg-5X|cmrg-hprc) (cat "calls/tune$w.$t.$k.$x.tsv"; tail -n +2 "calls/hold$w.$t.$k.$x.tsv") > "calls/all$w.$t.$k.$x.tsv"; [ $x = syng ] && [ "$w" = w ] || h="$h $k.$x=$([ $x = syng ] && echo syng || echo $p)=$t=calls/hold$w.$t.$k.$x.tsv";; esac
  [ $x = syng ] && [ "$w" = w ] || a="$a $k.$x=$([ $x = syng ] && echo syng || echo $p)=$t=calls/all$w.$t.$k.$x.tsv"; done; done; done
$P scripts/count.py hold "tables/hold$w.tsv" $h > /dev/null; $P scripts/count.py all "tables/all$w.tsv" $a > /dev/null; $P scripts/regions.py "tables/all$w" all $(echo "$a" | tr ' ' '\n' | grep '^rule')
