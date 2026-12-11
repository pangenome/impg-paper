#!/bin/bash
# Check that 17-opt-grid.py reproduces experiments/yeast235/introgression_call.py: for 10 configurations (the default and 9 that change
# every option at least once), on panels ctl and y12 with untangle w1k (and ctl auto_m1k, y12 w2k with printed-score ties), compare the kept segments
# (contig, start, end, donor) of the caller with the --dump of the grid. Any difference stops the script.
set -euxo pipefail
source "$(dirname "$0")/07-ctl-config.sh"
V=$W/opt/verify
P=$W/opt/panels
mkdir -p $V
CFGS="all,jaccard,best,none,0.1,5000,10000
clade,jaccard,best,none,0.1,5000,10000
all,identity,best,none,0.05,5000,2000
clade,jaccard,median,none,0.1,2000,3000
all,jaccard,k2,jaccard:0.95,0.02,10000,1000
clade,identity,k5,identity:0.98,0.2,0,1000
all,jaccard,k10,identity:0.9,0.1,5000,5000
clade,jaccard,k2,none,0.05,2000,2000
all,identity,median,jaccard:0.9,0.02,0,3000
clade,jaccard,best,identity:0.95,0.1,10000,10000"
n=0
for pu in ctl:w1k y12:w1k ctl:auto_m1k y12:w2k; do
  p=${pu%%:*}; u=${pu##*:}
  while IFS=, read -r mode metric scref mind margin bridge minlen; do
    n=$((n+1)); D=$V/$p.$u.$n; mkdir -p $D
    opts="--metric $metric --sc-ref $scref"
    [ $mind = none ] || opts="$opts --min-donor $mind"
    [ $mode = all ] || opts="$opts --exclude-clade $S/clades.tsv"
    python3 -I $S/introgression_call.py $W/opt/untangle/$p $D/caller $margin $bridge $minlen $P/$p/$p.species.tsv $P/$p/$p.fa.fai $u $opts > $D/caller.log 2>&1
    awk -F'\t' 'FNR>1 && $12=="yes"{print $1"\t"$2"\t"$3"\t"$5}' $D/caller/segments.$u.*.tsv | sort > $D/caller.kept.tsv
    $PY -I $S/17-opt-grid.py --panel $p --untangle $W/opt/untangle/$p/$u/untangle --untangle-name $u --species $P/$p/$p.species.tsv --fai $P/$p/$p.fa.fai \
      --clades $S/clades.tsv --projection $W/recall.projection.tsv --ais $S/ais_expected.tsv --endcalls $S/endcalls.tsv --out $D/grid.tsv \
      --dump "$mode,$metric,$scref,$mind,$margin,$bridge,$minlen" 2> $D/grid.log | sort > $D/grid.kept.tsv
    log "$p $u config $n ($mode $metric $scref $mind margin $margin bridge $bridge minlen $minlen): caller $(wc -l < $D/caller.kept.tsv) kept segments, grid $(wc -l < $D/grid.kept.tsv)"
    cmp $D/caller.kept.tsv $D/grid.kept.tsv
  done <<< "$CFGS"
done
log "end: $n comparisons, all identical"
