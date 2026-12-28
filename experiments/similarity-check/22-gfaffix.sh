#!/usr/bin/env bash
# Test A, the pairs that stay different when we run gfaffix on our graph (06-odgi-compare.py): the graph that impg itself gives to gfaffix, in every
# window with such a pair. impg runs the gfaffix next to its own binary, so a wrapper there keeps the input. Usage: 22-gfaffix.sh PROCESSES (up to 15 GB each)
set -euxo pipefail
[ "$1" != one ] || set +x
source /moosefs/guarracino/tmp/impg-paper/similarity-check/scripts/config.sh
O=$L/gfaffix
if [ "$1" = one ]; then
  mkdir -p $O/$2; cd $O/$2; r=$(awk -v n=$2 '$4 == n {print $1 ":" $2 "-" $3}' $W/bed/{genes,windows}.bed)
  KEEP=$O/$2/input.gfa $O/bin/impg query -a $PAF -i $IDX --sequence-files $FA -r "$r" -d $D -t 1 -o gfa --gfa-engine poa --deterministic --force-large-region -O graph > impg.out 2> impg.log
  for g in input graph; do odgi build -g $g.gfa -o $g.og 2> $g.log; odgi similarity -i $g.og > $g.ind; done; exit
fi
log "start on $(hostname)"; mkdir -p $O/bin; cp $IMPG $O/bin/impg; printf '#!/bin/bash\ncp "$1" "$KEEP"; exec %s "$@"\n' $GFAFFIX > $O/bin/gfaffix; chmod +x $O/bin/gfaffix
awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) h[$i] = i; next} $h["graph"] == "fixed" && $h["mode"] == "ind" && $h["class"] == "one" && $h["other_than_on_impg_graph"] > 0 {print $h["region"]}' $W/tables/a.regions.tsv > $O/list
timed gfaffix xargs -P $1 -L 1 bash $W/scripts/22-gfaffix.sh one < $O/list
$PY - $L $O > $W/tables/a.gfaffix.tsv <<'PY'
import csv, sys
L, O = sys.argv[1:]; T = lambda p: {tuple(sorted((r["group.a"], r["group.b"]))): r["intersection"] for r in csv.DictReader(open(p), delimiter="\t") if r["group.a"] != r["group.b"]}
print("region", "pairs", "input_of_gfaffix_in_impg_against_impg_similarity", "graph_of_impg_against_impg_similarity", "graph_of_impg_against_the_earlier_run", "our_graph_after_gfaffix_against_graph_of_impg", "nodes_input_of_impg", "nodes_our_graph", sep="\t")
for r in open(f"{O}/list").read().split():
    d, o = f"{L}/impg/{r}", f"{O}/{r}"; S, I, G, G0, F = T(f"{d}/ind"), T(f"{o}/input.ind"), T(f"{o}/graph.ind"), T(f"{d}/impg.ind"), T(f"{d}/fixed.ind"); D = lambda a, b: sum(a.get(k) != b.get(k) for k in a.keys() | b.keys())
    print(r, len(S), D(I, S), D(G, S), D(G, G0), D(F, G), *(sum(l[0] == "S" for l in open(p)) for p in (f"{o}/input.gfa", f"{d}/raw.gfa")), sep="\t")
PY
cat $W/tables/a.gfaffix.tsv; log done
