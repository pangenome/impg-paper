#!/usr/bin/env bash
# Compare the md5 tables of 02-equal.sh: versions, threads, PAF against TPA. Usage: 02-compare.sh
set -euxo pipefail
source $(dirname $0)/config.sh
E=$N/equal; MD=$E/md5.tsv
cat $E/old/md5.tsv <(tail -n +2 $E/main/md5.tsv) <(tail -n +2 $E/tpab/md5.tsv) > $MD
python3 -I - $MD <<'P' | tee $E/summary.txt
import sys
r = {tuple(l.rstrip("\n").split("\t")[:3]): l.rstrip("\n").split("\t")[3] for l in list(open(sys.argv[1]))[1:]}
def cmp(name, pairs):
    p = list(pairs); bad = [a for a, b in p if r[a] != r.get(b)]
    print(f"{name}: {len(p) - len(bad)} identical of {len(p)}", *("  differs: " + " ".join(x) for x in bad), sep="\n")
for b in ("main", "tpab"): cmp(f"old vs {b}", ((k, (b,) + k[1:]) for k in r if k[0] == "old"))
cmp("1 vs 32 threads", ((k, (k[0], k[1], k[2].replace(".t1.", ".t32."))) for k in r if ".t1." in k[2]))
for b in ("old", "main", "tpab"): cmp(f"{b}: PAF vs TPA", ((k, (b, "tpa1", k[2])) for k in r if k[:2] == (b, "paf")))
P
touch $N/02.done
