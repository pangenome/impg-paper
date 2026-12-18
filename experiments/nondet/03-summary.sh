#!/usr/bin/env bash
# Tables of 02-run.sh outputs (octopus06): distinct GFA md5 and node counts per setting and region, time and RSS, first differing stage.
set -euo pipefail
N=/scratch/guarracino/tmp/impg-paper/nondet
cat $N/runs/*/*/stats > $N/stats.tsv
echo "## setting region runs distinct_md5 nodes(per run) wall_s(mean) cpu_s(mean) maxRSS_KiB(max)"
awk -F'\t' '{s = $1; sub(/\.[0-9]+$/, "", s); k = s "\t" $2; n[k]++; if (!((k, $3) in seen)) {seen[k, $3]; d[k]++}; nodes[k] = nodes[k] (nodes[k] == "" ? "" : ",") $4;
  w[k] += $6; c[k] += $7 + $8; if ($9 > m[k]) m[k] = $9}
  END {for (k in n) printf "%s\t%d\t%d\t%s\t%.1f\t%.1f\t%d\n", k, n[k], d[k], nodes[k], w[k] / n[k], c[k] / n[k], m[k]}' $N/stats.tsv | sort
echo "## stage md5 distinct across the 5 dump runs (setting region stage distinct nodes)"
for f in $N/runs/dump.*/*/stages.tsv; do t=$(basename $(dirname $(dirname $f))); r=$(basename $(dirname $f)); awk -v s=${t%.*} -v r=$r '{print s "\t" r "\t" $0}' $f; done | \
  awk -F'\t' '{split($1, a, "."); k = a[2] "\t" $2 "\t" $3; if (!((k, $4) in seen)) {seen[k, $4]; d[k]++}; nodes[k] = nodes[k] (nodes[k] == "" ? "" : ",") $5} END {for (k in d) print k "\t" d[k] "\t" nodes[k]}' | sort -k1,1 -k2,2 -k3,3
echo "## stage md5 distinct across all 10 dump runs (5 -t 8 + 5 --deterministic): region stage distinct"
for f in $N/runs/dump.*/*/stages.tsv; do r=$(basename $(dirname $f)); awk -v r=$r '{print r "\t" $1 "\t" $2}' $f; done | sort -u | cut -f1,2 | uniq -c | awk '{print $2 "\t" $3 "\t" $1}'
echo "## -t 8 --deterministic md5 equal to -t 1 md5? region det_md5s t1_md5s"
for r in $(cut -f2 $N/stats.tsv | sort -u); do echo -e "$r\t$(awk -v r=$r '$2 == r && $1 ~ /^(det|dump\.det|dbg)\./ {print $3}' $N/stats.tsv | sort -u | tr '\n' ,)\t$(awk -v r=$r '$2 == r && $1 ~ /^t1\./ {print $3}' $N/stats.tsv | sort -u | tr '\n' ,)"; done
