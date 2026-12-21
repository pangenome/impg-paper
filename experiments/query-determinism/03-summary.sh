#!/usr/bin/env bash
# lambda01: tables of 02-run.sh -> W/tables: runs.tsv (one row per run), final.tsv (distinct final GFA md5 per mode and region),
# stages.tsv (distinct md5 per stage, mode and region; the first stage with more than 1 md5 is the cause), kept.tsv (kept r461/r464 graphs).
set -euxo pipefail
W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/query-determinism; T=$W/tables; mkdir -p $T
M4=/moosefs/guarracino/impg-paper/genotype-human-rerun464; M1=/moosefs/guarracino/impg-paper/genotype-human-rerun461
{ printf 'tag\tregion\tgfa_md5\tS\tL\twall_s\tuser_s\tsys_s\tmaxrss_KiB\tsort_log\n'
  for d in $W/runs/*/*; do printf '%s\t%s\n' "$(cat $d/stats)" "$(sed 's/  */ /g; s/^ //' $d/sortmode)"; done; } > $T/runs.tsv
# mode = tag without its run number (dump.hog, dump.det, dump.t1, time.hog, time.det)
{ printf 'mode\tregion\truns\tdistinct_md5\tmd5s\tnodes\twall_s_mean\tcpu_s_mean\tmaxrss_KiB_max\n'
  awk -F'\t' 'NR > 1 {m = $1; sub(/\.[0-9]+$/, "", m); k = m "\t" $2; n[k]++; if (!((k, $3) in s)) {s[k, $3]; d[k]++; md[k] = md[k] (md[k] == "" ? "" : ",") $3}
    no[k] = no[k] (no[k] == "" ? "" : ",") $4; w[k] += $6; c[k] += $7 + $8; if ($9 > r[k]) r[k] = $9}
    END {for (k in n) printf "%s\t%d\t%d\t%s\t%s\t%.2f\t%.2f\t%d\n", k, n[k], d[k], md[k], no[k], w[k] / n[k], c[k] / n[k], r[k]}' $T/runs.tsv | sort; } > $T/final.tsv
# stage files of the dump runs, plus the debug-dir PAF/FASTA files (md5 as written, and md5 of the sorted lines)
{ printf 'mode\tregion\tstage\truns\tdistinct_md5\tnodes_or_lines\n'
  for f in $W/runs/dump.*/*/stages.tsv $W/runs/dump.*/*/debug.tsv; do t=$(basename $(dirname $(dirname $f))); r=$(basename $(dirname $f))
    if [ $(basename $f) = debug.tsv ]; then awk -v t=$t -v r=$r '{print t "\t" r "\taln:" $1 "\t" $2 "\t" $4; print t "\t" r "\taln:" $1 ".sorted\t" $3 "\t" $4}' $f
    else awk -v t=$t -v r=$r '{print t "\t" r "\t" $1 "\t" $2 "\t" $3}' $f; fi; done |
  awk -F'\t' '{m = $1; sub(/\.[0-9]+$/, "", m); k = m "\t" $2 "\t" $3; n[k]++; if (!((k, $4) in s)) {s[k, $4]; d[k]++}; no[k] = no[k] (no[k] == "" ? "" : ",") $5}
    END {for (k in n) printf "%s\t%d\t%d\t%s\n", k, n[k], d[k], no[k]}' | sort -k1,1 -k2,2 -k3,3; } > $T/stages.tsv
# do Hogwild and deterministic runs share the stages before the first sort?
{ printf 'region\tstage\tdistinct_md5_over_hog_and_det_runs\n'
  for f in $W/runs/dump.{hog,det}.*/*/stages.tsv; do r=$(basename $(dirname $f)); awk -v r=$r '{print r "\t" $1 "\t" $2}' $f; done | sort -u | cut -f1,2 | uniq -c | awk '{print $2 "\t" $3 "\t" $1}'; } > $T/stages.hog_vs_det.tsv
r=chr15_41380371_41402519
{ printf 'graph\tgfa_md5\tS\n'
  for g in r461.pilot.hogwild:$M1/tux09/pilot/impgd r464.pilot.hogwild:$M4/tux09/pilot/impgd r461.holdout.det:$M1/tux07/run/impgd r464.holdout.det:$M4/tux06/run/impgd; do
    f=${g#*:}/$r/g.gfa; printf '%s\t%s\t%s\n' "${g%%:*}" "$(md5sum < $f | cut -c1-12)" "$(grep -c '^S' $f)"; done; } > $T/kept.$r.tsv
for f in $T/*.tsv; do echo "== $f"; column -t -s $'\t' $f; done
