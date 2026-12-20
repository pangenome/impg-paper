#!/usr/bin/env bash
# After run.sh on octopus07 wrote run.done: copy its tables to results/, draw Fig. 3 from a copy of the yeast12nd figure tables
# (experiments/hapseeds/figures-run/data/yeast12nd, impg a39d01a) where only the Fig. 3c-e tables of impg are replaced
# (graph/var impg and laced, laced.check.tsv, Fig. 3b partitions.bed and partition.stats.tsv of results/partition from partition.sh, strict.tsv, vcf_* columns of the FastGA rows of regions.tsv); PGGB rows and
# every other panel stay on yeast12nd. Usage: finish.sh SHA7   (on the laptop). Output: fig/fig3-graph.pdf and .png, the draft's
# fig/fig3-graph.pdf, results/plot.log. Needs run.sh STEPS 'laced region align' done (run2.done = 0); strict.tsv (Fig. 3d) is
# replaced only when the chrV step (run.done = 0) or resume-strict.sh (run3.done = 0) wrote it, else Fig. 3d stays on yeast12nd and the log says so
set -euxo pipefail
S7=$1
H=$(cd "$(dirname "$0")" && pwd); E=$(cd "$H/.." && pwd); DRAFT=$(cd "$E/../drafts/bioinformatics-2027-01/fig" && pwd)
W=/scratch/guarracino/tmp/impg-paper/fig3-$S7
rc=$(ssh octopus07 cat $W/run2.done)
[ "$rc" = 0 ] || { echo "run.sh (laced region align) exit $rc, see octopus07:$W/run2.log" >&2; exit 1; }
STRICT=$(ssh octopus07 "cat $W/run3.done 2>/dev/null || cat $W/run.done 2>/dev/null || echo running")   # run3: resume-strict.sh
# STRICT_POP=vcfbub: Fig. 3d from strict-vcfbub.sh (vcfbub -l 0 -a 10000 on both VCFs, vcfbub.done), plot log results/plot.vcfbub.log
STRICT_POP=${STRICT_POP:-lv0}; ST=$H/results/strict.tsv; PL=$H/results/plot.log
if [ "$STRICT_POP" = vcfbub ]; then STRICT=$(ssh octopus07 "cat $W/vcfbub.done 2>/dev/null || echo running"); ST=$H/results/strict-vcfbub/strict.tsv; PL=$H/results/plot.vcfbub.log; fi
mkdir -p "$H/results" "$H/fig"
rsync -a "octopus07:$W/out/" "$H/results/"
rsync -a "octopus07:$W/run*.log" "$H/results/"   # run3.log only when resume-strict.sh ran
rsync -a "octopus07:$W/part/out/" "octopus07:$W/part.log" "$H/results/partition/"   # Fig. 3b, partition.sh
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
cp -r "$E/hapseeds/figures-run/data/yeast12nd" "$T/"; Y=$T/yeast12nd
for g in impg laced; do for t in windows haplotypes; do cp "$H/results/$g.$t.tsv" "$Y/graph/var/"; done; done
cp "$H/results/laced.check.tsv" "$Y/graph/wfmash.giant_0.99.paf/laced.check.tsv"
for s in wfmash.none.paf wfmash.tree_5_2_0.05.paf wfmash.giant_0.99.paf; do cp "$H/results/partition/$s/partitions.bed" "$H/results/partition/$s/partition.stats.tsv" "$Y/graph/$s/"; done   # Fig. 3b, partition.sh
if [ "$STRICT" = 0 ]; then cp "$ST" "$Y/graph/chrV/strict/strict.tsv"
else echo "[$(date '+%F %T %Z')] chrV strict step ($STRICT_POP): done file '$STRICT', Fig. 3d stays on yeast12nd (impg a39d01a)" >&2; fi
python3 -I - "$Y/region/regions.tsv" "$H/results/regions.vcf.tsv" <<'PY'
import sys
p, q = sys.argv[1:3]
rows = [l.rstrip('\n').split('\t') for l in open(p)]; h = rows[0]
new = {(r[0], r[1]): r for r in (l.rstrip('\n').split('\t') for l in list(open(q))[1:])}
nh = open(q).readline().rstrip('\n').split('\t')
n = 0
for r in rows[1:]:
    k = (r[0], r[1])
    if k not in new: continue
    for c in ('vcf_snv', 'vcf_indel', 'vcf_other'):
        print(f'{r[1]} {c}: a39d01a {r[h.index(c)]} -> {new[k][nh.index(c)]}', file=sys.stderr); r[h.index(c)] = new[k][nh.index(c)]
    n += 1
if n != len(new): sys.exit(f'{n} of {len(new)} regions found in {p}')
open(p, 'w').write(''.join('\t'.join(r) + '\n' for r in rows))
PY
mkdir -p "$T/fig"
python3 "$E/figures/plot_figures.py" "$Y" "$T/fig" 2> "$PL"
grep 'Fig. 3[cde]' "$PL"
cp "$T/fig/fig3-graph.pdf" "$H/fig/"; cp "$T/fig/fig3-graph.pdf" "$DRAFT/"   # only Fig. 3 changes
pdftoppm -png -r 200 -singlefile "$H/fig/fig3-graph.pdf" "$H/fig/fig3-graph"
echo "[$(date '+%F %T %Z')] end finish.sh"
