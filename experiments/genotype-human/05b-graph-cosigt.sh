#!/usr/bin/env bash
# Diagnostic method "graph.cosigt": COSIGT's own genotyper on the impg region graph and on the same GAFs as the impg graph
# path (05-graph-region.sh), with COSIGT 4b345e6's rules and containers: odgi view/paths -H (odgi_utils), panplexity
# -t auto -k 16 -w 100 -d 100 --complexity linguistic (panplexity_filter), coverage_outliers.r (filter_nodes), gafpack
# --len-scale --weight-queries (gafpack_coverage), cosigt --ploidy 2 -m mask (cosigt_genotype; no cluster json, which only
# labels haplogroups). Differences between "graph" and "graph.cosigt" calls come from the genotyper (coverage weighting,
# node mask, candidate scoring); differences between "graph.cosigt" and COSIGT's published calls come from the graph.
# Writes DIR/cosigt.done with 0 at the end.
# Usage: [SAMPLES=... SFX=...] 05b-graph-cosigt.sh CHR START END
set -euxo pipefail
source "$(dirname "$0")/config.sh"
C=$1; ST=$2; EN=$3; r=${C}_${ST}_${EN}
D=$W/graph$SFX/$r; cd "$D"
[ -s done ] || { log "$r: graph path not finished"; exit 1; }
ODGI=$CS/0e337caa17af96219156ee4b1ba6847f.simg; PPX=$CS/ec62fef5627f396a3977745ecc7a5e05.simg; RENV=$CS/c1b4ea4c06154a066163ddf71077e600.simg
GP=$CS/36af7b39399e1547e8f9d9d3f88a9754.simg; CO=$CS/0cf15af56abe0fe13162f167347f4640.simg
T=$D/steps.tsv
step() { local n=$1 tf; shift; tf=$(mktemp -p "$D"); local rc=0; /usr/bin/time -f '%e\t%M' -o "$tf" bash -c "$*" || rc=$?; printf '%s\t%s\t%s\t%s\n' "$r" "$n" "$rc" "$(tail -1 "$tf")" >> "$T"; rm -f "$tf"; return "$rc"; }
mkdir -p cosigt; cd cosigt
step odgi_utils "apptainer exec -B '$W' '$ODGI' bash -c 'set -euo pipefail; odgi build -g ../g.gfa -o g.og; odgi view -i g.og -g | gzip > g.gfa.gz; odgi paths -i g.og -H | cut -f 1,4- | gzip > paths.tsv.gz' > odgi.log 2>&1"
zgrep '^S' g.gfa.gz | awk '{print("node."$2, length($3))}' OFS='\t' > node.length.tsv
# the GAFs name the nodes of ../g.gfa: the odgi graph must keep every node id and sequence
cmp <(grep '^S' ../g.gfa | cut -f2,3 | sort) <(zgrep '^S' g.gfa.gz | cut -f2,3 | sort) || { log "$r: odgi changed node ids or sequences"; exit 1; }
step panplexity "apptainer exec -B '$W' '$PPX' panplexity --input-gfa g.gfa.gz -t auto -k 16 -w 100 -d 100 --complexity linguistic -m panplexity.mask.tsv --threads 1 > panplexity.log 2>&1"
step filter_nodes "apptainer exec -B '$W' '$RENV' Rscript '$W/cosigt/cosigt_smk/workflow/scripts/coverage_outliers.r' paths.tsv.gz '$D/cosigt/g' node.length.tsv panplexity.mask.tsv > filter_nodes.log 2>&1"
[ -s g.mask.tsv ] || { log "$r: coverage_outliers.r wrote no g.mask.tsv"; exit 1; }
log "$r: $(wc -l < node.length.tsv) nodes, panplexity keeps $(grep -c '^1' panplexity.mask.tsv), final mask keeps $(grep -c '^1' g.mask.tsv)"
for s in $SAMPLES; do
  if [ ! -s "../$s.gaf" ]; then log "$r $s: no GAF, NO_CALL"; continue; fi
  step "$s.gafpack" "apptainer exec -B '$W' '$GP' gafpack --gfa g.gfa.gz --gaf ../$s.gaf --len-scale --weight-queries | gzip > $s.gafpack.gz"
  step "$s.cosigt" "apptainer exec -B '$W' '$CO' cosigt -p paths.tsv.gz -g $s.gafpack.gz -m g.mask.tsv -o '$D/cosigt/$s/$r' -i $s --ploidy 2 > $s.cosigt.log 2>&1"
  log "$r $s: graph.cosigt call $(tail -n 1 "$s/$r/$r.cosigt_genotype.tsv")"
done
rm -f g.og
# the GAFs (0.5 GB per sample on chr20_64102394_64242253) are deleted after both genotypers used them (disk); the diagnosis
# regenerates them for the regions it inspects
for s in $SAMPLES; do rm -f "../$s.gaf"; done
echo 0 > ../cosigt.done
