#!/usr/bin/env bash
# Introgression on sub48 with the main-text rule (c) of 2026-12-12 (experiments/introgression/README.md, "Rule (c), nearest species"):
# impg untangle -w 100 -n 0 of each S. cerevisiae haplotype against all other sequences (as 07-fig5.sh, only -w 100 instead of -w 1k),
# then 17-opt-grid.py --dump clade,jaccard,best,none,0.0,0,0 (rank-1 haplotype species per 100 bp window, own strain and ScRAP clade
# excluded, adjacent windows of one species merged, no threshold), as 62-ladder.sh. AIS is scored with 58-ais-score.py on the published
# AIS truth, for rule (c) and for the step 07 calls (kept segments of results/introgression), so both rules share one truth.
# Usage: 02-rulec.sh   (on lambda01, after 01-run.sh; cores 96-127, 32 threads)
set -euxo pipefail
Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235; W=$Y/ci-tmp/sub48; A=$W/analysis/sub48; IN=$W/input
I=$Y/impg-9d150ec/target/release/impg; C=$Y/ci-tmp/introgression-ctl; CS=$C/scripts; AIS=$C/opt/published/ais
P=$W/align/sub48/fastga/none/paf/aln/alignments.paf; IDX=$A/index/fastga.none.paf.impg
O=$W/rulec; U=$O/untangle; CPUS=96-127; T=32
export TZ=Europe/Rome
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
mkdir -p "$U"
log "start: impg $($I --version), PAF $P, rule (c) scripts $CS (17-opt-grid.py md5 $(md5sum < $CS/17-opt-grid.py | cut -c1-8))"
Q=$(awk -F'\t' '$2 == "Saccharomyces cerevisiae" {print $1}' "$IN/sub48.species.tsv" | paste -sd,)
for h in ${Q//,/ }; do
  n=${h/\#/-}
  grep "^$h#" "$IN/sub48.fa.fai" | cut -f1 > "$U/$n.q.txt"; grep -v "^$h#" "$IN/sub48.fa.fai" | cut -f1 > "$U/$n.r.txt"
  /usr/bin/time -f '%e\t%U\t%M' -o "$U/$n.time" numactl --physcpubind=$CPUS "$I" untangle -a "$P" -i "$IDX" --sequence-files "$IN/sub48.fa" \
    -Q "$U/$n.q.txt" -R "$U/$n.r.txt" -w 100 -n 0 -t $T > "$U/$n.bedpe" 2> "$U/$n.log"
  log "$h: $(grep -vc '^#' "$U/$n.bedpe") BEDPE rows, wall/user/rss $(tr '\t' ' ' < "$U/$n.time")"
done
/usr/bin/python3 -I "$CS/17-opt-grid.py" --panel ais --untangle "$U" --untangle-name sub48_w100 --species "$IN/sub48.species.tsv" --fai "$IN/sub48.fa.fai" \
  --clades "$CS/clades.tsv" --projection "$C/recall.projection.tsv" --ais "$AIS/ais_truth.tsv" --endcalls "$CS/endcalls.tsv" --queries "$Q" \
  --minlens 0,250 --margins 0.0,0.05 --out "$O/rulec.grid.tsv" --dump clade,jaccard,best,none,0.0,0,0 > "$O/rulec.kept.tsv" 2> "$O/rulec.dump.log"
log "rule (c): $(wc -l < "$O/rulec.kept.tsv") kept segments"
awk -F'\t' 'FNR > 1 && $12 == "yes" {print $1 "\t" $2 "\t" $3 "\t" $5}' "$A"/fig5/introgression/segments.fastga.none.paf.*.tsv > "$O/step07.kept.tsv"
for r in rulec step07; do
  python3 -I "$CS/58-ais-score.py" "$AIS/ais_truth.tsv" "$AIS/ais_zones.tsv" "$IN/sub48.fa.fai" $r "$O/$r.kept.tsv" > "$O/$r.ais.score.tsv" 2> "$O/$r.score.log"
  log "$r AIS: $(tail -1 "$O/$r.ais.score.tsv")"
done
log "end"
