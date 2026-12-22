# The benchmark chosen with TEST = region set - cohort (sourced by 93, 94, 95 and 98, S0 = the scripts directory):
#   sv-hgsvc    published design: 265 SV regions, 64 HGSVCv3 samples (default)
#   cmrg-hgsvc  crossed (user 2026-12-22, not in the paper): 326 CMRG regions, 64 HGSVCv3 samples
#   sv-hprc     crossed: 265 SV regions, 38 HPRCy1 samples
# (the fourth, 326 CMRG regions on the 38 HPRCy1 samples, is 91-full38.sh)
TEST=${TEST:-sv-hgsvc}; MP=/moosefs/guarracino/impg-paper; TP=/scratch/guarracino/tmp/impg-paper; SVH=$MP/genotype-human-sv; X=$MP/genotype-human-cross
SV=$X/$TEST; LS=$TP/cross/$TEST; PUB=""   # no published calls for the crossed tests
case $TEST in sv-*) BED=$S0/resources/svs/svs_refined.hgsvcv3.bed;; cmrg-*) BED=$S0/resources/cmrgs_refined.hprcy1.bed;; *) echo "unknown TEST $TEST" >&2; exit 1;; esac
case $TEST in
*-hgsvc) LIST=$S0/resources/svs/1000G.hgsvcv3.txt; FLAG=$S0/resources/svs/flagger.exclude.hgsvcv3.bed; NS=64; LP=$TP/sv/in/partitions;;
*-hprc) LIST=$S0/resources/1000G.hprcy1.txt; FLAG=$S0/resources/flagger.exclude.hprcy2.bed; NS=38; LP=$TP/fair-tux/in/partitions;;   # LP: the partitions already on the tux nodes
*) echo "unknown TEST $TEST" >&2; exit 1;; esac
[ "$TEST" != sv-hgsvc ] || { SV=$SVH; LS=$TP/sv; PUB=$S0/resources/svs/cosigt_locityper_svs_hgsvcv3_30X.tsv.gz; }
SAMPLES=$(sed 's|.*/||; s|\.final\.cram$||; s|^CT21796_\(NA24385\)_.*|\1|' "$LIST"); NR=$(wc -l < "$BED")
[ "$(echo "$SAMPLES" | wc -l)" -eq "$NS" ]
