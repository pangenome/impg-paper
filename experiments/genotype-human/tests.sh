# The benchmark chosen with TEST = region set - cohort (sourced by 93, 94, 95 and 98, S0 = the scripts directory):
#   sv-hgsvc    published design: 265 SV regions, 63 of its 64 HGSVCv3 samples (default). HG00514 is out (user 2026-12-26), because its assembly files are corrupted and the HGSVC replaced them
#   cmrg-hgsvc  crossed (user 2026-12-22, not in the paper): 326 CMRG regions, the same 63 HGSVCv3 samples
#   sv-hprc     crossed: 265 SV regions, 38 HPRCy1 samples
# (the fourth, 326 CMRG regions on the 38 HPRCy1 samples, is 91-full38.sh)
# Leave-all-out, as in the paper (user 2026-12-24, 105-new-people.sh): people whose sequences are not in the panel, without HG00733 and HG02818 (in both cohorts)
#   cmrg-new    36 HPRCy1 samples on the CMRG panel of cmrg-hgsvc
#   sv-new      61 HGSVCv3 samples on the SV panel of sv-hprc
# Low coverage: cmrg-1X, cmrg-2X, cmrg-5X   the published low-coverage design (user 2026-12-24): the 38 people and graphs of the CMRG test at 30X, reads sampled as the paper
# PANEL = the test with the graphs and databases, COHORT = the test with the people's reads and true haplotypes
TEST=${TEST:-sv-hgsvc}; MP=/moosefs/guarracino/impg-paper; TP=/scratch/guarracino/tmp/impg-paper; SVH=$MP/genotype-human-sv; X=$MP/genotype-human-cross
SV=$X/$TEST; LS=$TP/cross/$TEST; PUB=""   # no published calls for the crossed tests
case $TEST in sv-*) BED=$S0/resources/svs/svs_refined.hgsvcv3.bed;; cmrg-*) BED=$S0/resources/cmrgs_refined.hprcy1.bed;; *) echo "unknown TEST $TEST" >&2; exit 1;; esac
case $TEST in cmrg-new) PANEL=cmrg-hgsvc; COHORT=cmrg-hprc;; sv-new) PANEL=sv-hprc; COHORT=sv-hgsvc;; cmrg-[125]X) PANEL=cmrg-hprc; COHORT=cmrg-hprc;; *) PANEL=$TEST; COHORT=$TEST;; esac
case $COHORT in *-hgsvc) LIST=$S0/resources/svs/1000G.hgsvcv3.txt; NS=63;; *-hprc) LIST=$S0/resources/1000G.hprcy1.txt; NS=38;; *) echo "unknown TEST $TEST" >&2; exit 1;; esac
case $PANEL in   # LP: the partitions already on the tux nodes
*-hgsvc) FLAG=$S0/resources/svs/flagger.exclude.hgsvcv3.bed; LP=$TP/sv/in/partitions;;
*-hprc) FLAG=$S0/resources/flagger.exclude.hprcy2.bed; LP=$TP/fair-tux/in/partitions;; esac
[ "$TEST" != sv-hgsvc ] || { SV=$SVH; LS=$TP/sv; PUB=$S0/resources/svs/cosigt_locityper_svs_hgsvcv3_30X.tsv.gz; }
SAMPLES=$(sed 's|.*/||; s|\.final\.cram$||; s|^CT21796_\(NA24385\)_.*|\1|' "$LIST" | grep -vx HG00514); NR=$(wc -l < "$BED")
if [ "$PANEL" != "$COHORT" ]; then SV=$MP/genotype-human-new/$TEST; LS=$TP/new/$TEST; PUB=$(ls "$S0"/resources/leave_all_out/cosigt_"${TEST%-new}"s_*.tsv.gz)
  SAMPLES=$(grep -vxE 'HG00733|HG02818' <<< "$SAMPLES"); NS=$((NS - 2)); fi
[ "$(echo "$SAMPLES" | wc -l)" -eq "$NS" ]
GR=$SV/graphs; GL=$TP/cross/$PANEL/run; FRAC=""   # GR, GL: graph files on /moosefs and on the tux node that made them, FRAC: samtools view -s of the paper
case $TEST in cmrg-1X) FRAC=42.0333;; cmrg-2X) FRAC=42.0667;; cmrg-5X) FRAC=42.1667;; esac
[ -z "$FRAC" ] || { SV=$MP/genotype-human-new/$TEST; LS=$TP/new/$TEST; PUB=$S0/resources/cosigt_locityper_cmrgs_hprcy1_${TEST#cmrg-}.tsv.gz; GR=$MP/genotype-human-new/cmrg-hprc/graphs; GL=$TP/holdout/r38/run; }
SVO=$SV/out; [ -z "${ONLY:-}" ] || { SAMPLES=$(tr ' ' '\n' <<< "$ONLY"); NS=$(wc -l <<< "$SAMPLES"); SVO=$SV/out.test; }   # ONLY: a try on some people, calls apart
