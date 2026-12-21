#!/usr/bin/env bash
# Recompute report numbers from the raw outputs with awk only (no code of the experiment): truth.tsv, r0.sup, regions.tsv.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
T=$W/regions/truth.tsv
awk -F'\t' '$2 == "Saccharomyces cerevisiae" && $1 != "S288C#0" {print $1}' $SPECIES > $R/out/cer42.txt
[ "$(wc -l < $R/out/cer42.txt)" = 42 ]
# 1. truth spanning pairs, all 47 haplotypes (README/eval log: 299,319)
log "N1 truth spanning pairs, 47 haplotypes: $(awk -F'\t' 'NR > 1 && $3 == 1' $T | wc -l) of $(awk 'NR > 1' $T | wc -l)"
# per setting: cer42 pairs with half, truth spans, bin by span_minus_len, call
calls() {  # $1 = run name; prints half, spans, sml, called for cer42 pairs
  awk -F'\t' -v C=$R/out/cer42.txt -v G=$W/regions/regions.tsv -v S=$W/runs/$1/r0.sup '
    BEGIN {while ((getline l < C) > 0) cer[l] = 1; while ((getline l < G) > 0) {split(l, a, "\t"); half[a[1]] = a[4]}
           while ((getline l < S) > 0) {split(l, a, "\t"); split(a[1], p, "#"); call[a[4] SUBSEP p[1] "#" p[2]] = 1}}
    NR > 1 && ($2 in cer) {print half[$1] "\t" $3 "\t" $7 "\t" (($1 SUBSEP $2) in call ? 1 : 0) "\t" $1}' $T
}
for s in paf.d10k paf.d40k; do
  calls $s | awk -F'\t' -v s=$s '
    $2 == 1 && $3 >= 5001 && $3 < 20001 {n5[$1]++; k5[$1] += $4}
    $2 == 1 && $3 >= 20001 {n20[$1]++; k20[$1] += $4}
    {tp[$1] += ($2 == 1 && $4 == 1); fp[$1] += ($2 == 0 && $4 == 1); fn[$1] += ($2 == 1 && $4 == 0)}
    END {for (h in tp) printf "N2-4 %s %s: ins5-20k %d/%d, ins>20k %d/%d, tp %d fp %d fn %d F1 %.4f\n", s, h, k5[h], n5[h], k20[h], n20[h], tp[h], fp[h], fn[h], 2 * tp[h] / (2 * tp[h] + fp[h] + fn[h])}' >&2
done
# 5. MAL1.core: cer42 truth spanning and PAF calls per -d
for d in 1k 10k 20k 25k 40k; do
  calls paf.d$d | awk -F'\t' -v d=$d '$5 == "named:MAL1.core" {t += $2; c += $4; tp += $2 && $4} END {printf "N5 MAL1.core paf.d%s: truth spanning %d, PAF calls %d (true %d)\n", d, t, c, tp}' >&2
done
# 6. SYNG gap 30000 -d 10k, tuning, cer42: missed (fn) and extra (fp), README 17,608 and 2,272; Ty stratum fp and precision
calls syng.g30000.d10k | awk -F'\t' -v G=$W/regions/regions.tsv 'BEGIN {while ((getline l < G) > 0) {split(l, a, "\t"); st[a[1]] = a[3]}}
  $1 == "tuning" {fn += ($2 == 1 && $4 == 0); fp += ($2 == 0 && $4 == 1)}
  $1 == "tuning" && st[$5] == "ty" {tfp += ($2 == 0 && $4 == 1); ttp += ($2 == 1 && $4 == 1)}
  END {printf "N6 syng.g30000.d10k tuning: missed %d, extra %d, extra in ty %d, ty precision %.4f\n", fn, fp, tfp, ttp / (ttp + tfp)}' >&2
