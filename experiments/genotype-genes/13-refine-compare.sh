#!/usr/bin/env bash
# impg refine on the PAF and on the SYNG index with impg main >= e05ef8f (#412: pieces merge only when close on the
# homolog axis), both region sets, COSIGT's settings (-d 200000 --span-bp 1000 --pansn-mode haplotype --extension-step
# 10000), plus SYNG --no-merge; then the cause of every region where the two give a different window or support.
# Cause test: for each region that differs, refine without extension (--max-extension 0) on its pre-refine window and on
# both refined windows, each whole and as its first and last 2 kb, on both inputs; refine_cause.py joins the spanning
# haplotypes. A haplotype that spans on SYNG and not on the PAF is tested again with --syng-max-chain-gap 1000 (chains
# joined across gaps of 1-30 kb no longer count) and with --no-merge (refine's merge of pieces within -d on the homolog
# axis no longer counts), and its PAF pieces (impg query -d 0 -o bedpe) give the gap the SYNG chain bridges.
# The genotyping region sets (02-regions.sh, impg 0e25462 PAF refine) are not changed.
# Usage: 13-refine-compare.sh IMPG CORES   (lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
BIN=$1; C=$2; N=$(taskset -c "$C" nproc); D=$W/regions; R=$W/refine-$(git -C "$(dirname "$(dirname "$(dirname "$BIN")")")" rev-parse --short=7 HEAD); mkdir -p "$R"
git -C "$(dirname "$(dirname "$(dirname "$BIN")")")" merge-base --is-ancestor e05ef8f HEAD || { log "$BIN is not built from a commit containing e05ef8f"; exit 1; }
log "start refine compare: $BIN ($("$BIN" --version)), out $R, $N threads on $C"
COMMON=(--span-bp 1000 --pansn-mode haplotype --extension-step 10000 -t "$N")
PAF=(-a "$FASTGA_PAF" -i "$R/fastga.impg" --subset-sequence-list "$D/panel.contigs.txt")
SYN=(-a "$K/yeast12-cer.k63.syng" --syng-max-chain-gap 30000 --sequence-files "$PFA")
run() { # name bed out extra...
  local n=$1 b=$2 o=$3; shift 3
  timed "$R/steps.tsv" "$n" taskset -c "$C" "$BIN" refine -b "$b" "${COMMON[@]}" --support-output "$o.support.bed" "$@" > "$o.refine.tsv" 2> "$o.refine.log"
  [ "$(grep -vc '^#' "$o.refine.tsv")" = "$(wc -l < "$b")" ] || { log "$n: refine wrote $(grep -vc '^#' "$o.refine.tsv") rows for $(wc -l < "$b") regions"; exit 1; }
}
for set in complex all; do
  run "$set.paf" "$D/$set.pre.bed" "$R/$set.paf" "${PAF[@]}" -d 200000
  run "$set.syng" "$D/$set.pre.bed" "$R/$set.syng" "${SYN[@]}" -d 200000
  run "$set.syng_nomerge" "$D/$set.pre.bed" "$R/$set.syng_nomerge" "${SYN[@]}" --no-merge
  python3 -I "$S/refine_cause.py" windows "$D/$set.pre.bed" "$R/$set.paf.refine.tsv" "$R/$set.syng.refine.tsv" > "$R/$set.cause.bed" 2> "$R/$set.cause.log"
  log "$set: $(tail -1 "$R/$set.cause.log")"
  if [ -s "$R/$set.cause.bed" ]; then
    run "$set.cause.paf" "$R/$set.cause.bed" "$R/$set.cause.paf" "${PAF[@]}" -d 200000 --max-extension 0
    run "$set.cause.syng" "$R/$set.cause.bed" "$R/$set.cause.syng" "${SYN[@]}" -d 200000 --max-extension 0
    run "$set.cause.syng_gap1k" "$R/$set.cause.bed" "$R/$set.cause.syng_gap1k" "${SYN[@]/30000/1000}" -d 200000 --max-extension 0
    run "$set.cause.syng_nomerge" "$R/$set.cause.bed" "$R/$set.cause.syng_nomerge" "${SYN[@]}" --no-merge --max-extension 0
    grep -P '\|whole$' "$R/$set.cause.bed" > "$R/$set.cause.whole.bed"
    timed "$R/steps.tsv" "$set.cause.query" taskset -c "$C" "$BIN" query "${PAF[@]}" -b "$R/$set.cause.whole.bed" -d 0 -o bedpe -t "$N" > "$R/$set.cause.paf.bedpe" 2> "$R/$set.cause.query.log"
  fi
  python3 -I "$S/refine_cause.py" cause "$D/$set.pre.bed" "$R/$set.paf.refine.tsv" "$R/$set.syng.refine.tsv" "$R/$set.syng_nomerge.refine.tsv" "$R/$set" > "$R/$set.compare.tsv" 2> "$R/$set.compare.log"
  log "$set: $(cat "$R/$set.compare.log")"
done
log "end refine compare"
