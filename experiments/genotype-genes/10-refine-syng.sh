#!/usr/bin/env bash
# impg refine on the SYNG index (impg main >= 58263f5, #410) with COSIGT's settings, the same pre-refine regions as
# 02-regions.sh, compared region by region with the refine on the yeast12 FastGA PAF. The SYNG index is the k=63 index
# the genotyping uses; --syng-max-chain-gap 30000 as every SYNG query of the paper. A second SYNG run with --no-merge
# checks support counted through paralog chains merged with the ortholog (experiments/refine-syng).
# Usage: 10-refine-syng.sh IMPG_BINARY CORES   (lambda01)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
BIN=$1; D=$W/regions; R=$W/refine-syng; mkdir -p "$R"
N=$(taskset -c "$2" nproc)
log "start SYNG refine: $BIN ($("$BIN" --version)), index $K/yeast12-cer.k63.syng"
for set in all complex; do
  for m in merge nomerge; do
    x=(-d 200000); [ "$m" = nomerge ] && x=(--no-merge)
    timed "$R/steps.tsv" "$set.$m" taskset -c "$2" "$BIN" refine -a "$K/yeast12-cer.k63.syng" -b "$D/$set.pre.bed" "${x[@]}" --span-bp 1000 --pansn-mode haplotype \
      --extension-step 10000 --syng-max-chain-gap 30000 --sequence-files "$PFA" --support-output "$R/$set.$m.support.bed" -t "$N" > "$R/$set.$m.refine.tsv" 2> "$R/$set.$m.refine.log"
    [ "$(grep -vc '^#' "$R/$set.$m.refine.tsv")" = "$(wc -l < "$D/$set.pre.bed")" ] || { log "$set $m: row count differs from the regions"; exit 1; }
  done
  python3 -I - "$D/$set.refine.tsv" "$R/$set.merge.refine.tsv" "$R/$set.nomerge.refine.tsv" > "$R/$set.compare.tsv" 2> "$R/$set.compare.log" <<'PY'
import sys
def rd(p): return {f[3]: f for f in (l.rstrip('\n').split('\t') for l in open(p) if not l.startswith('#'))}
paf, syn, nom = map(rd, sys.argv[1:4])
assert set(paf) == set(syn) == set(nom)
print('label\tpaf_refined\tpaf_support_before\tpaf_support_after\tsyng_refined\tsyng_support_before\tsyng_support_after\tsyng_nomerge_refined\tsyng_nomerge_support_after\tsame_interval')
n = same = 0
for k in sorted(paf):
    p, s, q = paf[k], syn[k], nom[k]; eq = p[:3] == s[:3]; n += 1; same += eq
    print(f'{k}\t{p[0]}:{p[1]}-{p[2]}\t{p[4]}\t{p[5]}\t{s[0]}:{s[1]}-{s[2]}\t{s[4]}\t{s[5]}\t{q[0]}:{q[1]}-{q[2]}\t{q[5]}\t{int(eq)}')
d_after = sum(1 for k in paf if paf[k][5] != syn[k][5]); d_nom = sum(1 for k in paf if syn[k][:3] != nom[k][:3])
print(f'{n} regions: same refined interval {same}, different {n - same}; support after refine differs in {d_after}; SYNG merge vs no-merge interval differs in {d_nom}', file=sys.stderr)
PY
  log "$set: $(cat "$R/$set.compare.log")"
done
log "end SYNG refine"
