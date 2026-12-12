#!/usr/bin/env bash
# Re-run the yeast235 steps on yeast12 with the new impg FastGA default (haplotype seeds -H -f2, 1:1), under the label
# yeast12nd (or $LABEL), so the old yeast12 outputs stay for the comparison. Usage: [LABEL=...] 12-rerun-yeast12.sh SHA STEP...   (on lambda01)
# STEP: build | align (02, FastGA paf, 1aln, tpa) | index (03) | 05 | 06 | 07 | 08 | eval (08 step 5 only: truth alignment with
# the new impg; index and score with the old impg d98a430 on the old calls, so only the truth alignment changes).
# The yeast235 scripts run from a copy ($S/scripts-SHA7, from lambda01:$ROOT/scripts, the copy that made the old outputs)
# whose config.sh points IMPG at $S/impg-SHA7, built with ci-tmp/env.sh. Inputs, SYNG index and wfmash alignments of
# yeast12nd are links to the yeast12 ones (the default changes none of them). Every output dir gets impg_commit.SHA7.txt.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
SHA=$1; shift; S7=${SHA:0:7}; S=$W/rerun12; L=${LABEL:-yeast12nd}; O=yeast12
SC=$S/scripts-$S7; I=$S/impg-$S7; OLDIMPG=$ROOT/impg-d98a430/target/release/impg
mkdir -p "$S"
stamp() { mkdir -p "$1"; echo "impg $SHA ($I/target/release/impg), step $2, $(date -Is)" >> "$1/impg_commit.$S7.txt"; }
for step in "$@"; do
  log "start step $step, impg $SHA"
  case $step in
    build)
      [ -d "$I" ] || git clone -q https://github.com/pangenome/impg.git "$I"
      git -C "$I" fetch -q origin; git -C "$I" checkout -q --detach "$SHA"; git -C "$I" submodule update -q --init --recursive
      (source "$ROOT/ci-tmp/env.sh"; cd "$I" && numactl --physcpubind=32-63 cargo build --release -j 32 > "$S/build-$S7.log" 2>&1)
      rm -rf "$SC"; cp -r "$ROOT/scripts" "$SC"
      sed -i "s|^IMPG_COMMIT=.*|IMPG_COMMIT=$SHA|; s|^IMPG_DIR=.*|IMPG_DIR=$I|" "$SC/config.sh"
      grep -n '^IMPG_COMMIT=\|^IMPG_DIR=' "$SC/config.sh" >&2
      # every row timed() writes (steps.tsv, scripts.tsv) gets the impg commit as an 8th column, so 15-figures.sh can check one commit
      python3 -I - "$SC/config.sh" <<'PY'
import sys
p = sys.argv[1]; s = open(p).read()
a = """printf '%s\\t%s\\t%s\\t%s\\n' "$name" "$rc" "$(tail -1 "$tf")" "$(date -Is)" >> "$tab\""""
b = """printf '%s\\t%s\\t%s\\t%s\\t%s\\n' "$name" "$rc" "$(tail -1 "$tf")" "$(date -Is)" "$IMPG_COMMIT" >> "$tab\""""
if s.count(a) != 1: sys.exit(f'{p}: timed() printf line found {s.count(a)} times, expected 1')
open(p, 'w').write(s.replace(a, b))
PY
      grep -n 'IMPG_COMMIT" >> "$tab"' "$SC/config.sh" >&2
      log "built $("$I/target/release/impg" --version) at $(git -C "$I" rev-parse HEAD)"
      # yeast12nd links (additive, nothing of yeast12 is replaced)
      for f in .fa .fa.fai .species.tsv .contigs.txt .haplotypes.txt -cer.fa -cer.fa.fai -cer.species.tsv -cer.contigs.txt -cer.haplotypes.txt; do
        [ -e "$ROOT/input/$L$f" ] || ln -s "$O$f" "$ROOT/input/$L$f"
      done
      mkdir -p "$ROOT/syng/$L-cer" "$ROOT/align/$L"
      for f in "$ROOT/syng/$O-cer/$O-cer.syng".*; do b=$(basename "$f"); [ -e "$ROOT/syng/$L-cer/${b/$O-cer/$L-cer}" ] || ln -s "$f" "$ROOT/syng/$L-cer/${b/$O-cer/$L-cer}"; done
      [ -e "$ROOT/syng/$L-cer/prof" ] || ln -s "$ROOT/syng/$O-cer/prof" "$ROOT/syng/$L-cer/prof"
      [ -e "$ROOT/align/$L/wfmash" ] || ln -s "$ROOT/align/$O/wfmash" "$ROOT/align/$L/wfmash"
      ls -l "$ROOT/input/$L"* "$ROOT/syng/$L-cer" "$ROOT/align/$L" >&2 ;;
    align)
      for fmt in paf 1aln tpa; do "$SC/02-align.sh" "$ROOT/input/$L.fa" $L fastga none $fmt; stamp "$ROOT/align/$L/fastga/none/$fmt" align; done ;;
    index)
      "$SC/03-index.sh" $L; stamp "$ROOT/analysis/$L" index ;;
    05|06|07|08)
      s=$(basename "$SC"/$step-*.sh .sh)
      (source "$SC/config.sh"; timed "$ROOT/analysis/$L/scripts.tsv" "$s.$S7" "$SC/$s.sh" $L) && rc=0 || rc=$?
      stamp "$ROOT/analysis/$L" "$s exit $rc"; log "$s exit $rc"; [ $rc = 0 ] ;;
    eval)
      GO=$ROOT/analysis/$O/genotype; GT=$ROOT/analysis/$L/genotype; mkdir -p "$GT/eval"; T=$ROOT/analysis/$L/steps.tsv
      for f in eval.fa eval.fa.fai panel.haplotypes.txt; do ln -sf "$GO/$f" "$GT/$f"; done
      for f in "$GO"/*.mosaic.tsv "$GO"/*.readstats.tsv; do ln -sf "$f" "$GT/$(basename "$f")"; done
      (source "$SC/config.sh"
       rm -rf "$GT/eval"; mkdir -p "$GT/eval"
       timed "$T" genotype.eval.align "$IMPG" align --sequence-files "$GT/eval.fa" --format paf --aligner fastga --sparsify none -o "$GT/eval/aln" --temp-dir "$ROOT/tmp" -t "$THREADS" > "$GT/eval/align.log" 2>&1
       timed "$T" genotype.eval.index "$OLDIMPG" index -a "$GT/eval/aln/alignments.paf" -i "$GT/eval/eval.impg" -t "$THREADS" > "$GT/eval/index.log" 2>&1
       args=$(for m in "$GO"/*.mosaic.tsv; do s=$(basename "$m" .mosaic.tsv); t="$HELDOUT#1,$HELDOUT#2"; [ "${s%%.*}" = sra ] && t="$SRA_STRAIN#1,$SRA_STRAIN#2"; printf '%s=%s=%s ' "$s" "$GT/$s.mosaic.tsv" "$t"; done)
       timed "$T" genotype.score python3 -I "$SC/genotype_score.py" "$OLDIMPG" "$GT/eval/aln/alignments.paf" "$GT/eval/eval.impg" "$GT/eval.fa" \
         "$GT/panel.haplotypes.txt" "$GT/score" "$args" > "$GT/score.log" 2>&1)
      stamp "$GT" "eval (align new impg; index and score impg d98a430)"; cat "$GT/score/summary.tsv" >&2 ;;
    *) log "unknown step $step"; exit 1 ;;
  esac
  log "end step $step"
done
