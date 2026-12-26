#!/usr/bin/env bash
# SYNG calls of a test with the HGSVC panel again on lambda01, with another impg binary (IMPG) or other options of impg genotype-infer: same reads, index and options as the first run (impg 9d150ec).
# Usage: TEST=cmrg-new|cmrg-hgsvc|sv-hgsvc 110-syng-options.sh OUT_DIR JOBS "CHR..." [OPTION of genotype-infer...]
# Calls in OUT_DIR/all/run/syng/CHR/PERSON.default.calls.tsv, then 103-score-run.sh with SVO=OUT_DIR (cmrg-new, cmrg-hgsvc and sv-hgsvc share the panel, so the index is the one of cmrg-new)
set -euxo pipefail; export RATIOS
export O=$1 T=4; J=$2; CH=$3; shift 3; export OPT="$*" M=/moosefs/guarracino/impg-paper; export A0=$M/genotype-human-new/cmrg-new/graphs/syng BED=""
case ${TEST:=cmrg-new} in cmrg-new) R=$M/genotype-human-new/cmrg-new; L=$R/out/all;; cmrg-hgsvc) R=$M/genotype-human-cross/cmrg-hgsvc; L=$R/out/tux07;; sv-hgsvc) R=$M/genotype-human-sv; L=$R/out/tux07; BED=$M/genotype-human-new/scripts/resources/svs/svs_refined.hgsvcv3.bed;; *) echo "unknown TEST $TEST" >&2; exit 1;; esac
export R L=$L/run/syng LD_LIBRARY_PATH=$M/genotype-human-holdout/lib I=${IMPG:-$M/genotype-human-rerun464/impg/impg}
one() { set -euo pipefail; c=$1; s=$2; d=$O/all/run/syng/$c; A=$A0/$c/panel; t=$(mktemp -d "$O/tmp.XXXXXX"); mkdir -p "$d"
  { echo "[$(date '+%F %T %Z')] $c $s start, options: $OPT"; b=$A0/$c/targets.bed; [ -z "$BED" ] || b=$O/targets.$c.bed
    sed "s|.*/|$R/recruit/$s/|" "$L/$c/$s.reads.list" | xargs zcat | awk '/^>/ {h = $0; next} {k = h "\t" $0; if (!(k in seen)) {seen[k] = 1; print h; print $0}}' > "$t/r.fa"
    for o in pack gaf; do "$I" map -a "$A" -q "$t/r.fa" -o $o -O "$t/r.$o" -t $T; done
    for r in $RATIOS; do e=$O/$r/all/run/syng/$c; mkdir -p "$e"; echo "[$(date '+%F %T %Z')] ratio $r"
      "$I" genotype-infer -a "$A" -p "$t/r.pack" --gaf "$t/r.gaf" --target-bed "$b" --ploidy 2 --stitch none --max-outside-ratio $r --sequence-files "$M/genotype-human-sv/partitions/$c.fa.gz" "$M/genotype-human-cross/cmrg-hgsvc/cosigt-run/results/minimap2/$c/$c.fasta.gz" -t $T -O "$t/o.tsv" 2> >(tee "$e/$s.infer.log" >&2)
      mv "$t/o.tsv" "$e/$s.default.calls.tsv"; done; echo "[$(date '+%F %T %Z')] $c $s end"; } > "$d/$s.infer.log" 2>&1
  rm "$t/r.fa" "$t/r.pack" "$t/r.gaf"; rmdir "$t"; }
export -f one; mkdir -p "$O"; echo "[$(date '+%F %T %Z')] start: $TEST, $I ($(md5sum < "$I" | cut -c1-8)), options '$OPT', $J at a time, $T threads each, chromosomes $CH" >> "$O/run.log"
[ -z "$BED" ] || for c in $CH; do awk -v c="$c" -v OFS='\t' '$1 == c {print "grch38#1#" $1, $2, $3, $1 "_" $2 "_" $3}' "$BED" > "$O/targets.$c.bed"; done
for c in $CH; do for f in "$L/$c"/*.reads.list; do echo "$c $(basename "$f" .reads.list)"; done; done > "$O/jobs.txt"
xargs -a "$O/jobs.txt" -P "$J" -n 2 taskset -c 64-127,192-255 nice -n 10 bash -c 'one "$@"' _
n=$(find "$O/${RATIOS%% *}/all" -name '*.default.calls.tsv' | wc -l); echo "[$(date '+%F %T %Z')] end: $n calls files of $(wc -l < "$O/jobs.txt")" >> "$O/run.log"; [ "$n" -eq "$(wc -l < "$O/jobs.txt")" ]
