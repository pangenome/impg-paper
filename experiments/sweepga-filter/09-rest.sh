#!/usr/bin/env bash
# After 03-runs.sh: sweepga CLI filter grid, projections and classes of the wfmash and CLI settings, record fates of wfmash,
# overlap of syng Ty/LTR rows with the aligners, minimap2 check of syng-only rows, summary table. Writes $W/rest.done.
set -euxo pipefail
W=/tmp/impg-paper/sweepga-filter
MM2=/gnu/store/7xpn4bkg6jknk3mzdk0alkrxz5i40j8c-minimap2-2.24/bin/minimap2
log() { echo "[$(TZ=MST7 date '+%F %T MST')] $*"; }
rm -f $W/rest.done
test -f $W/runs.done
$W/scripts/07-cli-runs.sh
mapfile -t L < <(ls $W/align | grep -E '^(wfmash|cli)\.')
PAR=16 $W/scripts/08-project-all.sh "${L[@]}"
log "check: CLI filter = impg align filter (sorted PAF records, columns 1-12)"
for p in "fastga.default cli.fastga.default" "fastga.id_0.9 cli.fastga.id_0.9" "wfmash.default cli.wfmash.default"; do
  set -- $p
  a=$(cut -f1-12 $W/align/$1/aln/alignments.paf | LC_ALL=C sort | md5sum | cut -c1-32); b=$(cut -f1-12 $W/align/$2/aln/alignments.paf | LC_ALL=C sort | md5sum | cut -c1-32)
  log "$1 $a vs $2 $b: $([ "$a" = "$b" ] && echo identical || echo DIFFERENT)"
done
mkdir -p $W/records $W/overlap
python3 -I $W/scripts/records.py $W/align/fastga.nofilter/aln/alignments.paf $W/align/fastga.sj_0/aln/alignments.paf $W/align/fastga.default/aln/alignments.paf $W/annot/yeast11_repeats.bed fastga $W/records/fastga
python3 -I $W/scripts/records.py $W/align/wfmash.nofilter/aln/alignments.paf $W/align/cli.wfmash.sj_0/aln/alignments.paf $W/align/wfmash.default/aln/alignments.paf $W/annot/yeast11_repeats.bed wfmash $W/records/wfmash
python3 -I $W/scripts/records.py $W/align/fastga.f1000.nofilter/aln/alignments.paf $W/align/cli.fastga.f1000.sj_0/aln/alignments.paf $W/align/fastga.f1000/aln/alignments.paf $W/annot/yeast11_repeats.bed fastga_f1000 $W/records/fastga_f1000
python3 -I $W/scripts/records.py $W/align/wfmash.l5k.n5.nofilter/aln/alignments.paf $W/align/cli.wfmash.l5k.n5.sj_0/aln/alignments.paf $W/align/cli.wfmash.l5k.n5.default/aln/alignments.paf $W/annot/yeast11_repeats.bed wfmash_l5k_n5 $W/records/wfmash_l5k_n5
for s in syng.drop0 syng.drop0.gap3000 syng.default; do
  python3 -I $W/scripts/overlap.py $W/class/$s.tsv $W/overlap/$s FastGA_nofilter=$W/class/fastga.nofilter.tsv wfmash_nofilter=$W/class/wfmash.nofilter.tsv \
    | tee $W/overlap/$s.unfiltered.txt
  python3 -I $W/scripts/overlap.py $W/class/$s.tsv $W/overlap/$s.all FastGA_default=$W/class/fastga.default.tsv FastGA_nofilter=$W/class/fastga.nofilter.tsv \
    FastGA_f50_nofilter=$W/class/fastga.f50.nofilter.tsv FastGA_f200_nofilter=$W/class/fastga.f200.nofilter.tsv FastGA_f1000_nofilter=$W/class/fastga.f1000.nofilter.tsv \
    FastGA_f1000=$W/class/fastga.f1000.tsv wfmash_default=$W/class/wfmash.default.tsv wfmash_nofilter=$W/class/wfmash.nofilter.tsv \
    wfmash_n5_nofilter=$W/class/wfmash.n5.nofilter.tsv wfmash_l5k_n5_nofilter=$W/class/wfmash.l5k.n5.nofilter.tsv | tee $W/overlap/$s.all.txt
done
python3 -I $W/scripts/mm2check.py $W/overlap/syng.drop0.rows.tsv $W/input/yeast11.fa $MM2 $W/overlap/syng.drop0.syng_only.mm2.tsv
python3 -I $W/scripts/mm2check.py $W/overlap/syng.drop0.all.rows.tsv $W/input/yeast11.fa $MM2 $W/overlap/syng.drop0.all.syng_only.mm2.tsv
mapfile -t A < <(ls $W/class | grep -v 9f45c01 | sed 's/\.tsv$//' | sort -V)
python3 -I $W/scripts/summarize.py $W $W/summary.tsv "${A[@]}"
touch $W/rest.done
log done
