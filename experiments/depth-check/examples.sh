#!/usr/bin/env bash
# Small cases in which impg depth and its documentation differ, with PAF files of three records between sequences of 300 bases.
# merge: C covers the first half of A and D the second half, so every base has 3 samples, but the merged row says 4 (--help: "the merged interval has the max depth and the union of samples").
# twohap: A, B#1 and B#2 are the same sequence. A row holds one haplotype per sample, so B#2 becomes a row of its own with depth 1, although two samples have it.
# first1, first2: B has two alignments to A 160 to 250, one to a copy that the first row reports and one to a free copy. impg takes the one that starts first on the anchor, whatever its length,
#       and only then looks whether its bases are reported. first1: the reported copy starts first (A 150 to 250) and the free one is longer (A 160 to 300). impg drops B from the row,
#       so A 160 to 250 and B 160 to 250 have depth 1, although they are aligned to each other. first2: the free copy starts first and is the shorter one. impg keeps B, depth 2.
# unaligned: E has no alignment. With --fai-list impg writes its row (500 bp, depth 1) without the name of the sequence, because the samples of the table come from the alignments.
# Usage: examples.sh IMPG OUT_DIR > examples.txt
set -euxo pipefail
I=$1; mkdir -p "$2"; cd "$2"; rm -f ./*.impg
rec() { printf '%s\t%d\t%d\t%d\t%s\t%s\t%d\t%d\t%d\t%d\t%d\t60\tcg:Z:%d=\n' "$1" 300 "$2" "$3" "$4" "$5" 300 "$6" "$7" $(($3 - $2)) $(($3 - $2)) $(($3 - $2)); }
{ rec B#0#c 0 300 + A#0#c 0 300; rec C#0#c 0 150 + A#0#c 0 150; rec D#0#c 0 150 + A#0#c 150 300; } > merge.paf
{ rec B#1#c 0 300 + A#0#c 0 300; rec B#2#c 0 300 + A#0#c 0 300; rec B#1#c 0 300 + B#2#c 0 300; } > twohap.paf
{ rec B#0#c 0 100 + A#0#c 0 100; rec B#0#c 0 100 + A#0#c 150 250; rec B#0#c 160 300 + A#0#c 160 300; } > first1.paf
{ rec B#0#c 0 150 + A#0#c 0 150; rec B#0#c 200 300 + A#0#c 150 250; rec B#0#c 0 140 + A#0#c 160 300; } > first2.paf
printf 'A#0#c\t300\nB#0#c\t300\nE#0#c\t500\n' > unaligned.fa.fai; echo unaligned.fa.fai > fai.list
run() { local p=$1; shift; echo "impg depth -a $p.paf --ref A $*"; "$I" depth -a "$p.paf" -i "$p.impg" --ref A "$@"; echo; }
"$I" --version; head -1 "$(dirname "$I")/BUILD.txt"; echo
run merge --merge-tolerance 0.05; run merge --merge-tolerance 0; run twohap --merge-tolerance 0; run first1 --merge-tolerance 0; run first2 --merge-tolerance 0
run first1 --merge-tolerance 0 --fai-list fai.list
# the order of the records does not matter
for p in first1 first2; do tac $p.paf > r$p.paf; cmp <(run $p --merge-tolerance 0 | tail -n +2) <(run r$p --merge-tolerance 0 | tail -n +2); done
