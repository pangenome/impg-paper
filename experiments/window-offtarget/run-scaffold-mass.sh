#!/usr/bin/env bash
# SYNG queries of yeast11 at --syng-min-scaffold-mass 0, 5000, 10000 (impg branch feat/syng-min-scaffold-mass 6b3c7e9, from main 9d150ec) on lambda01, cores 64-127.
# Queries (windows.tsv row index = output file name, as in rerun-9d150ec.sh): the 129 S288C#0 100 kb tiles (fraction 0, -d 0, no -x, -t 1, as rerun-9d150ec.sh) and 100 random S288C#0 windows of 2 kb and 100 of 5 kb (seed 1, no N).
# Reference: FastGA PAF of yeast11 projected with impg 9f45c01 (-d 0), as run_paf.sh; the PAF copy is checked by re-projecting the 129 tiles.
# Usage: run-scaffold-mass.sh   (writes W=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/window-offtarget-scaffold-mass)
set -euxo pipefail
B=/mnt/nvme3n1/guarracino/impg-paper/yeast235
OLD=$B/ci-tmp/window-offtarget
R=$B/ci-tmp/window-offtarget-9d150ec
W=$B/ci-tmp/window-offtarget-scaffold-mass
IMPG=$B/impg-scaffold-mass/target/release/impg
IMPGFG=$B/impg-9f45c01/target/release/impg
FA=$R/data/yeast11.fa
SYNG=$R/data/yeast11.syng
PAF=$B/ci-tmp/spancheck/input/fastga.paf
TS="taskset -c 64-127"
log() { echo "[$(date '+%F %T %Z')] $*"; }
mkdir -p $W/tmp $W/fastga
export TMPDIR=$W/tmp
test "$(git -C $B/impg-scaffold-mass rev-parse HEAD)" = 6b3c7e9d8c0958a367902c10e856bd0330566ad9
log "impg $(git -C $B/impg-scaffold-mass rev-parse HEAD), status lines $(git -C $B/impg-scaffold-mass status --short | wc -l); FastGA projection impg $($IMPGFG --version)"
echo "f5d35c9614c766119965107834fab5412a0dd17ccdd596da3b719abd11f2e619  $PAF" | sha256sum -c
log "PAF $PAF: $(wc -l < $PAF) records (36,917 expected, yeast11 FastGA of 2026-12-06)"

log "start windows"
cp $OLD/windows.tsv $W/windows.tsv
python3 - $FA $W/windows.tsv <<'EOF'
import sys, random
fa, out = sys.argv[1:3]
seqs, name = {}, None
for l in open(fa):
    if l[0] == ">": name = l[1:].split()[0]; seqs[name] = [] if name.startswith("S288C#0#") else None
    elif seqs[name] is not None: seqs[name].append(l.strip())
seqs = {k: "".join(v) for k, v in seqs.items() if v is not None}
rng = random.Random(1); names = sorted(seqs); tot = sum(map(len, seqs.values()))
with open(out, "a") as o:
    for size in (2000, 5000):
        n = drop = 0
        while n < 100:
            x = rng.randrange(tot)
            for c in names:
                if x < len(seqs[c]): break
                x -= len(seqs[c])
            if x + size > len(seqs[c]) or "N" in seqs[c][x:x + size].upper(): drop += 1; continue
            o.write(f"{c}:{x}-{x+size}\t{c}\t{x}\t{x+size}\tw{size}\n"); n += 1
        print(f"windows of {size} bp: 100 kept, {drop} draws dropped (contig end or N)", file=sys.stderr)
EOF
awk -F'\t' '$5!="whole"{print NR-1"\t"$1}' $W/windows.tsv > $W/queries.tsv
awk -F'\t' '$5=="tile"{print NR-1}' $W/windows.tsv > $W/tiles.ids
cmp <(cut -f1 $W/tiles.ids) <(cut -f1 $R/tiles.tsv)
log "windows: $(cut -f5 $W/windows.tsv | sort | uniq -c | tr '\n' ' ')"

log "start FastGA projection"
$TS $IMPGFG index -a $PAF -i $W/fastga/aln.impg -t 8 2> $W/fastga/index.err
$TS xargs -P 32 -L 1 bash -c "$IMPGFG query -a $PAF -i $W/fastga/aln.impg -r \"\$1\" -o bed -d 0 --sequence-files $FA -t 1 > $W/fastga/\$0.bed 2> $W/fastga/\$0.err" < $W/queries.tsv
for i in $(cat $W/tiles.ids); do cmp $W/fastga/$i.bed $OLD/out/fastga/$i.bed; done
log "end FastGA projection: $(cat $W/fastga/*.bed | wc -l) rows; 129 tile outputs identical to $OLD/out/fastga"

for m in 0 5000 10000; do
  mkdir -p $W/syng$m
  log "start syng --syng-min-scaffold-mass $m"
  t0=$(date +%s.%N)
  $TS xargs -P 32 -L 1 bash -c "/usr/bin/time -v $IMPG query -a $SYNG -r \"\$1\" -o bed -d 0 --sequence-files $FA -t 1 --syng-seed-drop-top-fraction 0 --syng-min-scaffold-mass $m > $W/syng$m/\$0.bed 2> $W/syng$m/\$0.err" < $W/queries.tsv
  log "end syng $m: batch wall $(echo "$(date +%s.%N) - $t0" | bc) s, $(cat $W/syng$m/*.bed | wc -l) rows, non-zero exits $(grep -L 'Exit status: 0' $W/syng$m/*.err | wc -l)"
done
for i in $(cat $W/tiles.ids); do cmp $W/syng0/$i.bed $R/out/syng/$i.bed; done
log "floor 0: 129 tile outputs identical to impg 9d150ec ($R/out/syng)"
touch $W/run.done
