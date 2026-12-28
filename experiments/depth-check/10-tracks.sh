#!/usr/bin/env bash
# The tracks of Fig. 5a against our count of the same alignments, the other strains (without S288C itself) at the Ty2 element of its caption for every set of alignments (S.ext: by extents),
# and the strains whose homolog of the element lies on the same chromosome or only on another one (ty2.py).
# Input in fig5/: species_depth.*.1kb.tsv and ty2.bed of experiments/figures/data/sub48.
# Usage: sbatch -p allnodes -w octopus02 -c 12 --mem 40G --wrap "bash 10-tracks.sh"   (after 04-masks.sh)
set -euxo pipefail
export TZ=CET-1
W=/moosefs/guarracino/tmp/impg-paper/depth-check; IN=/moosefs/guarracino/tmp/impg-paper/night-recheck/input; S=/scratch/guarracino/tmp/impg-paper/depth-check
trap 'touch "$W/10.failed"' ERR
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
log "start"; rm -f $S/masks/hap.mask; split -n r/12 --filter="$W/bin/mask $S/sub48.fa.fai $S/sub48.fa $S/masks/hap.mask hap" $IN/sub48.paf; log "mask done"
/moosefs/guarracino/tools/env-numpy/bin/python3 -I $W/scripts/tracks.py $IN/sub48.fa.fai $S/masks/hap.mask /moosefs/guarracino/tmp/impg-paper/sub48-y3/input/sub48.species.tsv $W/fig5/*.tsv > $W/out/tracks.tsv
rm $S/masks/hap.mask; log "tracks done"
/moosefs/guarracino/tools/env-numpy/bin/python3 -I - $IN/sub48.fa.fai $S/masks $W/fig5/ty2.bed ext col raw.ext raw only1to1.ext only1to1 onlyscaffold.ext onlyscaffold asm20.ext asm20 sens.ext sens all.asm20.ext all.asm20 all.sens.ext all.sens k31 k101 > $W/out/ty2.tsv <<'PY'
import sys
import numpy as np
off, total = {}, 0
for l in open(sys.argv[1]): n, k = l.split("\t")[:2]; off[n] = total; total += int(k)
samples = sorted({n.split("#")[0] for n in off}); n, a, b = open(sys.argv[3]).readline().split("\t")[:3]; own = np.uint64(1 << samples.index(n.split("#")[0]))
print("region", "alignments", "bp", "least_other_strains", "median", "most_other_strains", sep="\t")
for s in sys.argv[4:]: c = np.bitwise_count(np.asarray(np.memmap(f"{sys.argv[2]}/{s}.mask", np.uint64, "r")[off[n] + int(a):off[n] + int(b)]) & ~own); print(f"{n}:{a}-{b}", s, len(c), c.min(), int(np.median(c)), c.max(), sep="\t")
PY
{ printf 'alignments\tother_strains_with_half_of_the_element\ton_the_same_chromosome\tonly_on_other_chromosomes\tstrains_on_the_same_chromosome\n'
  for x in paper=$IN/sub48.paf before_the_filter=$W/fastga.unfiltered.paf only1to1=$W/fastga.only1to1.paf onlyscaffold=$W/fastga.onlyscaffold.paf asm20=$S/asm20 sens=$S/sens all.asm20=$S/all.asm20 all.sens=$S/all.sens; do
    find "${x#*=}" -name '*.paf' -exec grep -hF 'S288C#0#chrVI' {} + | /moosefs/guarracino/tools/env-numpy/bin/python3 -I $W/scripts/ty2.py $W/fig5/ty2.bed "${x%%=*}"; done; } > $W/out/ty2.where.tsv
log "end"; touch "$W/10.done"
