#!/usr/bin/env bash
# 45-variants-score.sh score on tux06 instead of lambda01 (lambda01 cores busy with erikg's jobs, 2026-12-18 17:10 CET, load 250).
# Mirror: lambda01 W subset (COSIGT region FASTAs and BEDPEs, fair-run call files, regions.txt) in /moosefs genotype-human-score-mirror,
# local inputs of the tux runs, and the tux variant outputs on /moosefs. Singularity 2.6 on tux cannot run SIF images, so we unpacked
# the COSIGT edlib container (/opt/compute_qv) and bwa container (/opt/samtools-1.23.1/samtools) with unsquashfs at the SIF squashfs
# offset 36864, copied the two binaries (only libc, libstdc++, zlib, bz2, lzma, ncurses) to S/cbin/compute_qv and S/bin/samtools.bin,
# and run them in the Ubuntu 24.04 sandbox of the tux runs through wrappers named apptainer and samtools. 07-score.py reads W from SCORE_W.
# Usage (on tux06): 48-score-tux.sh
set -euxo pipefail
S=/scratch/guarracino/tmp/impg-paper/score-tux; W=$S/W; M=/moosefs/guarracino/impg-paper/genotype-human-score-mirror
T=/moosefs/guarracino/impg-paper/genotype-human-fair-tux/fair; L=/scratch/guarracino/tmp/impg-paper/fair-tux
mkdir -p $W/fair/score/tmp $W/cosigt-run/results $S/bin
rsync -a $M/cosigt-run/results/ $W/cosigt-run/results/; rsync -a $M/fair/ $M/cosigt-mode $W/fair/ && mv -T $W/fair/cosigt-mode $W/cosigt-mode
ln -sfn $L/in/cosigt-run/results/minimap2 $W/cosigt-run/results/minimap2; ln -sfn $L/in/partitions $W/partitions
for t in impgwk impgwp impgwb impgfn impgf22 impgfk impgff4 impgfm1k impgfm5k impgfmk; do ln -sfn $T/$t $W/fair/$t; done
ln -sfn $T/impgw $W/fair/impgw.tux; ln -sfn $T/impg $W/fair/impg.tux
U=$L/ubuntu2404; [ -x $S/cbin/compute_qv ] && [ -x $S/bin/samtools.bin ]
printf '#!/bin/bash\nexec singularity -s exec -B /scratch %s %s/bin/samtools.bin "$@"\n' $U $S > $S/bin/samtools
printf '#!/bin/bash\n# apptainer exec -B DIR IMAGE CMD...: CMD in the Ubuntu sandbox with compute_qv on PATH, /scratch bound (DIR and every input are under /scratch)\n[ "$1 $2" = "exec -B" ] || { echo "apptainer wrapper: unexpected $*" >&2; exit 2; }\nexec singularity -s exec -B /scratch %s env PATH=%s/cbin:/usr/bin:/bin "${@:5}"\n' $U $S > $S/bin/apptainer
chmod +x $S/bin/samtools $S/bin/apptainer; export PATH=$S/bin:$PATH
samtools --version | head -1; apptainer exec -B $W x bash -c 'command -v compute_qv'
cd $W; X=$(grep -m1 '^X=' $L/scripts/45-variants-score.sh | cut -d'"' -f2)
SCORE_W=$W FULL=1 FAIR=1 FAIR_EXTRA="$X" FULL_SAMPLES="HG00438 HG00621 HG00673 HG00733 HG00735" taskset -c 0-15 python3 -I $L/scripts/07-score.py $W/fair/score/fastga.score.tsv 16 2> $W/fair/score/fastga.score.log
tail -1 $W/fair/score/fastga.score.log
