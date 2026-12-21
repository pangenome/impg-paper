#!/usr/bin/env bash
# Known-answer test of the experiment's truth: minimap2 asm20 of S288C#0 onto SIM#0, then the experiment's own 03-truth.py
# (unchanged; it asserts 47 haplotypes, so the truth directory holds SIM#0 plus 46 links to the real alignments).
set -euxo pipefail
source "$(dirname "$0")/config.sh"
D=$(dirname "$(readlink -f "$0")")
log "start sim"
python3 -I $D/r01-sim.py $W/hap/S288C#0.fa $R/sim
mkdir -p $R/sim/truthdir
taskset -c $CORES $MM2 -x asm20 -c -t 8 $R/sim/SIM.fa $W/hap/S288C#0.fa > $R/sim/truthdir/SIM#0.paf 2> $R/sim/mm2.log
for p in $(ls $W/truth/*.paf | head -46); do ln -sf $p $R/sim/truthdir/; done
cut -f1-4 $R/sim/windows.tsv > $R/sim/windows4.tsv
python3 -I $W/scripts/03-truth.py $R/sim/windows4.tsv $R/sim/truthdir $R/sim/truth.tsv 2> $R/sim/truth.log
awk -F'\t' 'NR==FNR {e[$1]=$5"\t"$6; next} FNR==1 || $2=="SIM#0" {print (FNR==1 ? "expect_spans\texpect_sml" : e[$1]) "\t" $0}' $R/sim/windows.tsv $R/sim/truth.tsv | cut -f1-18 > $R/out/sim.tsv
cut -f1-11 $R/out/sim.tsv | column -t >&2
grep -E "^\[M::main\] Real" $R/sim/mm2.log >&2
log "end sim"
