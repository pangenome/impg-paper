#!/usr/bin/env bash
# SYNG index (default k=63, s=8) of the introgression control panel (21 haplotypes, the FASTA of the hs11 untangle runs), with impg main.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
FA=$CTL/opt/panels/ctl/ctl.fa
O=$W/syng/ctl; mkdir -p $O
log "start: impg syng of $FA ($(wc -l < $FA.fai) contigs), $THREADS threads on cores $CORES"
taskset -c $CORES /usr/bin/time -v -o $O/syng.time $MAINB syng -f $FA -o $O/ctl.syng -t $THREADS -v 1 > $O/syng.log 2>&1
grep -E 'Elapsed|Maximum resident' $O/syng.time >&2
ls -l $O >&2
log "end"
