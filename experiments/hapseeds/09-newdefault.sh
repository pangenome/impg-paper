#!/usr/bin/env bash
# impg with haplotype seeds (-H -f2) and 1:1 as the FastGA default (pangenome/impg#413) on yeast12:
# 1) impg align with no seed flags: PAF md5 against cand/hapf2_mm11 (impg a38babd, explicit flags)
# 2) impg align --fastga-global-seeds --num-mappings many:many: PAF md5 against default/ (the old default, a38babd)
# 3) impg align --format joblist: the FastGA line, then the line run as written (exit code, records). Before FASTGA 7d8b5e0
#    (impg #419) the line exited 1 on yeast12 ("Cannot write overlap gather file": -l0 kept empty local alignments)
# Usage: 09-newdefault.sh IMPG_SOURCE_DIR   (on lambda01; CPUs 32-63, NUMA node 0, because 96-127 run 06-scaling.sh:
# wall and CPU here are not comparable with the other tables, only the md5s)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
SRC=$1; IMPG=$SRC/target/release/impg; CPUS=32-63; PIN="numactl --physcpubind=$CPUS --membind=0"
T=$W/newdefault_steps.tsv; R=$W/newdefault
log "impg $IMPG ($($IMPG --version), $(git -C "$SRC" rev-parse --short HEAD)); input $FA; threads $THREADS; CPUs $CPUS"
check() {   # NAME REFERENCE_PAF FLAGS...
  local name=$1 ref=$2 a b; shift 2
  O=$R/$name; rm -rf "$O"; mkdir -p "$O"
  run "$T" "$name.align" "$IMPG" align --sequence-files "$FA" --format paf --aligner fastga --sparsify none -o "$O/aln" \
    --temp-dir "$W/tmp" -t "$THREADS" -v 2 "$@" > "$O/align.log" 2>&1
  log "$name: FastGA call: $(grep -m1 -o 'Calling FastGA.*' "$O/align.log" | grep -o ' -H\| -f[0-9]*' | tr -d '\n')"
  log "$name: $(grep -m1 -o 'num-mappings [^ ,]*' "$O/align.log" || echo 'num-mappings not logged')"
  a=$(md5sum < "$O/aln/alignments.paf" | cut -c1-32); b=$(md5sum < "$ref" | cut -c1-32)
  log "$name: PAF $(wc -l < "$O/aln/alignments.paf") records md5 $a; $ref $(wc -l < "$ref") records md5 $b: $([ "$a" = "$b" ] && echo same || echo DIFFERENT)"
}
check newdefault "$W/cand/hapf2_mm11/aln/alignments.paf"
check olddefault "$W/default/aln/alignments.paf" --fastga-global-seeds --num-mappings many:many
O=$R/joblist; rm -rf "$O"; mkdir -p "$O"
"$IMPG" align --sequence-files "$FA" --format joblist --aligner fastga --sparsify none -o "$O" -t "$THREADS" > "$O/joblist.log" 2>&1
log "joblist: $(wc -l < "$O/align_jobs.txt") line(s): $(cat "$O/align_jobs.txt")"
cd "$O"
PATH=$SRC/target/release:$PATH run "$T" joblist.fastga bash "$O/align_jobs.txt" > "$O/fastga.log" 2>&1
log "joblist: FastGA PAF $(cat "$O"/*.paf | wc -l) records"
log "end 09-newdefault"
