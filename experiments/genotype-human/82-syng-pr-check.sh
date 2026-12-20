#!/usr/bin/env bash
# impg PR (genotype-infer --node-weight sqrt-idf default on SYNG, branch feat/syng-node-weight) on tux07: on every kept SYNG pack of
# the r461 holdout run, genotype-infer with no --node-weight (default) and with --node-weight none, as 81-rerun461.sh syngidf;
# call rows (non-#) compared with the prototype's sqrt-idf and none calls (syngidf.run) -> $O/check.tsv
#   bash 82-syng-pr-check.sh CPUS   (binary in M/pr, built on lambda01)
set -euxo pipefail
export TZ=America/Phoenix; log() { echo "[$(date -Is)] $*" >&2; }
L=/scratch/guarracino/tmp/impg-paper/holdout; N=$L/r461; F=/scratch/guarracino/tmp/impg-paper/fair-tux; M=/moosefs/guarracino/impg-paper/genotype-human-rerun461
D=$N/run/syng; P=$N/syngidf.run; O=$N/prcheck; T=8; mkdir -p "$O/bin" "$O/logs"; export D P O L T
cp "$M/pr/impg" "$M/pr/commit" "$O/bin/"
printf '#!/bin/bash\nexec singularity -s exec -B /scratch %s/ubuntu2404 env LD_LIBRARY_PATH=%s/lib PATH=%s/impg:/usr/bin:/bin %s/bin/impg "$@"\n' "$F" "$L" "$N" "$O" > "$O/wrap"; chmod +x "$O/wrap"
log "PR $(cat "$O/bin/commit") md5 $(md5sum < "$O/bin/impg" | cut -c1-8); default: $("$O/wrap" genotype-infer --help | grep -A1 -- '--node-weight' | tr -s ' ' | tr '\n' ' ')"
ls "$D" | grep '^chr' | taskset -c "$1" xargs -P 4 -I{} bash -c 'set -euo pipefail; C={}; mkdir -p "$O/$C"
  for f in "$D/$C"/*.pack; do s=$(basename "$f" .pack)
    for v in default none; do fl=(); [ $v = none ] && fl=(--node-weight none)
      "$O/wrap" genotype-infer -a "$D/$C/panel" -p "$f" --gaf "$D/$C/$s.gaf" --target-bed "$D/$C/targets.bed" --ploidy 2 --stitch none \
        --sequence-files "$L/in/partitions/$C.fa.gz" "$L/in/graph-ref/$C.grch38.fa.gz" "${fl[@]}" -t $T -O "$O/$C/$s.$v.calls.tsv" > "$O/$C/$s.$v.log" 2>&1
    done
    e1=0; cmp -s <(grep -v "^#" "$O/$C/$s.default.calls.tsv") <(grep -v "^#" "$P/$C/$s.sqrt-idf.calls.tsv") || e1=$?
    e2=0; cmp -s <(grep -v "^#" "$O/$C/$s.none.calls.tsv") <(grep -v "^#" "$P/$C/$s.none.calls.tsv") || e2=$?
    printf "%s\t%s\t%s\t%s\t%s\n" "$C" "$s" "$(grep -vc "^#" "$O/$C/$s.default.calls.tsv")" "$e1" "$e2" >> "$O/check.part.tsv"
  done' > "$O/logs/run.log" 2>&1
{ printf "chrom\tsample\tcall_rows\tcmp_exit_pr_default_vs_proto_sqrt-idf\tcmp_exit_pr_none_vs_proto_none\n"; sort -k1,1V -k2,2 "$O/check.part.tsv"; } > "$O/check.tsv"
log "end: rows $(($(wc -l < "$O/check.tsv") - 1)); default = proto sqrt-idf (exit 0): $(cut -f4 "$O/check.tsv" | tail -n+2 | sort | uniq -c | tr '\n' ' '); none = proto none: $(cut -f5 "$O/check.tsv" | tail -n+2 | sort | uniq -c | tr '\n' ' ')"
echo 0 > "$O/done"
