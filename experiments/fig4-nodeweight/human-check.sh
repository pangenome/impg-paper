#!/usr/bin/env bash
# impg PR #463 (07f94a0, sqrt-idf -> unweighted cosine when the weighted sample is zero) on the kept human r461 inputs: default weight,
# call rows compared with the r461 calls and fallback warnings counted (expected: 0 regions with the fallback, all rows equal).
#   push            lambda01: PR binary and commit to M/fallback
#   graph CPUS      tux node: genotype cos on every kept graph pack (pilot impgd/impgw/impgwk, holdout impgd/impgw), as 54-holdout-run.sh
#   syng CPUS       tux07: genotype-infer on every kept SYNG pack of the holdout run, as 82-syng-pr-check.sh
set -euxo pipefail
export TZ=America/Phoenix; log() { echo "[$(date -Is)] $*" >&2; }
L=/scratch/guarracino/tmp/impg-paper/holdout; N=$L/r461; M=/moosefs/guarracino/impg-paper/genotype-human-rerun461; O=$L/fallback; T=8
wrap() { mkdir -p "$O/bin"; cp "$M/fallback/impg" "$M/fallback/commit" "$O/bin/"
  printf '#!/bin/bash\nexec singularity -s exec -B /scratch -B /moosefs /scratch/guarracino/tmp/impg-paper/fair-tux/ubuntu2404 env LD_LIBRARY_PATH=%s/lib PATH=/usr/bin:/bin %s/bin/impg "$@"\n' "$L" "$O" > "$O/wrap"; chmod +x "$O/wrap"
  log "node $(hostname -s): $("$O/wrap" --version) $(cat "$O/bin/commit") md5 $(md5sum < "$O/bin/impg" | cut -c1-8)"; }
export L N M O T
case $1 in
push)
  mkdir -p "$M/fallback"; cp /mnt/nvme3n1/guarracino/impg-paper/yeast235/impg-07f94a0/target/release/impg "$M/fallback/impg"
  git -C /mnt/nvme3n1/guarracino/impg-paper/yeast235/impg-07f94a0 rev-parse HEAD > "$M/fallback/commit"; log "push: $(cat "$M/fallback/commit") md5 $(md5sum < "$M/fallback/impg" | cut -c1-8)";;
graph)
  wrap; mkdir -p "$O/graph"
  for x in tux09/pilot/impgd:pilot.fastga tux09/pilot/impgw:pilot.wfmash tux09/pilot/impgwk:pilot.wfmash.k101 tux07/run/impgd:holdout.fastga tux08/run/impgw:holdout.wfmash; do
    G=$M/${x%%:*} S=${x#*:}; export G S; log "start graph $S: $G, $(ls "$G" | grep -c '^chr.*_') regions, cores $2"
    ls "$G" | grep '^chr.*_' | taskset -c "$2" xargs -P 4 -I{} bash -c 'set -euo pipefail; r={}; d=$O/graph/$S/$r; mkdir -p "$d"
      for p in "$G/$r"/*.pack.tsv.gz; do s=$(basename "$p" .pack.tsv.gz); zcat "$p" > "$d/$s.pack.tsv"
        "$O/wrap" genotype cos --graph "$G/$r/g.gfa" -p "$d/$s.pack.tsv" --ploidy 2 --top-n 1 --graph-contribution-model length-normalized -t $T > "$d/$s.cos.tsv" 2> "$d/$s.cos.log"
        e=0; cmp -s <(grep -v "^#" "$d/$s.cos.tsv") <(grep -v "^#" "$G/$r/$s.cos.tsv") || e=$?
        printf "%s\t%s\t%s\t%s\t%s\n" "$S" "$r" "$s" "$e" "$(awk "/ranking with the unweighted cosine/ {n++} END {print n + 0}" "$d/$s.cos.log")"; rm "$d/$s.pack.tsv"; done' >> "$O/graph.check.part.tsv"
  done
  { printf "set\tregion\tsample\tcmp_exit_vs_r461\tfallback_warnings\n"; sort "$O/graph.check.part.tsv"; } > "$O/graph.check.tsv"
  log "end graph: rows $(($(wc -l < "$O/graph.check.tsv") - 1)); cmp exit (0 = same call rows as r461): $(cut -f4 "$O/graph.check.tsv" | tail -n+2 | sort | uniq -c | tr '\n' ' '); fallback warnings per run: $(cut -f5 "$O/graph.check.tsv" | tail -n+2 | sort | uniq -c | tr '\n' ' ')";;
syng)
  wrap; D=$N/run/syng; P=$N/prcheck; export D P; mkdir -p "$O/syng"
  ls "$D" | grep '^chr' | taskset -c "$2" xargs -P 4 -I{} bash -c 'set -euo pipefail; C={}; mkdir -p "$O/syng/$C"
    for f in "$D/$C"/*.pack; do s=$(basename "$f" .pack)
      "$O/wrap" genotype-infer -a "$D/$C/panel" -p "$f" --gaf "$D/$C/$s.gaf" --target-bed "$D/$C/targets.bed" --ploidy 2 --stitch none \
        --sequence-files "$L/in/partitions/$C.fa.gz" "$L/in/graph-ref/$C.grch38.fa.gz" -t $T -O "$O/syng/$C/$s.calls.tsv" > "$O/syng/$C/$s.log" 2>&1
      e=0; cmp -s <(grep -v "^#" "$O/syng/$C/$s.calls.tsv") <(grep -v "^#" "$P/$C/$s.default.calls.tsv") || e=$?
      printf "%s\t%s\t%s\t%s\t%s\n" "$C" "$s" "$(grep -vc "^#" "$O/syng/$C/$s.calls.tsv")" "$e" "$(awk "/ranking with the unweighted cosine/ {n++} END {print n + 0}" "$O/syng/$C/$s.log")"; done' > "$O/syng.check.part.tsv"
  { printf "chrom\tsample\tcall_rows\tcmp_exit_vs_22ea631_default\tfallback_warnings\n"; sort -k1,1V -k2,2 "$O/syng.check.part.tsv"; } > "$O/syng.check.tsv"
  log "end syng: rows $(($(wc -l < "$O/syng.check.tsv") - 1)); cmp exit (0 = same call rows as #462 default): $(cut -f4 "$O/syng.check.tsv" | tail -n+2 | sort | uniq -c | tr '\n' ' '); fallback warnings: $(cut -f5 "$O/syng.check.tsv" | tail -n+2 | sort | uniq -c | tr '\n' ' ')";;
*) log "unknown mode $1"; exit 1;;
esac
