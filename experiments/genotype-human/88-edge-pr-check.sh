#!/usr/bin/env bash
# impg PR genotype/edge-features (edge features on by default, --no-edge-features off) against the prototype runs of 85-cnvar.sh:
# PR default must equal prototype variant b, PR --no-edge-features must equal variant 0 (= main 22ea631), on every kept input.
# Rows compared: data lines of each output (lines not starting with '#'), positionally. Outputs in M/<commit 7>/; on a head that
# includes impg #463 (unweighted cosine when the weighted sample is 0) a run may differ where its log has that fallback warning.
#   push SHA           lambda01: PR binary of impg-edgefeat to M
#   node               tux node: binary to N, Ubuntu 24.04 wrapper
#   graph SET ALN CPUS tux node: SET = pilot | holdout, ALN = impgd (FastGA) | impgw (wfmash), 4 jobs x 8 threads
#   syng CPUS          tux07: genotype-infer, 4 jobs x 8 threads
#   table OUT          tux07: check table, one row per input and mode (rows, identical rows, files)
set -euxo pipefail
export TZ=America/Phoenix; log() { echo "[$(date -Is)] $*" >&2; }
L=/scratch/guarracino/tmp/impg-paper/holdout; M0=/moosefs/guarracino/impg-paper/genotype-human-rerun461; P=$M0/cnvar; M=$M0/edgepr
N=$L/edgepr; T=8; [ -s "$N/bin/commit" ] && M=$M/$(cut -c1-7 "$N/bin/commit"); PILOT="HG00438 HG00621 HG00673 HG00733 HG00735"
# rows of NEW, rows of REF, identical rows (positional), data lines only
cmprows() { awk 'NR==FNR {a[FNR]=$0; n=FNR; next} {m=FNR; s+=(a[FNR]==$0)} END {print (n>m?n:m)+0 "\t" s+0}' <(grep -v '^#' "$1") <(grep -v '^#' "$2"); }
export -f cmprows
case $1 in
push)
  Y=/mnt/nvme3n1/guarracino/impg-paper/yeast235/impg-edgefeat; [ "$(git -C $Y rev-parse HEAD)" = "$2" ]
  mkdir -p "$M"; cp "$Y/target/release/impg" "$M/impg"; echo "$2" > "$M/commit"; log "push $2 md5 $(md5sum < "$M/impg" | cut -c1-8)";;
node)
  M=$M0/edgepr; mkdir -p "$N/bin"; cp "$M/impg" "$M/commit" "$N/bin/"
  printf '#!/bin/bash\nexec singularity -s exec -B /scratch -B /moosefs /scratch/guarracino/tmp/impg-paper/fair-tux/ubuntu2404 env LD_LIBRARY_PATH=%s/lib PATH=/usr/bin:/bin %s/bin/impg "$@"\n' "$L" "$N" > "$N/wrap"; chmod +x "$N/wrap"
  log "node $(hostname -s): $("$N/wrap" --version) $(cat "$N/bin/commit"); $("$N/wrap" genotype cos --help | grep -c 'no-edge-features') no-edge-features lines";;
graph)
  SET=$2; ALN=$3; CPUS=$4; HN=$([ "$ALN" = impgd ] && echo tux07 || echo tux08); SFX=$([ "$ALN" = impgd ] || echo ".$ALN")
  case $SET in pilot) GD=$M0/tux09/pilot/$ALN;; holdout) GD=$M0/$HN/run/$ALN;; *) log "unknown set $SET"; exit 1;; esac
  PD=$P/graph.$SET$SFX; O=$M/graph.$SET$SFX; mkdir -p "$O/logs" "$O/check"; export GD PD O N T
  log "start graph $SET $ALN on $(hostname -s), cores $CPUS: $(ls "$PD"/run/*/done | wc -l) regions; graphs and packs $GD, GAFs and prototype calls $PD"
  ls "$PD/run" | taskset -c "$CPUS" xargs -P 4 -I{} bash -c 'set -euo pipefail; r={}; D=$O/run/$r; [ ! -s "$D/done" ] || exit 0; mkdir -p "$D"
    for g in "$PD/run/$r"/*.gaf.gz; do s=$(basename "$g" .gaf.gz); zcat "$GD/$r/$s.pack.tsv.gz" > "$D/$s.pack.tsv"
      for m in on:b off:0; do n=${m%%:*}; fl=(); [ $n = off ] && fl=(--no-edge-features)
        "$N/wrap" genotype cos --graph "$GD/$r/g.gfa" -p "$D/$s.pack.tsv" --gaf "$g" --ploidy 2 --top-n 1 --graph-contribution-model length-normalized "${fl[@]}" -t $T > "$D/$s.$n.cos.tsv" 2> "$D/$s.$n.cos.log"
        printf "%s\t%s\t%s\t%s\t%s\n" "$r" "$s" "$n" "$(cmprows "$D/$s.$n.cos.tsv" "$PD/${m#*:}/$r/$s.cos.tsv")" "$(grep -c "unweighted cosine" "$D/$s.$n.cos.log" || [ $? = 1 ])" >> "$O/check/$r.tsv"
      done; rm "$D/$s.pack.tsv"
    done; echo 0 > "$D/done"' > "$O/logs/graph.log" 2>&1
  log "end graph $SET $ALN: $(ls "$O"/run/*/done | wc -l) regions done";;
syng)
  CPUS=$2; D=$L/r461/run/syng; O=$M/syng; mkdir -p "$O/logs" "$O/check"; export D O N L T P
  log "start syng on $(hostname -s), cores $CPUS: $(ls "$D"/chr*/done | wc -l) chromosomes"
  ls "$D" | grep '^chr' | taskset -c "$CPUS" xargs -P 4 -I{} bash -c 'set -euo pipefail; C={}; [ ! -s "$O/$C/done" ] || exit 0; mkdir -p "$O/$C"
    for f in "$D/$C"/*.pack; do s=$(basename "$f" .pack)
      for m in on:b off:0; do n=${m%%:*}; fl=(); [ $n = off ] && fl=(--no-edge-features)
        "$N/wrap" genotype-infer -a "$D/$C/panel" -p "$f" --gaf "$D/$C/$s.gaf" --target-bed "$D/$C/targets.bed" --ploidy 2 --stitch none \
          --sequence-files "$L/in/partitions/$C.fa.gz" "$L/in/graph-ref/$C.grch38.fa.gz" "${fl[@]}" -t $T -O "$O/$C/$s.$n.calls.tsv" > "$O/$C/$s.$n.log" 2>&1
        printf "%s\t%s\t%s\t%s\t%s\n" "$C" "$s" "$n" "$(cmprows "$O/$C/$s.$n.calls.tsv" "$P/syng/$C/$s.${m#*:}.calls.tsv")" "$(grep -c "unweighted cosine" "$O/$C/$s.$n.log" || [ $? = 1 ])" >> "$O/check/$C.tsv"
      done
    done; echo 0 > "$O/$C/done"' > "$O/logs/syng.log" 2>&1
  log "end syng: $(ls "$O"/chr*/done | wc -l) chromosomes done";;
table)
  { printf "input\tmode\tprototype_variant\tfiles\tfiles_all_rows_identical\trows\trows_identical\tfiles_with_fallback_warning\tfiles_differing_without_fallback_warning\n"
    for d in graph.pilot graph.pilot.impgw graph.holdout graph.holdout.impgw syng; do
      cat "$M/$d/check/"*.tsv | awk -v d=$d 'BEGIN{OFS="\t"} {f[$3]++; r[$3]+=$4; i[$3]+=$5; a[$3]+=($4==$5 && $4>0); w[$3]+=($6>0); x[$3]+=($4!=$5 && $6==0)} END {for (m in f) print d, m, (m=="on"?"b":"0"), f[m], a[m], r[m], i[m], w[m]+0, x[m]+0}' | sort -k2,2r
    done; } > "$2"; column -t "$2";;
*) log "unknown mode $1"; exit 1;;
esac
