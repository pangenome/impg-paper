#!/bin/bash
# SYNG features of one chromosome of one test per Slurm task. Copy of genotype-human-new/dump/dump-run.sh (debug impg 5fac78a + dump) with the tests cmrg-1X, cmrg-2X and cmrg-5X, the read walks (GAF of impg map) of every test, and features.py at the end.
# Per person: the dump (only the tests at 1X, 2X and 5X, the 30X dumps exist) and the read walks on the local disk of the node. For the first person also every pair in the order of impg (--top-n), which holds the anchors of every candidate.
# --sequence-files is left out: genotype-infer reads them only with --emit-fasta or --emit-gfa.
# dump-run.sh submit NAME TASKS_AT_A_TIME "SBATCH OPTIONS" TEST... | task NAME NUMBER | (inside) one TEST CHR PERSON
set -euo pipefail
M=/moosefs/guarracino/impg-paper; N=$M/genotype-human-new; G=$M/genotype-above-2x; O=$G/features-syng; ME=$O/scripts/dump-run.sh; TP=/scratch/guarracino/tmp/impg-paper; TA=$TP/above2x/syng; mode=$1; shift
I="singularity -s exec -B /scratch -B /moosefs $TA/ubuntu2404 env LD_LIBRARY_PATH=$M/genotype-human-holdout/lib"
log() { echo "[$(date '+%F %T %Z')] $*"; }
conf() { DU=$N/dump/$1   # index, targets, lists of reads, folder of the reads, dump
  case $1 in
  cmrg-hgsvc) A=$N/cmrg-new/graphs/syng/$2; B=$A/targets.bed; L=$M/genotype-human-cross/$1/out/tux07/run/syng/$2; R=$M/genotype-human-cross/$1/recruit;;
  cmrg-new) A=$N/cmrg-new/graphs/syng/$2; B=$A/targets.bed; L=$N/$1/out/all/run/syng/$2; R=$N/$1/recruit;;
  sv-hgsvc) A=$N/cmrg-new/graphs/syng/$2; B=$N/dump/sv.$2.bed; L=$M/genotype-human-sv/out/tux07/run/syng/$2; R=$M/genotype-human-sv/recruit;;
  sv-hprc) A=$N/sv-new/graphs/syng/$2; B=$A/targets.bed; L=$M/genotype-human-cross/$1/out/tux07/run/syng/$2; R=$M/genotype-human-cross/$1/recruit;;
  sv-new) A=$N/sv-new/graphs/syng/$2; B=$A/targets.bed; L=$N/$1/out/all/run/syng/$2; R=$N/$1/recruit;;
  cmrg-hprc) A=$N/cmrg-hprc/graphs/syng/$2; B=$A/targets.bed; L=$M/genotype-human-full38/tux09/run/syng/$2; R="";;
  cmrg-1X|cmrg-2X|cmrg-5X) A=$N/cmrg-hprc/graphs/syng/$2; B=$A/targets.bed; L=$N/$1/out/all/run/syng/$2; R=$N/$1/recruit; DU=$O/dump/$1;;
  *) echo "unknown test $1" >&2; exit 1;; esac; }
people() { ls "$L"/*.reads.list | sed 's|.*/||; s|.reads.list||'; }
case $mode in
submit) n=$1; k=$2; o=$3; shift 3; mkdir -p "$O/logs" "$O/done"; for t in "$@"; do for i in $(seq 22); do echo "$t $(sed -n "${i}p" "$N/dump/chr.txt")"; done; done > "$O/logs/$n.list"
  sbatch --parsable $o -a "1-$(wc -l < "$O/logs/$n.list")%$k" -c 48 --mem 150G -t 12:00:00 -J "above2x.syng.$n" -D /tmp -o "$O/logs/$n.%a.log" --wrap "bash $ME task $n \$SLURM_ARRAY_TASK_ID";;
task) read -r t c <<< "$(sed -n "$2p" "$O/logs/$1.list")"; d=$O/done/$t.$c.done; [ ! -s "$d" ] || { log "$t $c done before"; exit 0; }
  conf "$t" "$c"; W=$TA/$t.$c; rm -rf "$W"; mkdir -p "$W" "$O/dump/$t"; log "$t $c on $(hostname -s) start: $(people | wc -l) people, index $A, reads ${R:-of the stored run on tux09}"
  exec 9> "$TA/lock"; flock 9; [ -s "$TA/ubuntu2404.done" ] || { rsync -a "$O/soft/ubuntu2404" "$TA/"; echo 0 > "$TA/ubuntu2404.done"; }; exec 9>&-
  people | xargs -P 20 -I{} bash "$ME" one "$t" "$c" {}; log "$t $c read walks of $(ls "$W"/*.gaf | wc -l) people"
  "$G/env/bin/python" "$O/scripts/features.py" "$t" "$c" "$DU" "$O/dump/$t/$c.$(people | head -1).all.tsv.gz" "$W" 48
  rm -rf "$W"; echo 0 > "$d"; log "$t $c end";;
one) t=$1; c=$2; s=$3; conf "$t" "$c"; o=$O/dump/$t/$c.$s; W=$TA/$t.$c; D=$W/$s; mkdir -p "$D/d"; first=$(people | head -1); X="$I IMPG_DUMP=$D/d"; [ "$s" != "$first" ] || X="$X IMPG_DUMP_WALKS=1"
  { log "$t $c $s on $(hostname -s) start"
    if [ -z "$R" ]; then K=$TP/holdout/r38/run/syng/$c; ln -s "$K/$s.gaf" "$W/$s.gaf"; ln -s "$K/$s.pack" "$D/r.pack"   # kept by the stored run
    else sed "s|.*/|$R/$s/|" "$L/$s.reads.list" | xargs zcat | awk '/^>/ {h = $0; next} {k = h "\t" $0; if (!(k in seen)) {seen[k] = 1; print h; print $0}}' > "$D/r.fa"
      y="gaf pack"; [ "$DU" = "$O/dump/$t" ] || [ "$s" = "$first" ] || y=gaf   # the pack is only for genotype-infer
      for x in $y; do $I "$N/dump/impg" map -a "$A/panel" -q "$D/r.fa" -o $x -O "$D/r.$x" -t 4; done; rm "$D/r.fa"; mv "$D/r.gaf" "$W/$s.gaf"; fi
    P="$N/dump/impg genotype-infer -a $A/panel -p $D/r.pack --gaf $W/$s.gaf --target-bed $B --ploidy 2 --stitch none -t 4"
    if [ "$DU" = "$O/dump/$t" ]; then $X $P -O "$D/d/calls.tsv"; for f in "$D"/d/grch38*.tsv; do awk '$1 != "E" || !x[$2]++' "$f" > "$D/f"; mv "$D/f" "$f"; done
      tar -C "$D/d" -czf "$o.tmp" .; mv "$o.tmp" "$o.tar.gz"; fi
    if [ "$s" = "$first" ]; then $I $P --top-n 1000000 --candidate-top-k 0 -O "$D/all.tsv"; gzip -c "$D/all.tsv" > "$o.all.tmp"; mv "$o.all.tmp" "$o.all.tsv.gz"; fi
    log "$t $c $s end"; } > "$o.log" 2>&1
  rm -rf "$D";;
esac
