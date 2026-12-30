#!/usr/bin/env bash
# Processor seconds and memory of impg genotype with --sam (read-pairs) and with the read counts (gfainject, impg project, impg genotype --pack --gaf), same binary, same SAM, one thread each, FastGA graphs.
#   cost.sh job TEST PEOPLE   Slurm job, all regions, the first PEOPLE people, one process per core. Out: cost/TEST.tsv (region, sample, then user s, system s, elapsed s, KB of new, gfainject, project + genotype)
# The SAM, GAF and pack of a process slot are overwritten by its next case.
set -euo pipefail
M=/moosefs/guarracino/impg-paper; G=$M/genotype-above-2x; R=$G/feat/graph-run; T=/moosefs/guarracino/tmp/impg-paper/pairs; t=$2; export OMP_NUM_THREADS=1
case $t in cmrg-hprc) GR=$M/genotype-human-new/cmrg-hprc/graphs Q=$R/reads.cmrg-hprc;; sv-hprc) GR=$M/genotype-human-new/sv-new/graphs Q=$M/genotype-human-cross/$t/recruit;; esac
W=/scratch/guarracino/tmp/impg-paper/pairs/cost.$t
bin() { local x=$1; shift; "$R/soft/ld-linux-x86-64.so.2" --library-path "$R/soft/lib" "$R/soft/$x" "$@"; }
case $1 in
job)
  mkdir -p "$W/slot" "$G/cost"; echo "$(date) $(hostname) start $*"
  $G/env/bin/python -c "import sys; sys.path.insert(0, '$G/scripts'); import harness as h; K = h.truth('$t'); P = sorted({s for s, _ in K})[:$3]; [print(r, s) for r in h.regions('$t') for s in P if (s, r) in K]" > "$W/tasks"; wc -l "$W/tasks"
  cut -d' ' -f1 "$W/tasks" | uniq | xargs -P 48 -I{} bash "$0" prep $t {}; echo "$(date) indexes ready"
  xargs -P 48 --process-slot-var=SLOT -L 1 bash "$0" one $t < "$W/tasks"; cat "$W"/chr*/*.row > "$G/cost/$t.tsv"; wc -l "$G/cost/$t.tsv"; echo "$(date) end";;
prep) d=$W/$3; mkdir -p "$d"; cp "$GR/impgd/$3/g.gfa" "$d/"; $G/env/bin/python -I "$R/scripts/gfa_paths.py" "$d/g.gfa" > "$d/paths.fa" 2> "$d/paths.log"; bin bwa-mem2.avx2 index -p "$d/paths.fa" "$d/paths.fa" > "$d/index.log" 2>&1;;
one)
  r=$3 s=$4; d=$W/$r; x=$d/$s; y=$W/slot/$SLOT; q=$Q/$s/$r; I="singularity -s exec -B /moosefs -B $W $G/features-syng/soft/ubuntu2404 env LD_LIBRARY_PATH=$M/genotype-human-holdout/lib"; B=$T/bin/pr/impg
  zcat "$q.mapped.fa.gz" "$q.unmapped.fa.gz" | bin bwa-mem2.avx2 mem -t 1 -K 80000000 -p -h 10000 -c 500 "$d/paths.fa" /dev/stdin > "$y.sam" 2> "$x.bwa.log"
  /usr/bin/time -f '%U %S %e %M' -o "$x.t1" $I $B genotype -a "$d/g.gfa" --sam "$y.sam" -t 1 -v 1 -O "$x.new.tsv" > "$x.new.log" 2>&1
  /usr/bin/time -f '%U %S %e %M' -o "$x.t2" "$R/soft/ld-linux-x86-64.so.2" --library-path "$R/soft/lib" "$R/soft/gfainject" --gfa "$d/g.gfa" --sam "$y.sam" --alt-hits 10000 > "$y.gaf" 2> "$x.gfainject.log"
  /usr/bin/time -f '%U %S %e %M' -o "$x.t3" $I bash -c "$B project --gfa $d/g.gfa --gaf $y.gaf --graph-contribution-model length-normalized --weight-queries -o pack-tsv -O $y.pack.tsv -t 1 -v 1 && $B genotype -a $d/g.gfa -p $y.pack.tsv --gaf $y.gaf --graph-contribution-model length-normalized -t 1 -v 1 -O $x.old.tsv" > "$x.old.log" 2>&1
  echo "$r $s $(cat "$x.t1" "$x.t2" "$x.t3" | tr '\n' ' ')" > "$x.row";;
esac
