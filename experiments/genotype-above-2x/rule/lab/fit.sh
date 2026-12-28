#!/usr/bin/env bash
# Fit of every read pair to every candidate (fit.cpp) for all regions of a part of some tests, and of virtual read pairs of the candidates.
#   fit.sh submit TAG INPUT PART CPUS "sbatch options" [name=value ...]   octopus01: one Slurm job, INPUT = impgd, impgw or syng, PART = tune, hold or all, exit code in fit/TAG.INPUT.PART.done
#   fit.sh run TAG INPUT PART [name=value ...]                            in a job
#   fit.sh one TAG INPUT TEST REGION [name=value ...]                     one region
# TESTS (environment): the tests, by default the four CMRG tests. tile = virtual read pairs for the panel of these four, tile.TEST = for the panel of another test
set -euo pipefail
G=/moosefs/guarracino/impg-paper/genotype-above-2x; D=$G/rule/lab; N=/moosefs/guarracino/impg-paper/genotype-human-new; PY=$G/env/bin/python; S=$(cd "$(dirname "$0")" && pwd); TESTS=${TESTS:-cmrg-hprc cmrg-5X cmrg-2X cmrg-1X}; export TESTS
log() { echo "[$(date '+%F %T %Z')] $*"; }
case $1 in
submit) tag=$2; i=$3; p=$4; mkdir -p "$D/fit" "$D/logs"; echo running > "$D/fit/$tag.$i.$p.done"; sbatch --parsable -D /tmp -c "$5" -J "above2x.reads.fit" -t 8:00:00 -o "$D/logs/fit.$tag.$i.$p.log" $6 --wrap "bash $S/fit.sh run $tag $i $p ${*:7}; echo \$? > $D/fit/$tag.$i.$p.done";;
run) tag=$2; i=$3; p=$4; shift 4; n=${SLURM_CPUS_PER_TASK:?}; L=$D/logs/fit.$tag.$i.$p; log "start fit $tag $i $p on $(hostname -s), $n processes, parameters: $*, tests $TESTS"
  $PY -c "
import sys; sys.path.insert(0, '$G/scripts'); import harness as h
size = lambda r: int(r.split('_')[2]) - int(r.split('_')[1]); d = {'cmrg-5X': 5, 'cmrg-2X': 2, 'cmrg-1X': 1}; of = lambda t: 'cmrg-hprc' if t == 'tile' else t.removeprefix('tile.'); J = [(size(r) * d.get(t, 30), t, r) for t in '$TESTS'.split() for r, q in h.part(of(t)).items() if '$p' in (q, 'all')]
print(*(f'{t} {r}' for _, t, r in sorted(J)[::-1]), sep='\n')" > "$L.tasks"
  log "$(wc -l < "$L.tasks") region files to make"; xargs -P "$n" -L 1 bash -c 't=$1; r=$2; exec bash '"$S/fit.sh one $tag $i"' "$t" "$r" '"$*" _ < "$L.tasks" > "$L.rows"
  awk '{for (k = 6; k <= NF; k += 2) s[$k] += $(k + 1)} END {for (k in s) print "sum", k, s[k]}' "$L.rows"; log "end, $(wc -l < "$L.rows") files, $(du -sh "$D/fit/$tag/$i" | cut -f1)";;
one) tag=$2; i=$3; t=$4; r=$5; shift 5; o=$D/fit/$tag/$i/$t; mkdir -p "$o"; rd() { case $t in tile*) echo tile;; *) echo "$G/feat/reads/$1/$t/$r.tsv.gz";; esac; }
  case ${t#tile.} in cmrg-hgsvc|cmrg-new) g=$N/cmrg-new; w0=cmrg-hgsvc;; sv-hprc|sv-new) g=$N/sv-new; w0=sv-hprc;; sv-hgsvc) g=${N%-new}-sv; w0=sv-hgsvc;; *) g=$N/cmrg-hprc; w0=cmrg-hprc;; esac   # graphs and syncmer positions of the panel
  case $i in
    impgd) "$S/fit" graph "$g/graphs/$i/$r/g.gfa" "$(rd graph)" "$o/$r.tmp" "$@";;
    impgw) "$S/fit" graph "$g/graphs/$i/$r/g.gfa" "$(rd graph-wfmash)" "$o/$r.tmp" "$@";;
    syng) w=/dev/shm/above2x.reads.$t.$r.$$; trap 'rm -f "$w"' EXIT; tar -xzOf "$(ls "$N/dump/pos/$w0/${r%%_*}".*.tar.gz | head -1)" "./grch38_1_$r.tsv" | grep '^W' > "$w"; if [ "${MASK:-0}" = 1 ]; then trap 'rm -f "$w" "$w.m"' EXIT; $PY -c "import numpy as np; z = np.load('$G/feat/syng/${t#tile.}/$r.npz'.replace('/tile/', '/cmrg-hprc/')); print(*z['keys'][z['isnode'] & ~z['kept']], sep=chr(10))" > "$w.m"; export FIT_MASK=$w.m; fi; "$S/fit" syng "$w" "$(rd syng)" "$o/$r.tmp" "$@";;
  esac; mv "$o/$r.tmp" "$o/$r.bin";;
esac
