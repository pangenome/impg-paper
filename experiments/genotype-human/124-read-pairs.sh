#!/usr/bin/env bash
# QVs of impg 80a4638 with --score read-pairs (default with --sam) in the nine tests, on the graphs of FastGA and wfmash, with the scorer of the other programs (103-score-run.sh).
# Calls: pairs/out/k75.{impgd,impgw}.TEST/REGION/PERSON.tsv (genotype-above-2x/README.md), here linked under the names that 07-score.py reads. New people without relatives in the panel (34 and 57).
# Usage, on lambda01: bash 124-read-pairs.sh, then 125-read-pairs-table.py
set -euxo pipefail
B=/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new; O=$B/k75; mkdir -p $O; export B O; date
python3 -I - <<'P'
import os
S = '/moosefs/guarracino/tmp/impg-paper/pairs/out'; O = os.environ['O']; n = 0
for d in sorted(os.listdir(S)):
    if not d.startswith('k75.'): continue
    _, i, t = d.split('.')
    for r in os.listdir(f'{S}/{d}'):
        if not r.startswith('chr'): continue
        o = f'{O}/calls/{t}/all/run/{i}/{r}'; os.makedirs(o, exist_ok=True); open(f'{o}/done', 'w').close()
        for f in os.listdir(f'{S}/{d}/{r}'):
            if f.endswith('.tsv'): os.path.lexists(f'{o}/{f[:-4]}.cos.tsv') or os.symlink(f'{S}/{d}/{r}/{f}', f'{o}/{f[:-4]}.cos.tsv'); n += 1
print(n, 'calls linked', flush=True)
P
one() { t=$1 a=$2; [ ! -e $O/$t.$a.done ] || exit 0; r=($O/calls/$t/all/run/impgd/chr*); [[ $t != *-new ]] || export ONLY="$(ls $r | sed -n 's/\.cos\.tsv$//p' | paste -sd' ')"
  SVOX=$O/calls/$t bash $B/scripts2/103-score-run.sh $t $a $O 20 > $O/$t.$a.log 2>&1; echo "$(date) $t $a done"; }; export -f one
for t in sv-new sv-hgsvc sv-hprc cmrg-hgsvc cmrg-new cmrg-hprc cmrg-1X cmrg-2X cmrg-5X; do for a in fastga wfmash; do echo $t $a; done; done | xargs -P 6 -L 1 bash -c 'set -euo pipefail; one $0 $1'
date; echo "all done"
