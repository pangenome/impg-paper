set -euo pipefail
cd /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; T="taskset -c 64-127,192-255 nice python3"
for p in cmrg-hprc cmrg-hgsvc sv-hgsvc sv-hprc; do for a in impgd impgw; do $T neargraph.py graph $p $a 4 & done; done
$T nearsyng.py cmrg-hprc ../r38.score.tsv 4 & $T nearsyng.py cmrg-hgsvc un64/cmrg-hgsvc.syng.score.tsv 4 & $T nearsyng.py cmrg-new unassigned/cmrg-new.syng.score.tsv 4 & 
$T nearsyng.py sv-hgsvc un64/sv-hgsvc.syng.score.tsv 4 & $T nearsyng.py sv-hprc ../sv-hprc.syng.score.tsv 4 & $T nearsyng.py sv-new sv-new.syng.score.tsv 4 &
wait; echo near done
