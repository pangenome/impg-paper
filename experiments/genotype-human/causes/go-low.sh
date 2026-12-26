# every sample-region of SYNG on CMRG: part of the syncmers of the true pair with fewer than half of the expected reads, whatever pair was called
set -euo pipefail
cd /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; T="taskset -c 64-127,192-255 nice python3"
$T lowsyng.py cmrg-hprc ../r38.score.tsv 8 & $T lowsyng.py cmrg-hgsvc un64/cmrg-hgsvc.syng.score.tsv 8 & wait; echo low done
