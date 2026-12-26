set -euxo pipefail
cd /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for p in sv-hprc sv-hgsvc cmrg-hprc cmrg-hgsvc; do for a in impgd impgw; do taskset -c 64-127,192-255 nice python3 capall.py graph $p $a 24 > capall.$p.$a.txt 2>&1; done; done; echo cap done
