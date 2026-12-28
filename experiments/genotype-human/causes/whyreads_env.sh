# shell settings of every whyreads run on lambda01: allowed cores, one thread per process, numpy memory reused instead of returned to the system
cd /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new/why-reads
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MALLOC_MMAP_THRESHOLD_=8589934592 MALLOC_TRIM_THRESHOLD_=17179869184 MALLOC_TOP_PAD_=268435456 TMPDIR=$PWD/tmp
T="taskset -c 64-127,192-255 nice"
