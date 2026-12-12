#!/usr/bin/env bash
# The branch's new test, the refine and syng_transitive unit tests, the syng query tests, and clippy, in the fix checkout.
# Usage: 05-test.sh [fix|merge|joint]   (checkout to test, default fix)
# joint also runs the branch test test_refine_joint_flanks, and its toy PAF with the seq and joint binaries.
set -euxo pipefail
source "$(dirname "$0")/config.sh"
source $B/ci-tmp/env.sh
export TMPDIR=$W/tmp
cd $W/${1:-fix}
log "start tests at $(git log --oneline -1)"
CFG=(--config 'profile.release.package.impg.overflow-checks=true')
taskset -c $CORES cargo test --release "${CFG[@]}" -j $THREADS --test test_syng_integration -- --test-threads=1 test_syng_refine test_syng_query 2>&1 | tail -15
taskset -c $CORES cargo test --release "${CFG[@]}" -j $THREADS --lib -- refine syng_transitive 2>&1 | tail -8
taskset -c $CORES cargo test --release "${CFG[@]}" -j $THREADS --test test_refine_approximate 2>&1 | tail -5
if [ "${1:-fix}" = joint ]; then
  taskset -c $CORES cargo test --release "${CFG[@]}" -j $THREADS --test test_refine_joint_flanks 2>&1 | tail -5
  T=$W/tmp/joint-toy; mkdir -p $T
  printf "Q\t10000\t0\t1450\t+\tT\t10000\t1500\t2950\t1450\t1450\t60\tcg:Z:1450=\nQ\t10000\t1450\t5250\t+\tT\t10000\t3100\t6900\t3800\t3800\t60\tcg:Z:3800=\nQ\t10000\t5250\t6700\t+\tT\t10000\t7050\t8500\t1450\t1450\t60\tcg:Z:1450=\n" > $T/aln.paf
  for bin in $SEQB $JOINT; do
    (cd $T && $bin refine -a aln.paf -r T:3000-7000 -d 100 --span-bp 100 --max-extension 1000 -t 1 | sed "s|^|$bin\t|" >&2)
  done
fi
taskset -c $CORES cargo clippy --release --all-targets -j $THREADS 2>&1 | awk '/^(warning|error)/ {n++} {print} END {print n + 0, "clippy warnings and errors"}' | tail -30
log "end tests"
