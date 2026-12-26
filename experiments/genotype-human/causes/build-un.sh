set -euxo pipefail
source /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/env.sh; cd /mnt/nvme3n1/guarracino/impg-paper/yeast235/impg-unassigned; rm -f un.done
date; git diff --stat; taskset -c 64-127,192-255 nice -n 5 cargo build --release -j 40; ls -la target/release/impg; date
taskset -c 64-127,192-255 nice -n 5 cargo test --release -j 40 --lib genotype 2>&1 | tail -40; date; echo 0 > un.done
