#!/usr/bin/env bash
# Builds the eigensolver test (eigen/) with the nalgebra of impg (0.33.3) and with the release that changed its 2 x 2 branch (0.34.2), on octopus01.
set -euxo pipefail
source /moosefs/guarracino/tmp/impg-paper/similarity-check/scripts/config.sh
for v in 0.33.3 0.34.2; do
  o=$W/src/eigen-$v; mkdir -p $o; cp -r $W/scripts/eigen/. $o/; sed -i "s/^nalgebra = .*/nalgebra = \"=$v\"/" $o/Cargo.toml
  (cd $o; CARGO_TARGET_DIR=$o/target nice -n 19 ~/.cargo/bin/cargo build --release -j 2); grep -A1 'name = "nalgebra"' $o/Cargo.lock; cp $o/target/release/eigen $W/bin/eigen-$v
done
