#!/usr/bin/env bash
# Tests of one build: the syng integration tests (with the new ones), the unit tests of the changed modules, clippy, fmt.
# Usage: 02-test.sh <name>
set -euxo pipefail
source "$(dirname "$0")/config.sh"
source $B/ci-tmp/env.sh
export TMPDIR=$W/tmp
name=$1; R=$W/$name
cd $R
log "start tests of $name at $(git log --oneline -1)"
# main is not rustfmt-clean and CI runs no fmt check: rustfmt checks the files this branch adds (the hunks in changed files are
# checked by hand on the laptop), and clippy warnings may not point into any changed file
changed=$(git diff --name-only $MAIN -- '*.rs' | tr '\n' ' ')
added=$(git diff --name-only --diff-filter=A $MAIN -- '*.rs' | tr '\n' ' ')
log "changed files: $changed; added: $added"
fmtc=${added:+rustfmt --check --edition 2021 $added}   # no added file: nothing for rustfmt to check here
for step in "fmt:${fmtc:-true}" \
            "integration:cargo test --release -j $THREADS --test test_syng_integration -- --test-threads 4" \
            "unit:cargo test --release -j $THREADS --lib -- untangle syng_transitive syng_graph syng_one_hop refine depth similarity" \
            "clippy:cargo clippy --release -j $THREADS --all-targets"; do
  s=${step%%:*}; c=${step#*:}
  rc=0; CARGO_TARGET_DIR=$R/target taskset -c $CORES $c > $W/logs/test-$name-$s.log 2>&1 || rc=$?
  log "$name $s: exit $rc, $(grep -E '^test result' $W/logs/test-$name-$s.log | tr '\n' ' ')"
  [ $rc -eq 0 ] || { grep -E '^(error|warning)|FAILED|panicked|^Diff' -A8 $W/logs/test-$name-$s.log | head -80 >&2; exit $rc; }
done
# CI runs clippy without -D warnings: no warning may point into a changed file
for f in $changed; do ! grep -B3 -A12 -- "--> $f:" $W/logs/test-$name-clippy.log; done
log "end tests of $name"
