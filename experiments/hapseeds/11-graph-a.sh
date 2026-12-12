#!/usr/bin/env bash
# impg graph -a after #413: --num-mappings auto filtered given PAFs 1:1 (--aligner defaults to fastga). The fix
# (branch fix/graph-a-num-mappings) keeps many:many for given alignments. Builds: pre413 = e05ef8f (main before #413),
# m413 = 6546e0a (#413), fix = the branch head. Then:
# 1) test graph_given_alignments_keep_many_to_many: fix build, and 6546e0a with the fix's test file (must fail)
# 2) impg graph -a on the graph-sharing chrV PAFs (pggb.p75, wfmash.allpairs, fastga.allpairs) as 01-build.sh: GFA md5
# Usage: 11-graph-a.sh FIX_SHA   (on lambda01, CPUs 32-63)
set -euxo pipefail
source "$(dirname "$0")/config.sh"
FIX=$1; G=$W/gixfix/grapha; S=$ROOT/ci-tmp/sharing; T=$G/steps.tsv; CPUS=32-63; PIN="numactl --physcpubind=$CPUS --membind=0"
mkdir -p "$G"; R=$W/gixfix/impg-hapdefault
declare -A SHA=([pre413]=e05ef8f59210c00751128ab6c6ec2215466d3fa7 [m413]=6546e0a71f3f28efdd4aae7a82793d84c73ebcf0 [fix]=$FIX)
git -C "$R" fetch -q origin
for b in pre413 m413 fix; do
  d=$G/impg-$b; [ -d "$d" ] || git -C "$R" worktree add -q --detach "$d" "${SHA[$b]}"
  git -C "$d" checkout -q --detach "${SHA[$b]}"
  git -C "$d" submodule update -q --init --recursive
  (cd "$d" && $PIN cargo build --release -j 32 > "$G/build-$b.log" 2>&1)
  log "$b: $(git -C "$d" log --oneline -1), build exit 0"
done
# 1) the test, after and before the fix
(cd "$G/impg-fix" && $PIN cargo test --release -j 32 --test test_aln_options graph_given_alignments_keep_many_to_many > "$G/test-fix.log" 2>&1) && rc=0 || rc=$?
log "test on fix: exit $rc, $(grep -m1 'test result' "$G/test-fix.log")"
cp "$G/impg-fix/tests/test_aln_options.rs" "$G/impg-m413/tests/test_aln_options.rs"
(cd "$G/impg-m413" && $PIN cargo test --release -j 32 --test test_aln_options graph_given_alignments_keep_many_to_many > "$G/test-m413.log" 2>&1) && rc=0 || rc=$?
log "test on 6546e0a: exit $rc, $(grep -m1 'test result' "$G/test-m413.log")"
git -C "$G/impg-m413" checkout -q -- tests/test_aln_options.rs
# 2) external-PAF graphs, flags of graph-sharing/01-build.sh
for p in pggb.p75 wfmash.allpairs fastga.allpairs; do
  for b in pre413 m413 fix; do
    o=$G/$b.$p; rm -rf "$o"; mkdir -p "$o"
    run "$T" "$b.$p" "$G/impg-$b/target/release/impg" graph --sequence-files "$S/chrV.fa" --deterministic -t 16 --temp-dir "$o" \
      -a "$S/paf/$p.paf" -g "$o/g.gfa" -v 1 > "$o/log" 2>&1
    log "$b $p: GFA md5 $(md5sum < "$o/g.gfa" | cut -c1-32), $(grep -m1 -o 'kept [0-9]* of [0-9]* alignments (n=[^,]*' "$o/log")"
  done
done
log "end 11-graph-a"
