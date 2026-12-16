# ONElib list-codec race: our fix (ONEcode PR #7) vs Richard Durbin's fix (ONEcode ae38ddc)

Question (2026-12-13): does Richard's commit ae38ddc "resolve race conditions in codec building" stop the `PAFtoALN -T8` heap corruption we saw on S. cerevisiae PAFs (5 of 80 runs on 2026-12-04), and does the global lock of our fix cost time compared to his per-thread histograms?

## Variants

All three FastGA builds use the FASTGA fork tree `AndreaGuarracino/FASTGA` 7d8b5e0 (branch `pangenome`) and differ only in `ONElib.c` and `ONElib.h`.

| label | what | ONElib.c md5 | ONElib.h md5 |
|---|---|---|---|
| a, racy | fork bd3d794 (parent of our fix c178fc3; FASTGA upstream ONElib + TMPDIR patch) | 10860ed54373ee74594cbfe3f12c75b6 | 12a7d9dcac85355dcc4e7f5ff2fc71fe |
| b, ours | fork 7d8b5e0 as is (our fix c178fc3, same change as ONEcode PR #7) | be0605cc65bef8ac702552a5d1a8f2de | 12a7d9dcac85355dcc4e7f5ff2fc71fe |
| c, Richard | a + `git diff b06bbf5 ae38ddc -- ONElib.c ONElib.h` of ONEcode, in `ae38ddc-on-fastga-bd3d794.patch` | 69938d032a273481e4afd1a2e86d386f | 2e3cbdbc6a7c4692862a34bd5e854dcf |

FASTGA's ONElib copy is older than ONEcode b06bbf5: for example `vcAddToTable(OneCodec *vc, int len, ...)` takes `int` in FASTGA and `I64` in ONEcode, and ONEcode has list lengths over 2G and other changes. So we did not drop ONEcode's whole ONElib into FASTGA. We applied only Richard's diff. Of its 19 hunks, 3 failed to apply: 2 edit "Last edited" header comments and 1 changes a prototype in a comment block, which we fixed by hand. `00-build.sh` checks that the code lines c changes are exactly the ones ae38ddc changes, apart from that `int`/`I64` context. Richard's diff also brings his other fixes: the `oneFinalizeCounts` header for a master that wrote no lines, `qsort_r` in place of the global `HIST`, and atomic `myalloc` counters.

For the reproducer (the C program in the PR #7 body, `repro.c`; 8 threads write STRING lists) we used ONEcode's own ONElib: o1 = b06bbf5 (racy, ONElib.c b3097897aacca9c5711d2876d407c6f1), o2 = PR #7 head d4aa3e4 (ours, 4c47af8623b3d9d6b6fae0ee0348c43d), o3 = ae38ddc (Richard, 0d150ed9b3856470b0ed78ab0620b5c0). `repro.c` only adds `#ifndef` guards so we could build `repro32` (32 threads x 500,000 lines) and `repro32L` (32 x 5,000,000) with `-D`.

Binary md5s: `results/md5.tux08.txt` (tux08 builds, gcc 12.2.0) and `logs/tsan.log` (octopus01 TSan builds, gcc 8.3.0).

## Inputs

The 2026-12-04 inputs were deleted with lambda01 `debug-align` on 2026-12-05, so we rebuilt them as they were made then (from the session transcript).
- `y9.fa`: haplotypes S288C#0 ABA#0 AIC#0 AIS#1 APG#0 ASG#0 AVB#0 CIH#1 CR85#0 taken from lambda01 `input/yeast.fa` (sha256 634ac5b5...) in .fai order, 183 contigs, 108,268,451 bp (same as notes/memory.md), md5 649ff667d4b23c36b3bd0db2b6407786. Then we split it per haplotype into `AIC_0.fa` and `ASG_0.fa`.
- We built each `.1gdb` with `FAtoGDB`, aligned with `FastGA -1:x.1aln -T32` (variant b, default parameters) and converted with `ALNtoPAF -x -T8`.
- `aic_asg.paf` (AIC#0 vs ASG#0): 2,698 records, md5 c6cdf869cf51687d229e7b4a49b52142. `y9.paf` (9 haplotypes all vs all): 31,975 records, md5 add27f0d1f9e56dcebefc4c4b5c5a1f8. Both record counts equal the 2026-12-04 counts (2,698 and 31,975).
- Timing only: `y9x8.paf` and `y9x32.paf` are `y9.paf` 8 and 32 times (255,800 and 1,023,200 records).

The command under test is the one from 2026-12-04: `PAFtoALN -T8 OUT AIC_0.1gdb ASG_0.1gdb` (reads `OUT.paf`) and `PAFtoALN -T8 OUT y9.1gdb y9.1gdb`.

## Commands

```
# tux08 (all tux hosts: Debian 12, AMD EPYC 9274F, 2 x 24 cores, SMT; no zlib headers, so 00-build.sh uses the conda zlib 1.2.13 headers with the system libz.so.1)
W=/scratch/guarracino/tmp/impg-paper/onelib-race exp/00-build.sh > build.log 2>&1
HOST=tux08 experiments/onelib-codec-race/01-input.sh > 01-input.log 2>&1     # from the laptop: streams y9.fa lambda01 -> tux08, FastGA on tux08
# bin/ and in/ copied to tux06, tux07, tux09 with rsync
exp/02-correct.sh a   # tux06        exp/02-correct.sh b   # tux07        exp/02-correct.sh c   # tux09
exp/03-asan.sh        # tux06, after 02-correct.sh a
W=/tmp/impg-paper/onelib-race exp/03b-tsan.sh   # octopus01 (sources and inputs copied from tux08)
exp/04-time.sh; exp/05-perf.sh                  # tux08, one after the other, nothing else running
```

TSan runs on octopus01 (AMD EPYC 7402P, Debian 10, gcc 8.3.0) because gcc 12's ThreadSanitizer stopped on the tux hosts with "FATAL: ThreadSanitizer: unexpected memory mapping 0x8000...", also under `setarch -R`.

## Results

Times in MST. Correctness ran 2026-12-13 08:59-09:06, timing 09:08-09:13, perf 09:15.

### Correctness (`results/correct.tsv`, one row per run)

The md5 columns are the sorted `.1aln` records (`ONEview`, lines `!` and `<` dropped) and the sorted `ALNtoPAF -x -T1` round trip.

| variant | case | -T1 runs | -T8 failed / runs | -T32 failed / runs | md5 of every successful run |
|---|---|---|---|---|---|
| a racy | aic_asg | 3, 0 failed | 4 / 80 (all abort 134 "corrupted double-linked list") | 0 / 20 | 3ad5cfa4f95c, round trip eb3efecb9404 |
| a racy | y9 | 3, 0 failed | 4 / 80 (2 abort 134 "corrupted double-linked list", 2 segfault 139) | 2 / 20 (abort 134 "malloc(): unsorted double linked list corrupted") | 9e5eeeca850b, round trip da06ace5bc9b |
| b ours | aic_asg | 3, 0 failed | 0 / 80 | 0 / 20 | 3ad5cfa4f95c, eb3efecb9404 |
| b ours | y9 | 3, 0 failed | 0 / 80 | 0 / 20 | 9e5eeeca850b, da06ace5bc9b |
| c Richard | aic_asg | 3, 0 failed | 0 / 80 | 0 / 20 | 3ad5cfa4f95c, eb3efecb9404 |
| c Richard | y9 | 3, 0 failed | 0 / 80 | 0 / 20 | 9e5eeeca850b, da06ace5bc9b |

Across the 4 -T8 and -T32 cells, a failed 10 of 200 runs, b 0 of 200 and c 0 of 200. Every successful run of every variant at -T1, -T8 and -T32 gives the same output per case. During timing on tux08, a failed 1 more time, in 1 of 10 `y9x32 -T32` runs.

### AddressSanitizer (`results/asan.tsv`, tux06, -T8)

| binary | runs with errors / runs |
|---|---|
| PAFtoALN c, aic_asg | 0 / 20 |
| PAFtoALN c, y9 | 0 / 20 |
| PAFtoALN a, aic_asg (positive control) | 1 / 20: heap-use-after-free in vcAddToTable ONElib.c:2996, from oneWriteLine:2483 |
| PAFtoALN a, y9 | 0 / 20 |
| repro o1, o2, o3 | 0 / 20 each |

### ThreadSanitizer (`results/tsan.tsv`, octopus01, 3 runs each)

| binary | warnings per run | ONElib frames in the warnings |
|---|---|---|
| repro o1 b06bbf5 | 22, 23, 23 | codec: vcAddToTable 2997-2999, vcAddHistogram 3010-3014, oneWriteLine 2432, 2483, 2485, 2510, 2520-2525; plus myalloc 4203-4204 |
| repro o2 ours | 9, 10, 9 | myalloc 4203-4204 only (allocation statistics counters) |
| repro o3 Richard | 0, 0, 0 | none |
| PAFtoALN a -T8, aic_asg | 35, 42, 29 | codec: vcAddToTable, vcAddHistogram, vcCreateCodec, vcEncode, oneWriteLine; plus myalloc |
| PAFtoALN a -T8, y9 | 44, 49, 46 | same as above |
| PAFtoALN b -T8, aic_asg / y9 | 4 / 6 per run | myalloc 4199-4200 only |
| PAFtoALN c -T8, aic_asg / y9 | 0 / 0 | none |

The other frames in the column (pthread_create, malloc, calloc, pthread_mutex_lock) come from the "thread created at" and "heap block allocated by" sections of each warning. Our PR #7 body reported 16 and 4 warnings on the reproducer, measured on lambda01 with a different gcc. Here we got 22-23 and 9-10 with gcc 8.3.0. With both compilers, the only warnings left after our fix are on the `myalloc` counters, which ae38ddc makes atomic.

### Time and memory (`results/time.tsv`, `results/time.summary.tsv`, tux08)

tux08 was idle before we started (load 0.12, only the mfschunkserver daemon at 7.6% CPU). Rounds interleave the variants. Threads are pinned with `taskset`: 8 threads on cpus 0-7, 32 threads on cpus 0-15,24-39 (32 physical cores on both sockets). The table gives medians. Wall time comes from `date +%s%N`, user time and peak RSS from `/usr/bin/time`, which has a 10 ms resolution.

| bench | threads | runs | a racy wall / user / RSS | b ours | c Richard |
|---|---|---|---|---|---|
| PAFtoALN aic_asg | 8 | 10 | 0.0106 s / 0.00 s / 11.4 MB (0 failed) | 0.0109 / 0.00 / 10.9 | 0.0109 / 0.00 / 11.9 |
| PAFtoALN aic_asg | 32 | 10 | 0.0190 / 0.01 / 36.5 | 0.0192 / 0.01 / 36.7 | 0.0200 / 0.00 / 37.6 |
| PAFtoALN y9 | 8 | 10 | 0.0667 / 0.275 / 14.8 | 0.0534 / 0.270 / 15.6 | 0.0590 / 0.260 / 14.9 |
| PAFtoALN y9 | 32 | 10 | 0.0762 / 0.275 / 46.1 | 0.0725 / 0.280 / 46.7 | 0.0738 / 0.285 / 45.6 |
| PAFtoALN y9x8 | 8 | 10 | 0.3278 / 2.18 / 26.9 | 0.3321 / 2.17 / 27.4 | 0.3337 / 2.17 / 27.3 |
| PAFtoALN y9x8 | 32 | 10 | 0.1856 / 2.235 / 55.5 | 0.1842 / 2.235 / 55.8 | 0.1891 / 2.25 / 55.4 |
| PAFtoALN y9x32 | 8 | 10 | 1.2567 / 8.695 / 57.7 | 1.2698 / 8.73 / 58.0 | 1.2608 / 8.685 / 57.4 |
| PAFtoALN y9x32 | 32 | 10 | 0.5758 / 8.92 / 85.9 (1 failed) | 0.5724 / 8.985 / 86.1 | 0.5779 / 8.93 / 87.2 |
| repro (PR body) | 8 | 15 | 0.0384 / 0.05 / 9.6 (o1) | 0.0364 / 0.04 / 9.5 (o2) | 0.0402 / 0.05 / 9.9 (o3) |
| repro32 | 32 | 15 | 0.4629 / 2.02 / 32.0 | 0.4711 / 2.04 / 32.1 | 0.4503 / 2.03 / 32.2 |
| repro32L | 32 | 15 | 3.7924 / 20.29 / 32.1 | 3.8015 / 20.32 / 32.1 | 3.6322 / 20.32 / 32.2 |

b and c differ by at most 0.0056 s on PAFtoALN at every size: y9x32 -T32 0.5724 s (b) vs 0.5779 s (c), and -T8 1.2698 s vs 1.2608 s. Each of these gaps is smaller than the interquartile range of its own runs, which is 0.0128 s for b and 0.0149 s for c at y9x32 -T32. repro32L has the largest gap, 3.8015 s (o2) vs 3.6322 s (o3). But its runs spread from 2.40 to 4.64 s (o2) and from 3.36 to 4.07 s (o3), user time is the same (20.32 s vs 20.32 s), and the racy o1 takes 3.7924 s. So the gap is noise in writing the output file, not lock cost.

### perf (`results/perf.tsv`, tux08, `perf stat -r 5` and `perf record -g`, same pinning)

| bench | variant | task-clock (ms) | context switches | samples in pthread_mutex / lll_lock / futex | top symbols |
|---|---|---|---|---|---|
| repro32L | o1 racy | 23,027 | 3,898 | 0.00% | _IO_file_xsputn 21.5%, _IO_fwrite 18.1%, vcEncode 16.2%, writer 15.4% |
| repro32L | o2 ours | 23,082 | 3,961 | 0.00% | _IO_file_xsputn 22.0%, _IO_fwrite 18.1%, vcEncode 16.4%, writer 14.1% |
| repro32L | o3 Richard | 23,149 | 4,019 | 0.00% | _IO_file_xsputn 23.7%, _IO_fwrite 18.7%, vcEncode 15.9%, writer 12.4% |
| PAFtoALN y9x32 -T32 | b ours | 9,228 | 1,330 | 0.00% | gen_1aln 71.3%, oneWriteLine 7.7%, vcEncode 6.7% |
| PAFtoALN y9x32 -T32 | c Richard | 9,223 | 1,957 | 0.00% | gen_1aln 71.9%, oneWriteLine 7.8%, vcEncode 6.2% |

The lock in our fix is not measurable. Its share of perf samples rounds to 0.00%, and CPU time differs by 5 ms of 9.2 s (PAFtoALN) and 67 ms of 23.1 s (repro32L, where the racy version is also within 122 ms). We expected this from the code. Our lock sits in the branch that writes a list uncompressed (fork 7d8b5e0 ONElib.c, `else` at line 2477, lock at line 2491). Once the shared codec is built, each line takes the `vcEncode` branch instead. Training stops after 100,000 bytes, divided by 3 x threads for each worker (line 1913). So each thread takes the lock only for its first few kilobytes of list data, not for the whole run. Most of the time goes to stdio writes and `vcEncode` in the reproducer, and to `gen_1aln` (PAF parsing and trace-point computation) in PAFtoALN. Profile class: compute and output bound, not lock bound.

## Files

`results/`: correct.tsv, asan.tsv, tsan.tsv, time.tsv, time.summary.tsv, perf.tsv, md5.tux08.txt. `logs/`: the `set -x` log of every step. Large files stay on the hosts: tux08:/scratch/guarracino/tmp/impg-paper/onelib-race (sources, binaries, inputs including y9x32.paf of 1.6 GB, perf data), tux06, tux07 and tux09 under the same path (binaries, inputs, per-run outputs), and octopus01:/tmp/impg-paper/onelib-race (TSan build and outputs).

## Adopting ae38ddc in the fork (2026-12-13)

The user chose Richard's fix (c) for the FASTGA fork. Branch `onelib-ae38ddc` of AndreaGuarracino/FASTGA, commit d062fba (one commit on 7d8b5e0): reverts c178fc3 and applies `ae38ddc-on-fastga-bd3d794.patch`. PR https://github.com/AndreaGuarracino/FASTGA/pull/14 (not merged). The fork runs no GitHub Actions (0 workflow runs, also for PR #13), so it has no CI result. fastga-rs bump: https://github.com/pangenome/fastga-rs/pull/35 (not merged).

- `06-pr-build.sh d062fba` (tux08, 09:24 MST): b = 7d8b5e0 and pr = d062fba differ only in ONElib.c and ONElib.h. pr ONElib.c 69938d032a273481e4afd1a2e86d386f and ONElib.h 2e3cbdbc6a7c4692862a34bd5e854dcf, equal to c. All 6 pr binaries have the md5 of the c binaries and all 6 b binaries the md5 of the b binaries in `results/md5.tux08.txt` (`results/pr-md5.tux08.txt`).
- `01-input.sh` with `W=.../onelib-pr` rebuilt the inputs, md5 equal to the Inputs section (y9.fa 649ff667, aic_asg.paf c6cdf869, y9.paf add27f0d).
- `02-correct.sh pr` and `02-correct.sh b` (tux08, at the same time, `results/pr-correct.tsv`): pr failed 0 of 160 -T8 runs, 0 of 40 -T32 runs and 0 of 6 -T1 runs. b failed 0 of 160, 0 of 40 and 0 of 6. Every run gives 3ad5cfa4f95c / eb3efecb9404 (aic_asg) and 9e5eeeca850b / da06ace5bc9b (y9), the same as the Correctness table.
- `07-fastga-e2e.sh` (tux08, `results/pr-e2e.tsv`): FastGA -T32, AIC_0 vs ASG_0 (2,698 records) and y9 vs y9 (31,975 records), as .1aln, its ALNtoPAF round trip and -pafx. b and pr give the same md5 in all 6 comparisons. Wall time 1.25 s vs 1.26 s (aic_asg .1aln) and 5.53 s vs 5.53 s (y9 .1aln).
- `08-fastga-rs.sh deps/fastga-onelib-ae38ddc main` (tux07, cargo 1.96.0): `cargo test --release -- --test-threads=1` passed 75, failed 0 on the bump branch and 75, 0 on main 5a20e21 (`logs/fastga-rs.*.test.log`).

fastga-rs links ONElib from onecode-rs e535096, which carries our c178fc3, and compiles FastGA.c and the other C files against FASTGA's ONElib.h. After the bump the two headers differ in the tail of OneInfo (`listShared` added) and OneFile (`fieldLock` removed). No C file outside ONElib.c in FASTGA or fastga-rs reads those fields (grep of `listTack`, `listShared`, `fieldLock`, `listLock`, `tempReadFiles`, `sizeof(OneFile)`, `sizeof(OneInfo)`).

## ae38ddc in onecode-rs, fastga-rs, sweepga and impg (2026-12-16)

Times in CET. Four PRs, none merged: onecode-rs https://github.com/pangenome/onecode-rs/pull/10 (2ffccd5), fastga-rs https://github.com/pangenome/fastga-rs/pull/36 (6ee020e), sweepga https://github.com/pangenome/sweepga/pull/71 (6feb882), impg https://github.com/pangenome/impg/pull/441 (f22c403).

- onecode-rs ONElib is newer ONEcode code than FASTGA's copy (upstream 2e0b35a: I64 list lengths and more), so its md5 cannot equal the FASTGA fork 55a1959 files. `12-onelib-md5.sh` (git only, `logs/onelib-md5.log`) shows instead: the PR's `ONElib.h` equals ONEcode ae38ddc (f29af0397b9a88c4206aaf84cf6f2960), the PR's `ONElib.c` (020624946ebc741769291e5c25257ef9) is ae38ddc plus the two patches we keep (TMPDIR/TMP/TEMP fallback, `_Static_assert`), and the 110 lines that differ between FASTGA and ONEcode are the same before (FASTGA bd3d794 vs ONEcode b06bbf5) and after ae38ddc (FASTGA 55a1959 vs ONEcode ae38ddc), apart from 1 "Last edited" comment. So both copies carry the same ae38ddc change. ae38ddc replaces our other two patches (thread-local HIST by `qsort_r`, thread-local myalloc counters by atomic ones).
- FASTGA 55a1959 `ONElib.h` and the PR's `ONElib.h` now differ only in 2 comment lines and the `oneProvenanceCount` macro, so `OneInfo` and `OneFile` have the same layout in both. Before, onecode-rs had no `listShared` and an extra `fieldLock`.
- `09-onecode-rs-bindings.sh` (lambda01, bindgen 0.70.1, libclang 18, `logs/onecode-rs-bindings.log`): regenerating on main reproduces main's `src/bindings.rs` byte for byte (8783ca18), so the PR's regenerated bindings (f0bb1e66) come from the same setup. They add `OneInfo.listShared` (size 288 -> 296 bytes) and drop `OneFile.fieldLock` (4280 -> 4240 bytes).
- `10-cargo-test.sh` (tux09, cargo 1.96.0, gcc 12.2.0): onecode-rs passed 28, failed 0 on main 238658e and on the PR (`logs/onecode-rs.test.log`). fastga-rs PR passed 75, failed 0 (`logs/fastga-rs.onecode-bump.test.log`), as main did on 2026-12-13.
- Cargo.lock changes only the bumped crates: fastga-rs 1 line (onecode), sweepga 2 lines (onecode, fastga-rs), impg 3 lines (onecode, fastga-rs, sweepga). fastga-rs and sweepga also had to move, because two onecode-rs revisions in one build would link two copies of ONElib.
- `11-impg-race.sh build deps/onecode-ae38ddc` (octopus01, because the tux hosts have no cmake for wfmash-rs, `logs/impg-build.log`): impg f22c403 with fastga-rs 6ee020e (deps/fastga ONElib.c 69938d03, .h 2e3cbdbc) and onecode-rs 2ffccd5 (ONElib.c 02062494, .h f29af039). Its PAFtoALN has md5 181e33d2e8478b944c4d14b48dfa8c39.
- `11-impg-race.sh race` (tux09, 16:48-16:55, `results/impg-correct.tsv`, inputs rebuilt by `01-input.sh` with md5 equal to the Inputs section): the impg PAFtoALN failed 0 of 160 -T8 runs, 0 of 40 -T32 runs and 0 of 6 -T1 runs. Every run gives 3ad5cfa4f95c / eb3efecb9404 (aic_asg) and 9e5eeeca850b / da06ace5bc9b (y9), the same as the Correctness table, where the racy ONElib failed 8 of 160 -T8 runs.
- `13-impg-test.sh` (octopus01, `cargo test --release --no-fail-fast` of the same impg build, `logs/impg.octopus01.test.log`): 1044 passed, 3 failed. The 3 failures are the `test_local_compression_testbed` controls, which `scripts/local_compression_testbed.py` skips ("optional_control_unavailable") because octopus01 has no `/usr/bin/time`. In the PR CI job on ubuntu-latest they pass, and that job passed 1047, failed 0.
