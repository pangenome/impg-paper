# Benchmark harness

Small, tested pieces that every number in the paper goes through. Each script
takes a fixed seed and refuses input it cannot answer honestly, so a run cannot
quietly produce a number that looks fine.

Python 3 standard library only. No dependencies to install.

## Scripts

| Script | What it does |
| --- | --- |
| `sample_regions.py` | Draws fixed-size regions from a `.fai` with an explicit seed. Never runs past the end of a sequence, never draws a region shorter than impg's minimum, and round-robins over the sequences so one long chromosome cannot take the whole sample. |
| `run_timed.py` | Runs one command under `/usr/bin/time -v` and writes a JSON record: wall time from a monotonic clock, peak RSS, user and system time, exit code, stdout and stderr line counts, and the `sha256` of the executable that ran. |
| `audit_exactly_once.py` | Checks a partition BED against the `.fai`: uncovered bp and double-owned bp, per sequence, plus the largest partitions. Exit status 1 when the cover is not exact. |

## Why the extra fields

`executable_sha256` exists because a rebuild between two runs changes the
measurement with no visible difference in the command line. On 2026-11-08 the
release binary was rebuilt at least five times in one session, so a benchmark
without the hash is not reproducible.

`wall_seconds` comes from `time.monotonic()` and not from `time -v`: `-v`
reports hundredths, which shows `0.00` for anything quick.

## Usage

```bash
# 28 windows of 2 kb, always the same ones
python3 sample_regions.py assembly.fa.fai --length 2000 --count 28 --seed 7 > regions.bed

# time one query and keep everything
python3 run_timed.py out/q1.json -- impg query -a idx.impg -b regions.bed -d 1000 -o bed

# check that a partition cover owns every base exactly once
python3 audit_exactly_once.py assembly.fa.fai partitions.bed --per-partition --json out/audit.json
```

## Tests

```bash
python3 experiments/benchmark-harness/tests/run_tests.py
```

19 tests on toy data where the answer is known by hand: the same seed gives the
same regions, a region never leaves its sequence, a gap of 20 bp is reported as
20 bp, a double owner of 10 bp is reported as 10 bp, a failing command keeps its
exit code, and the command's stderr does not mix with the time report.

## Still to add

These were in the plan and are not here yet, because each needs its own data
decision:

- `subset_pairs.py`: pick a pair subset from a PAF by pair rule.
- `bp_metrics.py`: block-length and identity summaries over a graph.
- `compare_classes.py`: compare two classifications of the same intervals.
- `chunk_paths_to_bed.py` and `locus_depth.py`: per-locus depth from a GFA.
