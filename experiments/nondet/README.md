# Rerun determinism of `impg query -o gfa` (2026-12-18)

The problem: the same `impg query -o gfa -t 8` command gave region graphs with different node counts on reruns (fair run, chr15_41380371_41402519: 819, 926, 834 nodes).

The command is the impg region graph of `experiments/genotype-human/32-fair.sh` (tool `impg`, line 92): COSIGT's minimap2 PAF and impg index, `--no-merge --exclude-bed flagger_blacklist.bed --pair-merge 200000 --span-flanks 1000`, the chromosome's assemblies plus GRCh38, default pggb engine (FastGA, sweepga filter, seqwish, 1D sort, smoothing passes of 700 and 1100 bp, gfaffix, self-loop normalization, unchop, final sort).

## Setup
- Host: octopus06 (AMD EPYC 7402P, 48 CPUs, idle), work dir `octopus06:/scratch/guarracino/tmp/impg-paper/nondet/`.
- impg origin/main cab6e47 (#450), built on octopus01 with `01-build.sh` (octopus06 has no libclang or zlib headers): `bin-main`. Build `bin-dump` = cab6e47 plus `stage-dump.patch` (prototype only, not pushed): with `IMPG_STAGE_DUMP=DIR` it writes the GFA after each stage.
- Inputs copied from lambda01 (`genotype-human/cosigt-run/results/minimap2/chr1{5,6}/*.paf.gz`, `partitions/chr1{5,6}.fa.gz`, `graph-ref/chr1{5,6}.grch38.fa.gz`, Flagger BED); impg indexes rebuilt with cab6e47.
- Regions: chr15_41380371_41402519 (22 kb), chr15_50423949_50528877 (105 kb), chr16_70701860_71230722 (529 kb).
- `02-run.sh all`: 5 runs each of `-t 8` (`t8`) and `-t 8 --deterministic` (`det`), alternated, alone on CPUs 0-3,24-27; 5 stage-dump runs each (`dump.t8`, `dump.det`) on CPUs 6-9,30-33; 15 `-t 1` runs at once on CPUs 12-23,36-47. `02-run.sh dbg`: 5 `-t 8 --deterministic --debug-dir` runs on the 22 kb region (FastGA raw PAF, sweepga-filtered PAF). Time and peak RSS with `gtime.py` (octopus06 has no GNU time).
- `04-sortbench.sh`: gfasort 1023568 (impg's pin) `-p Ygs` alone on the final GFA of `det.1`, 3 runs each of Hogwild `-t 8`, `-t 8 --deterministic`, `-t 1`, CPUs 0-3,24-27.
- `03-summary.sh` prints `summary.txt` from `stats.tsv` (one row per run: setting, region, GFA md5, S lines, L lines, wall s, user s, sys s, peak RSS KiB).

## Distinct final GFAs over 5 runs
| region | `-t 8` distinct md5 (nodes) | `-t 8 --deterministic` | `-t 1` | `--deterministic` md5 = `-t 1` md5 |
|---|---|---|---|---|
| chr15_41380371_41402519 | 5 (817, 870, 818, 832, 846) | 1 (712) | 1 (712) | yes (3bfa88238404) |
| chr15_50423949_50528877 | 5 (2673, 2648, 2648, 2661, 2682) | 1 (2712) | 1 (2712) | yes (d71bc7dff85f) |
| chr16_70701860_71230722 | 5 (8040, 8072, 8062, 8046, 8040) | 1 (8132) | 1 (8132) | yes (ca07945f7ed1) |

The stage-dump runs agree: `dump.t8` 5 distinct per region (22 kb: 870, 804, 705, 879, 801 nodes), `dump.det` 1 per region, same md5 as `det` and `t1`.

## First differing stage
Stage md5 over the 5 `dump.t8` runs, per region: `00-seqwish` 1 distinct in all 3 regions, `01-presmooth-sort` 3 to 5 distinct, and every later stage differs.
Over the 10 dump runs (5 `-t 8` + 5 `--deterministic`), `00-seqwish` has 1 md5 per region: FastGA, the sweepga filter and seqwish give the same graph at `-t 8` with or without `--deterministic`.
Over the 5 `dump.det` runs every stage has 1 md5 per region: the pass-700 and pass-1100 POA block GFAs, the laced graphs, gfaffix, self-loop normalization, unchop and the final sort.
Over the 5 `dbg` runs (22 kb region), raw FastGA PAF, filtered PAF and the combined FASTA have 1 md5 each, byte for byte (`dbg-paf-md5.txt`).

The first differing stage is the 1D sort before smoothing: `sort_gfa` (src/graph.rs:988, `sort_gfa_pipeline` 992-1075) runs gfasort's path SGD, which at more than 1 thread without `--deterministic` is Hogwild (gfasort 1023568 `src/sgd.rs:490-496` chooses it, workers 680-845 apply unsynchronized updates to shared positions, a checker thread that sleeps 1 ms ends each iteration, so the update count and interleaving change from run to run).
The node order changes, so the smoothing blocks change (`smoothable_blocks`, src/smooth.rs:744, walks the nodes in sorted order and cuts blocks there), so the POA graphs change: on the 22 kb region the pass-700 block graphs have 2930, 3519 and 1888 nodes in 3 `-t 8` runs and 1676 in every `--deterministic` run.
The same Hogwild sort runs again at the start of the second smoothing pass (src/smooth.rs:314) and at the end (`normalize_and_sort`, src/graph.rs:947-951).

## Cost of `--deterministic`
Whole query, mean of 5 runs, `-t 8` vs `-t 8 --deterministic` (same CPUs): 22 kb 26.8 vs 27.0 s wall, 162.8 vs 170.8 CPU s, 799,268 vs 765,712 KiB peak; 105 kb 137.2 vs 141.4 s, 988.1 vs 1007.8 CPU s, 1,031,816 vs 1,001,120 KiB; 529 kb 711.0 vs 709.5 s, 5222.8 vs 5259.0 CPU s, 2,698,268 vs 2,779,632 KiB.
The sort alone (`sortbench.tsv`, wall s / sys s, 3 runs): 22 kb Hogwild 0.24-0.31 / 0.00, deterministic 0.45-0.55 / 0.40-0.65, `-t 1` 1.05-1.08; 105 kb 0.54-0.59 / 0.00-0.01, 0.97-1.21 / 0.83-1.09, 2.33-2.39; 529 kb 1.54-1.63 / 0.02, 3.18-3.69 / 2.63-3.29, 7.89-8.13.
Hogwild sorts give a different md5 in each of the 3 runs, deterministic and `-t 1` give one md5 per region, equal to each other.
The deterministic sort takes 2.0 to 2.2 times the Hogwild wall time, about 2 s more per sort on the 529 kb graph, 3 sorts per query, under 1% of the 710 s query; wall differences between whole queries come from the different smoothing work of each layout.
Why it is slower: `path_linear_sgd_deterministic` (sgd.rs:260-488) splits each iteration into batches of max(nodes / 64, 1024) updates, each batch is 2 rayon parallel loops (64 chunks of about 16 updates, then 64 node buckets), so a 100-iteration sort makes thousands of short parallel regions whose idle threads spin; that spin is the sys time (0.4 to 3.3 s vs 0.0).
Batches sized to keep each chunk busy (for example at least 64 x 1024 updates) would cut those barriers; the layout stays thread-independent but changes, so it needs a quality check. Not tried.

## Side observation, not investigated
`-t 1` peak RSS is higher than `-t 8`: 105 kb 4,055,544 vs 1,031,816 KiB, 529 kb 19,670,548 vs 2,698,268 KiB (15 `-t 1` runs ran at once, but RSS is per process). Cause unknown.
