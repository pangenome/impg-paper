# Why `impg query -o gfa -t 8` builds different graphs from the same input (2026-12-21)

The problem: the r464 genotype pilot (`genotype-human/89-rerun464.sh`, impg main 9d150ec) gave 0 of 326 region graphs with the r461 md5, while the holdout graphs had the r461 md5 in 326 of 326 regions.
Example: NDUFAF1 (chr15_41380371_41402519) has 810 nodes in the r461 pilot graph and 800 in the r464 pilot graph, and 695 nodes with the same md5 (26c509ede5bf) in both holdout graphs (`tables/kept.chr15_41380371_41402519.tsv`).

## Which command built the pilot graphs
`89-rerun464.sh` line 28 (pilot mode) sets `DET=""`, so `54-holdout-run.sh` line 125-126 runs `impg query ... -o gfa -t 8` without `--deterministic`. The holdout keeps the default `DET=--deterministic` (`54-holdout-run.sh` line 25). `81-rerun461.sh` line 44 does the same for r461.
impg#454 (32933b8, deterministic sort by default) was reverted by impg#455 (6f7c8d3, 2026-12-18, user decision: Hogwild default, `--deterministic` opt-in, the paper passes `--deterministic`). So on 9d150ec the default sort is Hogwild:
- `src/main.rs:2045-2048` `--deterministic` is an opt-in flag of `CommonOpts`, `src/main.rs:11267` stores it with `set_deterministic_sort`.
- `src/graph.rs:978-979` the flag defaults to false, `src/graph.rs:1028` passes it to gfasort, and gfasort a46516f `src/sgd.rs:494` runs the deterministic SGD only when threads <= 1 or the flag is set, otherwise Hogwild.
- Every graph sort goes through `sort_gfa_pipeline` (`src/graph.rs:992`): `query -o gfa`, `graph`, `partition`, `genotype cos` with its own graph build, and `crush` call `initialize_threads_and_log`, so all follow the same flag. `genome-infer` and `normalize-self-loops` do not call it, and neither sorts a graph.

## Runs
Host lambda01, cores 64-127 only, impg 9d150ec (`bin-main` = the r464 build, md5 9581a200; `bin-dump` = 9d150ec + `stage-dump.patch`, prototype only, writes the GFA after each stage, plus `--debug-dir` for the FastGA PAF, the filtered PAF and the combined FASTA). Inputs: the lambda01 copy of the fair-run inputs (COSIGT minimap2 PAF of chr15, partition FASTA, GRCh38, Flagger BED), the pilot command of `54-holdout-run.sh` (FastGA default). Scripts: `01-build.sh`, `02-run.sh all`, `03-summary.sh`. Work dir `lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/query-determinism/`.
Regions: chr15_41380371_41402519 (22 kb, NDUFAF1) and chr15_50423949_50528877 (105 kb). Stage-dump runs: 3 default (Hogwild), 3 `--deterministic`, 1 `-t 1`, at once, 8 cores each. Timed runs: default and `--deterministic` alternated, 3 each, alone on cores 64-71.

## Results (`tables/final.tsv`, `tables/stages.tsv`)
| region | default `-t 8`: distinct md5 of 6 runs (nodes) | `--deterministic` `-t 8`: distinct md5 of 6 runs | `-t 1` |
|---|---|---|---|
| chr15_41380371_41402519 | 6 (810, 791, 798, 798, 803, 798) | 1 (695, 26c509ede5bf) | 26c509ede5bf |
| chr15_50423949_50528877 | 6 (2567, 2586, 2561, 2577, 2577, 2580) | 1 (2543, e184014e6629) | e184014e6629 |

Stages over the 3 default runs: raw FastGA PAF, filtered PAF, combined FASTA and the seqwish GFA have 1 md5 in both regions; the first stage with 3 md5 is `01-presmooth-sort` (the Hogwild sort before smoothing), and every later stage differs (pass-700 POA blocks on the 22 kb region: 1223, 1653, 1342 nodes, against 1740 in every deterministic run).
Over the 3 `--deterministic` runs every stage has 1 md5, equal to the `-t 1` run. The seqwish GFA has 1 md5 over all 6 dump runs of each region (`tables/stages.hog_vs_det.tsv`).
The 9d150ec `--deterministic` graph of NDUFAF1 equals the r461 and r464 holdout graphs (26c509ede5bf).

## Cost of `--deterministic` (`tables/runs.tsv`, timed runs)
Wall s, 3 runs: 22 kb default 10.60, 16.88, 19.83 vs `--deterministic` 13.62, 18.71, 20.06; 105 kb default 41.38, 55.17, 59.47 vs 42.57, 47.15, 140.38. CPU s mean: 22 kb 64.34 vs 73.12, 105 kb 293.11 vs 291.27. The run-to-run spread is larger than the difference, so these 12 runs do not measure the cost. The 326-region measurement of 2026-12-18 (tux05, impg#455 body, `genotype-human` README "Cost of `--deterministic`") gives +8.4% wall-sum (4.230 vs 3.903 h) and +15.0% CPU (22.370 vs 19.453 h).

## Fix
No impg change: impg already gives byte-identical graphs with `--deterministic`. The pilot of `89-rerun464.sh` (line 28) and `81-rerun461.sh` (line 44) sets `DET=""` on purpose, to repeat the fair run's Hogwild sort. Removing `DET=""` there makes the pilot graphs reproducible (3 of 3 identical md5 per region above).
