# genotype-cos-mask

Question: which graph nodes should `impg genotype cos` leave out of the cosine, so that its graph path calls the right haplotype pair more often, without the failure of COSIGT's coverage-outlier mask that removes every node separating the haplotypes in 114 of the 326 human impg region graphs (experiments/genotype-human)?
User decision: 2026-12-12 (add a node mask to `genotype cos`, design and tune it on yeast only, then run it once on the human COSIGT pilot as the holdout).
The directory `experiments/genotype-mask/` already holds the 2026-12-11 experiment on the SYNG panel-shared mask, so this experiment lives here.

Work directory: `lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-cos-mask/` (scripts copied to `scripts/`).
Read only: `ci-tmp/genotype-genes` (yeast region graphs, GAFs and `proj_wq` projections of the graph path, impg 51866e0), `ci-tmp/genotype-check` (COSIGT 4b345e6 clone and containers, `genotype_score.py`), `ci-tmp/genotype-human` (human region graphs, recruited reads, COSIGT and `graph.cosigt` calls).
impg: experimental branch `exp/genotype-cos-mask` (local only, rules chosen by the environment variable `IMPG_COS_MASK`), final branch `feat/genotype-cos-node-mask`, pangenome/impg#437 (2c9ca15 + test fix 467f930, base main 22533b8).

## Target, fixed before the first attempt

Number: score A v2 of genotype-genes, the both-correct bp fraction over the scorable bp of the 1,053 all-gene regions (a no-call counts as wrong), averaged over 8 read sets (sim.2, sim.5, sim.10, sim.30, pos.AIS.10, pos.AIS.30, pos.S288C.10, pos.S288C.30).
Command: `01-yeast.sh NAME IMPG SPEC GUARD CORES` prints it (column `tuned_mean_8` of `03-summary.py`).
Yeast holdout: sra.AIS (real Illumina reads of AIS), never used to choose.
Human holdout: the genotype-human pilot (5 HPRC samples, 326 CMRG regions, 30X), run once with the final design.

## Scripts

| Script | What it does |
|---|---|
| `config.sh` | Paths shared by every script |
| `00-build.sh` | Builds an impg commit from a git bundle of the local worktree |
| `01-yeast.sh` | One yeast attempt: `genotype cos` on the 1,053 x 9 region graphs and projections, score A |
| `02-yeast-cosigt.sh` | COSIGT's genotyper (odgi, panplexity, coverage_outliers.r, gafpack, cosigt) on the same yeast impg graphs and GAFs, the yeast `graph.cosigt`; writes the masked node lists of panplexity and of COSIGT's final mask |
| `03-summary.py` | Score A v2 per read set, tuned mean, holdout, mask statistics |
| `04-attempts.sh` | Runs a list of attempts |
| `05-cosigt-mosaic.py` | COSIGT calls on impg graphs to mosaic rows |
| `06-vector-check.py` | impg's sample vector against gafpack's on the same graph and GAF |
| `07-mosaic.py` | genotype-genes `graph_to_mosaic.py` plus impg's NO_CALL row (#431) |
| `08-human.sh`, `10-human-all.sh` | Human holdout: bwa-mem2 + gfainject again (genotype-human deleted the GAFs), `impg project`, `genotype cos --node-mask none` and default |
| `09-score-human.py` | genotype-human `07-score.py` with the methods graph.base and graph.mask |
| `11-yeast-time.sh` | Runtime of `genotype cos` with and without the mask, yeast sim.30 |
| `12-human-tables.py` | Human tables: high-QV haplotypes, pairs of methods, step times |

## What COSIGT masks (cosigt 4b345e6, read in its source)

- `panplexity -t auto -k 16 -w 100 -d 100 --complexity linguistic` (`workflow/rules/odgi.smk` lines 41-72): along each path, the number of distinct 16-mers in every 100 bp window divided by 85, threshold Q1 - 1.5 IQR over all windows of all paths, low windows merged when within 100 bp, every node overlapping a low region masked.
- `coverage_outliers.r`: per node, the mean over paths of the path's visit count (`odgi paths -H`), kept when inside [Q1 - 1.5 IQR, Q3 + 1.5 IQR] of these means (R quantile type 7).
- cosigt (`cmd/cosigt/main.go` lines 34-73) drops masked nodes from both vectors of the cosine.

## Checks before tuning

- Baseline: impg 22533b8 without a mask gives the 51866e0 `impg_graph_wq` scores of genotype-genes exactly (sim.2 0.5620 to pos.S288C.30 0.9927).
- Sample vector: impg project `--weight-queries` length-normalized equals gafpack `--len-scale --weight-queries` in 450 of 450 region-samples (50 regions x 9 read sets, 0 nodes differ by more than 1e-6, `tables/yeast.vector_check.tsv`), so the genotypers differ only in the mask and in tie-breaking.
- My in-impg panplexity rule (`lowcx`) and COSIGT's own panplexity masks give identical scores (a10 and a11).
- impg with COSIGT's exact final mask (a09, tuned 0.6762) is close to COSIGT's genotyper itself on the same graphs (graph.cosigt, 0.6618).

## Attempts (yeast, `tables/yeast.attempts.tsv`)

Rules: `cosigt` = COSIGT's coverage-outlier fences; `upper:M` = upper fence only; `repeat:X` = nodes some path visits more than X times (X = 1 by default); `meanvisit:X` = nodes with mean visits per visiting path > X; `sampleup:M` = upper fence on sample coverage / mean path coverage; `lowcx` = panplexity; `file:` = a node list from COSIGT; guard = mask not applied when it leaves no separating node (from a12 on, also when it leaves no sample coverage).
Separating node = a node whose visit count is not the same in every candidate path.

| attempt | rule | tuned mean (8) | holdout sra.AIS | calls with nodes masked (of 9,471) | calls left without separating node | kept or dropped |
|---|---|---|---|---|---|---|
| cosigt.pggb | COSIGT published pipeline, PGGB graphs | 0.7395 | 0.7403 | - | - | comparator |
| graph.cosigt | COSIGT's genotyper on the impg graphs | 0.6618 | 0.6369 | - | - | comparator |
| a00 | none (22533b8) | 0.7620 | 0.7388 | 0 | 0 | baseline |
| a01 | cosigt | 0.6789 | 0.6389 | 4,329 | 1,350 | dropped |
| a02 | cosigt, guard | 0.7514 | 0.7373 | 4,329 | 1,350 (guard) | dropped |
| a03 | upper:1.5 | 0.7630 | 0.7388 | 1,188 | 0 | dropped (a05 higher) |
| a04 | upper:3 | 0.7630 | 0.7413 | 855 | 0 | dropped (a05 higher) |
| a05 | repeat | 0.7680 | 0.7448 | 2,052 | 0 | kept |
| a06 | meanvisit:1 | 0.7680 | 0.7448 | 2,052 | 0 | same calls as a05 |
| a07 | sampleup:1.5 | 0.7375 | 0.7289 | 9,288 | 0 | dropped |
| a08 | sampleup:3 | 0.7472 | 0.7344 | 8,302 | 0 | dropped |
| a09 | file: COSIGT's final mask | 0.6762 | 0.6374 | 7,882 | 1,359 | diagnostic |
| a10 | file: COSIGT's panplexity mask | 0.7582 | 0.7378 | 6,469 | 0 | diagnostic |
| a11 | lowcx | 0.7582 | 0.7378 | 6,469 | 0 | dropped |
| a12 | repeat, guard | 0.7680 | 0.7448 | 2,052 | 0 (guard once) | kept, final |
| a13 | repeat + upper:1.5 | 0.7675 | 0.7443 | 2,115 | 0 | dropped |
| a14 | repeat + lowcx | 0.7626 | 0.7483 | 6,820 | 0 | dropped (tuned lower) |
| a15 | repeat:2 | 0.7653 | 0.7433 | 918 | 0 | dropped |
| a16 | repeat + upper:3 | 0.7677 | 0.7458 | 2,115 | 0 | dropped |
| a17 | repeat + cosigt, guard | 0.7557 | 0.7428 | 5,139 | 1,359 (guard) | dropped |
| f00 | final branch, `--node-mask none` | 0.7620 | 0.7388 | - | - | equals a00 |
| f01 | final branch, default | 0.7680 | 0.7448 | - | - | equals a12 (same mosaics) |

On yeast, COSIGT's mask costs 8.3 points (0.7620 to 0.6789), and it leaves no separating node in 1,350 of 9,471 calls, the failure seen on human.
Without the guard, `repeat` turns 1 call into a NO_CALL (S288C#0#chrIV:527889-537889 in sim.2: 687 of 922 nodes masked, no sample coverage left); with the guard it scores all nodes there and warns.

## Final rule (pangenome/impg#437)

`impg genotype cos --node-mask repeat` (default; `--node-mask none` gives the previous calls): leave out of the cosine every node that at least one candidate path visits more than once, because reads from every copy of a collapsed repeat pile up on it.
The mask is not applied, with a warning, when it would leave no separating node or no sample coverage.
Output headers `#node_mask` and `#masked_nodes`.

## Yeast, before and after (score A v2, both haplotypes right, bp fraction)

| read set | impg 22533b8 | impg #437 | COSIGT published (PGGB) | COSIGT's genotyper on impg graphs |
|---|---|---|---|---|
| sim.2 | 0.5620 | 0.5662 | 0.5965 | 0.5020 |
| sim.5 | 0.5821 | 0.5854 | 0.5997 | 0.5278 |
| sim.10 | 0.5833 | 0.5913 | 0.6054 | 0.5445 |
| sim.30 | 0.6086 | 0.6124 | 0.6117 | 0.5585 |
| sra.AIS (holdout) | 0.7388 | 0.7448 | 0.7403 | 0.6369 |
| pos.AIS.10 | 0.8805 | 0.8971 | 0.8504 | 0.7369 |
| pos.AIS.30 | 0.8986 | 0.9131 | 0.8509 | 0.7485 |
| pos.S288C.10 | 0.9881 | 0.9868 | 0.9027 | 0.8361 |
| pos.S288C.30 | 0.9927 | 0.9913 | 0.8986 | 0.8402 |
| tuned mean (8) | 0.7620 | 0.7680 | 0.7395 | 0.6618 |

## Human holdout, run once with #437 (2026-12-12, 20:04 to 20:33 MST)

Same impg graphs, COSIGT's recruited reads realigned with the same commands, impg #437 for `project` and `cos`.
`graph.base` (`--node-mask none`) reproduces the genotype-human `graph` calls and QVs in 1,630 of 1,630 sample-regions.
Unit: one haplotype QV, high quality = QV > 33 (`tables/human.per_sample.tsv`, every call in `tables/human.score.tsv`).

| sample | COSIGT published | COSIGT's genotyper on impg graph | impg graph, no mask | impg graph, #437 mask |
|---|---|---|---|---|
| HG00438 | 630 of 646 (97.52%) | 486 (75.23%) | 413 (63.93%) | 568 (87.93%) |
| HG00621 | 624 of 650 (96.00%) | 408 (62.77%) | 417 (64.15%) | 568 (87.38%) |
| HG00673 | 621 of 652 (95.25%) | 380 (58.28%) | 412 (63.19%) | 577 (88.50%) |
| HG00733 | 626 of 650 (96.31%) | 378 (58.15%) | 422 (64.92%) | 567 (87.23%) |
| HG00735 | 612 of 648 (94.44%) | 360 (55.56%) | 377 (58.18%) | 555 (85.65%) |
| all | 3,113 of 3,246 (95.90%) | 2,012 (61.98%) | 2,041 (62.88%) | 2,835 (87.34%) |
| 212 regions where COSIGT's mask keeps a separating node | 2,014 of 2,106 (95.63%) | 1,617 (76.78%) | 1,294 (61.44%) | 1,804 (85.66%) |

For comparison, the SYNG default path of genotype-human: 2,664 of 3,246 (82.07%).
Sample-regions with both QVs > 33 (`tables/human.pairs.tsv`), mask against no mask: both right 797, only mask 484, only no mask 18, neither 324; mask against COSIGT published: 1,246, 35, 256, 86; mask against COSIGT's genotyper on the impg graph: 672, 609, 113, 229.
Over all 1,630 calls, the mask masked a median of 12.61% of the nodes of the graph (maximum 81.97%), was applied in 1,375 of 1,630 calls (the other 255 have no node visited twice), kept at least 76 separating nodes in every call where it was applied, and the guard never fired.

## Runtime

Human, summed over 1,630 calls (`tables/human.time.tsv`): `genotype cos` 447.1 s without the mask, 407.2 s with it (fewer features in the cosine); the regenerated alignment (bwa-mem2 + gfainject 16,986.5 s) and `project` (10,298.6 s) dominate.
Yeast sim.30, 1,052 calls serially on one core, three runs each (`tables/yeast.time.tsv`, process start included): 17.39 to 17.75 s without the mask, 18.35 to 20.77 s with it.
