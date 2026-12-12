# genotype-mask

Question: can impg genotype-infer compute the panel-shared node mask (pangenome/impg#399) so that the candidates added by the 0e25462 defaults (span minimum 0.3, anchor ratio 0.02, pangenome/impg#406) no longer change which syncmer nodes it masks?
In BBF sim.5 the new defaults call 11 segments (576,093 bp) worse and 7 (257,046 bp) better than the old ones (span 0.8, ratio 0), and in most new errors the call uses candidates that were already there but the mask changed (experiments/genotype-candidates, `04-changes.py`).
User approval: 2026-12-11.

Work directory: `lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-mask/`, lanes of 8 cores on 32-39, 40-47, 48-55, 56-63, `-t 8`.
Inputs as in genotype-candidates: k=63 SYNG index, packs and GAFs of experiments/syncmer-k, partitions `analysis/yeast12/genotype/partitions.ref-first.bed`, the 0e25462 defaults written out (span 0.3, ratio 0.02).
impg: experimental branch `exp/genotype-mask-rules` in the worktree `/home/guarracino/git/impg-wt-mask` (base main e2283cd, local only, not pushed), rules selected by the environment variable `IMPG_MASK_RULE`; only `compute_syng_cosigt` and the mask functions in src/commands/genotype.rs change, nothing in src/commands/infer.rs.
Control: rule `all` (the 0e25462 mask) gives byte-identical calls files to the 0e25462 sweep run `syncmer-k/cand/s0.3_r0.02` in all 9 samples (checked twice, after the first and the last build).

## Scripts

| Script | What it does |
|---|---|
| `00-build.sh NAME BUNDLE REF CORES` | Builds a commit from a git bundle in a copy of the 0e25462 checkout |
| `01-infer.sh NAME IMPG RULE THREADS [SPAN RATIO]` | genotype-infer on the 9 samples with `IMPG_MASK_RULE=RULE`, score A |
| `02-rules.sh IMPG "NAME=RULE ..." "LANES"` | Runs 01-infer.sh for every rule over lanes of cores, done-file per rule |
| `03-summary.py NAME=DIR...` | The attempt table and the merge test |
| `04-examples.sh IMPG RULE SPAN RATIO OUT` | Candidates, masked nodes and call of `impg genotype cos` on the two sim.5 example windows |
| `05-diff.py RUN_A RUN_B SAMPLE...` | Windows whose status or call differs between two runs |
| `06-cosigt.sh NAME=DIR...` | Converts and scores the COSIGT calls of `genotype-check/cosigt-runs/all` (read only) and compares per window with each run |
| `07-cosigt-table.py DIR NAME...` | Score A of impg and COSIGT on the windows both scored |

## Target

Score A (genotype_score.py, fraction of window bp with both haplotypes within 0.001 identity of the best panel haplotype).
Tuned mean = mean of score A over the 8 samples other than the holdout (pos.S288C.10/30, pos.AIS.10/30, sim.2/5/10/30); 0e25462 gives 0.7527.
Holdout: sra.AIS, never used to choose.
Merge test: tuned mean above 0e25462 (0.7527), holdout at least 0e25462 (0.8173), sim.5 at least the old default (0.5583).

## Rules

A node is masked when the panel carries more copies of it than the candidates do (GBWT occurrences > 2 x copies inside).
Each rule changes which candidates count as "inside"; a node seen only in candidates that do not count falls back to its copies in all candidates.
- `anchor:X`: candidates with at least X times the anchors of the best-anchored candidate.
- `span:S`: candidates whose anchors span at least S of the window (`span:0.8` = the old default candidate set).
- `hap`: the best-anchored candidate of each haplotype (PanSN sample#hap).
- `spansole:S`: span at least S, or the only candidate of its haplotype.
- `weight:X`: each copy counts min(1, anchors / (X x best)); masked when the panel copies exceed the weighted sum.

## Results (2026-12-11 MST)

| Rule | A pos.S288C.10 | A pos.S288C.30 | A pos.AIS.10 | A pos.AIS.30 | A sim.2 | A sim.5 | A sim.10 | A sim.30 | Tuned mean (8) | Holdout sra.AIS | Merge test | Kept |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| old default (span 0.8, ratio 0) | 0.9949 | 0.9949 | 0.8631 | 0.8683 | 0.5556 | 0.5583 | 0.5907 | 0.5654 | 0.7489 | 0.7834 | reference | - |
| 0e25462 (`all`) | 0.9979 | 0.9979 | 0.8987 | 0.9045 | 0.5531 | 0.5248 | 0.5900 | 0.5550 | 0.7527 | 0.8173 | reference | - |
| anchor:0.1 | 0.9979 | 0.9979 | 0.8987 | 0.9045 | 0.5467 | 0.5248 | 0.5900 | 0.5550 | 0.7519 | 0.8260 | fail: tuned, sim.5 | dropped |
| anchor:0.25 | 0.9979 | 0.9979 | 0.8939 | 0.8997 | 0.5422 | 0.5203 | 0.5900 | 0.5505 | 0.7490 | 0.8260 | fail: tuned, sim.5 | dropped |
| anchor:0.5 | 0.9979 | 0.9979 | 0.8869 | 0.8920 | 0.5358 | 0.5361 | 0.5721 | 0.5580 | 0.7471 | 0.8183 | fail: tuned, sim.5 | dropped |
| span:0.5 | 0.9979 | 0.9979 | 0.8994 | 0.9045 | 0.5260 | 0.5333 | 0.5955 | 0.5560 | 0.7513 | 0.8197 | fail: tuned, sim.5 | dropped |
| span:0.65 | 0.9979 | 0.9979 | 0.8994 | 0.9045 | 0.5453 | 0.5454 | 0.5991 | 0.5605 | 0.7562 | 0.8197 | fail: sim.5 | dropped (best tuned mean that keeps the holdout) |
| span:0.7 | 0.9979 | 0.9979 | 0.8869 | 0.8920 | 0.5476 | 0.5482 | 0.5809 | 0.5586 | 0.7512 | 0.8072 | fail: all three | dropped |
| span:0.75 | 0.9979 | 0.9979 | 0.8869 | 0.8920 | 0.5531 | 0.5440 | 0.5764 | 0.5586 | 0.7509 | 0.8072 | fail: all three | dropped |
| span:0.8 | 0.9979 | 0.9979 | 0.8869 | 0.8920 | 0.5597 | 0.5624 | 0.5948 | 0.5671 | 0.7573 | 0.8072 | fail: holdout | dropped (best tuned mean) |
| span:0.9 | 0.9964 | 0.9964 | 0.8868 | 0.8920 | 0.5551 | 0.5404 | 0.5813 | 0.5452 | 0.7492 | 0.8135 | fail: all three | dropped |
| span:0.99 | 0.9964 | 0.9964 | 0.8869 | 0.8920 | 0.5370 | 0.5026 | 0.5648 | 0.5144 | 0.7363 | 0.8084 | fail: all three | dropped |
| hap | 0.9979 | 0.9979 | 0.8946 | 0.8997 | 0.5410 | 0.5333 | 0.5983 | 0.5560 | 0.7523 | 0.8173 | fail: tuned, sim.5 | dropped |
| spansole:0.5 | 0.9979 | 0.9979 | 0.8994 | 0.9045 | 0.5344 | 0.5333 | 0.5955 | 0.5560 | 0.7524 | 0.8173 | fail: tuned, sim.5 | dropped |
| spansole:0.8 | 0.9979 | 0.9979 | 0.8946 | 0.8997 | 0.5506 | 0.5453 | 0.5991 | 0.5605 | 0.7557 | 0.8125 | fail: holdout, sim.5 | dropped |
| weight:0.25 | 0.9987 | 0.9987 | 0.8535 | 0.8641 | 0.5422 | 0.5203 | 0.5900 | 0.5529 | 0.7400 | 0.7856 | fail: all three | dropped |
| weight:0.5 | 0.9990 | 0.9990 | 0.8463 | 0.8563 | 0.5337 | 0.5357 | 0.5717 | 0.5600 | 0.7377 | 0.7756 | fail: all three | dropped |
| weight:1 | 0.9993 | 0.9993 | 0.0000 | 0.0000 | 0.3277 | 0.3231 | 0.3248 | 0.3201 | 0.4118 | 0.0026 | fail: all three | dropped |

No rule passes the merge test, so we opened no PR and merged nothing.
The span cut does not change score A smoothly: the tuned mean is 0.7562 at 0.65, 0.7512 at 0.7, 0.7509 at 0.75, 0.7573 at 0.8 and 0.7492 at 0.9, so the gain of span:0.8 is a narrow peak at the exact old candidate set, not a trend.
span:0.8 loses the AIS samples (pos.AIS.30 0.8920 against 0.9045, sra.AIS 0.8072 against 0.8173): where AIS#2 is a single divergent candidate with span below 0.8, its nodes shared with AIS#1 get masked and impg calls AIS#2/AIS#2 or AIS#1/AIS#1 (`05-diff.py runs/all runs/s80 pos.AIS.30`: 133,088 bp worse, 192 bp better).

### Why the mask changes

In both example windows the added candidates are not weakly anchored: they are the pieces of a panel haplotype split over two contigs, or a partial allele.

| Window (sim.5) | Added candidates (anchors, fraction of the best, span) | Masked nodes old / new |
|---|---|---|
| S288C#0#chrXII:100181-167869 (best S288C#0, 2613 anchors) | CIH#1#chrXII_1 (1364, 0.52, 0.669), CIH#1#chrXII_2 (660, 0.25, 0.329) | 2490 / 1 |
| S288C#0#chrXV:900134-970224 (best S288C#0, 2729 anchors) | AIS#2#chrXV (1893, 0.69, 0.773), CIH#2#chrXV_6 (852, 0.31, 0.422), CIH#2#chrXV_7 (814, 0.30, 0.423) | 3291 / 369 |

With the old candidate set one of the 7 panel haplotypes is missing, so every node it shares with the others has more panel copies than candidate copies and is masked: the old mask removes nearly all nodes common to the window and keeps the nodes that tell the haplotypes apart.
With all 7 haplotypes present, the mask removes only real repeats (1 node in chrXII).

Example chrXII:100181-167869, sim.5 (67,688 bp). Truth: BBF#1 is closest to AIC#0 (identity 0.99407), BBF#2 to AIS#1 and AIS#2 (0.99411); within the 0.001 tolerance BBF#1 accepts ABA#0, AIC#0, AIS#1, AIS#2, S288C#0 and BBF#2 accepts ABA#0, AIS#1, AIS#2, CIH#1, S288C#0.
Old default: 6 candidates, 2490 nodes masked, 1437 nodes in the cosine, call AIS#2 + AIC#0 (cosine 0.5641), both_correct.
0e25462: 8 candidates, 1 node masked, 4063 nodes in the cosine, call AIS#2 + CIH#2 (cosine 0.7465), one_correct: CIH#2 is 0.00129 below the best for BBF#1 (0.99278) and 0.00145 for BBF#2 (0.99266), just past the tolerance.
span:0.8 rule: 8 candidates, 2490 nodes masked, 1574 nodes, call AIS#2 + AIC#0 (0.5470), both_correct. hap rule: 844 masked, call AIS#2 + CIH#1, one_correct.
COSIGT calls ABA#0/AIC#0 (both_correct).

### COSIGT on the same windows

COSIGT run `genotype-check/cosigt-runs/all` (ended 2026-12-11 19:15:58 MST): 271 of 284 regions called in every sample, 13 regions without a call (bedtools_getfasta failed, no assembly spans both 1 kb flanks).
Score A on the windows both tools scored (impg / COSIGT; the COSIGT number moves slightly between rows because the matched window set depends on impg's windows):

| Run | pos.S288C.10 | pos.S288C.30 | pos.AIS.10 | pos.AIS.30 | sim.2 | sim.5 | sim.10 | sim.30 | sra.AIS |
|---|---|---|---|---|---|---|---|---|---|
| old default | 0.9956/0.9944 | 0.9956/0.9951 | 0.8633/0.8089 | 0.8685/0.8113 | 0.5449/0.4847 | 0.5434/0.5039 | 0.5762/0.5289 | 0.5548/0.5381 | 0.7790/0.7242 |
| 0e25462 | 0.9995/0.9944 | 0.9995/0.9951 | 0.8893/0.8058 | 0.8952/0.8082 | 0.5509/0.4846 | 0.5182/0.5038 | 0.5754/0.5288 | 0.5552/0.5380 | 0.8090/0.7242 |
| anchor:0.1 | 0.9995/0.9944 | 0.9995/0.9951 | 0.8893/0.8058 | 0.8952/0.8082 | 0.5445/0.4846 | 0.5182/0.5038 | 0.5754/0.5288 | 0.5552/0.5380 | 0.8154/0.7242 |
| anchor:0.5 | 0.9995/0.9944 | 0.9995/0.9951 | 0.8773/0.8058 | 0.8825/0.8082 | 0.5248/0.4846 | 0.5296/0.5038 | 0.5659/0.5288 | 0.5583/0.5380 | 0.8076/0.7242 |
| hap | 0.9995/0.9944 | 0.9995/0.9951 | 0.8851/0.8058 | 0.8903/0.8082 | 0.5387/0.4846 | 0.5268/0.5038 | 0.5838/0.5288 | 0.5562/0.5380 | 0.8090/0.7242 |
| spansole:0.8 | 0.9995/0.9944 | 0.9995/0.9951 | 0.8851/0.8058 | 0.8903/0.8082 | 0.5483/0.4846 | 0.5389/0.5038 | 0.5845/0.5288 | 0.5608/0.5380 | 0.8041/0.7242 |
| span:0.65 | 0.9995/0.9944 | 0.9995/0.9951 | 0.8900/0.8058 | 0.8952/0.8082 | 0.5430/0.4846 | 0.5389/0.5038 | 0.5845/0.5288 | 0.5608/0.5380 | 0.8090/0.7242 |
| span:0.8 | 0.9995/0.9944 | 0.9995/0.9951 | 0.8773/0.8058 | 0.8825/0.8082 | 0.5489/0.4846 | 0.5475/0.5038 | 0.5802/0.5288 | 0.5589/0.5380 | 0.7963/0.7242 |
| weight:0.25 | 0.9995/0.9944 | 0.9995/0.9951 | 0.8501/0.8058 | 0.8609/0.8082 | 0.5399/0.4846 | 0.5136/0.5038 | 0.5754/0.5288 | 0.5507/0.5380 | 0.7812/0.7242 |

Every impg run scores at least COSIGT on the shared windows in all 9 samples.
