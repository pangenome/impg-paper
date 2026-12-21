# syng-seed-defaults

Question (user, 2026-12-21): can two SYNG query changes become impg defaults, and does a filter exist that removes the extra off-target intervals they create without losing real multi-copy genes?
(a) one walk seed per query syncmer instead of one every 5 (impg branch fix/syng-missing-pairs, 3bb2a37). (b) `--syng-seed-walk-anchors 3` instead of 5.
A syncmer is the k-mer type of SYNG (63 bp here). A walk seed is a run of consecutive query syncmers matched as one path in the SYNG index. A chain is a colinear group of matched syncmers (anchors) on one target sequence.

Status 2026-12-21 22:05 CET: runs in progress, no result of this experiment is final. See "Resume".

## Resume

- Host lambda01, cores 64-127 and 192-255. Work directory W = lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/syng-seed-defaults, scripts in W/scripts (copy of this directory).
- Driver: W/scripts/12-driver.sh, PID 69040 (also in W/logs/driver.pid), log W/logs/driver.log. It needs no ssh session. It waits for the detached sweeps, scores, runs the timing batch, scores again.
- Settings lists: settings/s1.txt to s5.txt (`human|yeast LABEL BINARY THREADS options`). One log per setting, W/logs/run.SET.LABEL.log. One done file per setting (content 0 = finished), W/human/runs/LABEL.done and W/yeast/runs/syng.LABEL.done. One per sweep, W/logs/sN.done (content = number of failed settings). yeast12: W/yeast12/done.
- End of everything: W/logs/driver.done (0 = finished, else the failed line).
- Scoring by hand: `W/scripts/07-score.sh` scores every setting with a done file and writes W/tables/ (yeast.metrics.tsv, yeast.copies.tsv, human.metrics.tsv, human.copies.tsv, human.split.tsv, runtime.tsv, qbed.md5). yeast12 scores: W/tables/yeast12.metrics.tsv.
- If a sweep stops: `cd W; setsid nohup scripts/03-sweep.sh scripts/settings/sN.txt 4 > logs/sN.log 2>&1 < /dev/null &`. It skips finished settings.
- Left to do by hand: read the human rows of ab.ratio10 (threshold 0.1 was fixed on the yeast tuning half before we opened the holdout and human), the flank rows, yeast12 and the time.* rows; copy W/tables here; write the human results and the recommendation.

## impg builds

- BASE: main 9d150ec. FIX: 3bb2a37. NEW: local branch exp/syng-seed-defaults 3232a52 (3bb2a37 on the scaffold flank de62091).
- RATIO: local branch feat/syng-min-chain-ratio 5a666f2 (3bb2a37 plus `--syng-min-chain-ratio R`, default 0 = off): drops a chain with fewer than R times the anchors of the best chain of the same haplotype. Not pushed, no PR; git bundle W/syng-min-chain-ratio.bundle, worktree /home/guarracino/git/impg-wt-seed-defaults.
- `cargo test syng` on RATIO: all pass with our own TMPDIR. With /tmp one test fails on lambda01, because /tmp/impg_test_syng_render_bundle belongs to another user.

## Scripts

- 00-build.sh, config.sh: builds and paths. 01-human-run.sh, 02-yeast-run.sh: one setting (copies of syng-cap-human/02-run.sh and syng-missing-pairs/02-run.sh). 03-sweep.sh: a settings list.
- 04-offtarget-align.sh, split05.py, 05-human-split.py: every off-target piece of a+b (outside the PAF intervals) is aligned to its own region with minimap2, and split into PARALOG (at least 500 aligned region bp outside UCSC repeats, identity >= 0.9), REPEAT, and sequence without alignment.
- 06-yeast-copies.sh, 08-yeast-copies.py: copies of the 6,624 yeast genes on 47 haplotypes by minimap2, and the share each setting finds.
- 07-score.sh: all scores. 09-dump-chains.sh, dump-chains.patch, 10-chain-filters.py: every chain of a+b with its label, and an offline test of filters. 11-yeast12.sh: the same regions on yeast12. 12-driver.sh: see Resume.

## Filter choice, offline (yeast tuning half only, W/dump/filters.yeast.gap0.tsv and filters.yeast.gap10000.tsv)

Of the a+b chains, 126,914 overlap the minimap2 homolog, 22,065 another copy of the gene, 104,668 neither (false). 125,481 region-haplotype pairs have a homolog chain.

| filter | false chains kept | gene-copy chains kept | pairs that lose every homolog chain |
|---|---|---|---|
| ratio 0.1, each chain alone | 0.4295 | 0.9941 | 24 |
| ratio 0.2, each chain alone | 0.2881 | 0.9698 | 107 |
| chains cover at least 0.1 of the query | 0.3492 | 0.9800 | 1,183 |
| drop chains whose every syncmer has more than 3 copies per haplotype | 0.2599 | 0.5540 | 569 |

The coverage row and the copy-number row use loci (chains within 10 kb on one contig); the ratio rows use single chains, as the impg option does.

## Yeast results (sub48, 42 S. cerevisiae haplotypes, W/scripts/13-show.sh tuning|holdout; tuning / holdout)

Copy recall: share of the copies of genes with at least 2 copies on a haplotype (minimap2, identity >= 0.9, coverage >= 0.5) that the output covers by half.

| setting | spanning precision | spanning recall | bp precision | off-chromosome Mb | copy recall |
|---|---|---|---|---|---|
| main | 0.9790 / 0.9772 | 0.8573 / 0.8695 | 0.6484 / 0.5901 | 220.75 / 376.66 | 0.5888 / 0.6216 |
| a | 0.9769 / 0.9758 | 0.9174 / 0.9304 | 0.5885 / 0.5321 | 288.99 / 482.72 | 0.6598 / 0.7054 |
| b | 0.9749 / 0.9740 | 0.9570 / 0.9655 | 0.5627 / 0.5071 | 323.00 / 537.26 | 0.7403 / 0.7952 |
| a+b | 0.9737 / 0.9730 | 0.9722 / 0.9801 | 0.5267 / 0.4803 | 374.76 / 599.61 | 0.7786 / 0.8410 |
| a+b, ratio 0.1 | 0.9740 / 0.9735 | 0.9722 / 0.9801 | 0.6683 / 0.6083 | 207.45 / 361.69 | 0.7734 / 0.8336 |
| a+b, ratio 0.2 | 0.9741 / 0.9739 | 0.9721 / 0.9800 | 0.7200 / 0.6685 | 163.22 / 280.56 | 0.7534 / 0.8100 |

We fixed ratio 0.1 on the tuning half: 0.2 loses 0.0252 of the copy recall of a+b, 0.1 loses 0.0052.

## Human checks

- AMY1A: the 100 of 394 copies that no setting finds are 0.908 to 0.912 identical and align from base 4,485 of AMY1A on; the 294 found copies are at least 0.998 identical.
- Off-target intervals that a+b adds outside segmental duplications (tables/human.sample.tsv, 14-sample.py): in a random sample of 40 of 69,850, all 40 align to the region only through a LINE, SINE or SVA (Retroposon) repeat. Example: HG01361#1#CM089031.1:28938153-28940106 for ORC6 aligns 766 bp, 0.99 of them in an SVA.
- impg genotype does not use the walk seeds: genotype.rs:571 calls query_region_with_anchors_ext, which passes SyngSeedFilter::default() (walk_anchors 1, no filter, src/syng.rs:4949-4967), so (a), (b) and the ratio cannot change its result. Read in the code, not run.
