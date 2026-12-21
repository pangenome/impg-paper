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
- Left to do by hand: choose the filter threshold on the yeast tuning half (half = tuning, hapset cer42), then read the yeast holdout and human tables; look at a sample of off-target intervals; copy W/tables here; write the results and the recommendation.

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
