# syng-seed-defaults

Question (user, 2026-12-21): can two SYNG query changes become impg defaults, and does a filter exist that removes the extra off-target intervals they create without losing real multi-copy genes?
(a) one walk seed per query syncmer instead of one every 5 (impg branch fix/syng-missing-pairs, 3bb2a37). (b) `--syng-seed-walk-anchors 3` instead of 5.
A syncmer is the k-mer type of SYNG (63 bp here). A walk seed is a run of consecutive query syncmers matched as one path in the SYNG index. A chain is a colinear group of matched syncmers (anchors) on one target sequence.

## Answer (2026-12-22)

- (b) with the new filter `--syng-min-chain-ratio 0.1`: ready to be the default. Against main, human spanning recall goes 0.9781 -> 0.9849 and yeast holdout 0.8695 -> 0.9655, no multi-copy gene is lost, unsupported human output falls 147.2 -> 132.8 Mb, for 1.68 (human) and 1.46 (yeast) times the user CPU.
- (a): not as a default now. On top of (b) and the filter it adds 0.0019 human recall (0.9849 -> 0.9868) and 0.0146 yeast holdout recall (0.9655 -> 0.9801), for 2.26 (human) and 2.05 (yeast) times the user CPU.
- (a) or (b) without a filter: no. a+b raises unsupported human output from 147.2 to 532.4 Mb.

The filter: a chain is dropped when all three hold. It has fewer than 0.1 times the anchors of the best chain of the same haplotype, it spans less than 5 kb of the query, and chains of that haplotype that reach the ratio cover at least half of that span.

## Results

lambda01, `-d 10k`, `--syng-max-chain-gap 30000`, 8 threads, S. cerevisiae haplotypes of sub48 (42) and 77 human haplotypes on 333 regions.
Unsupported Mb: human output outside the PAF intervals and outside the PARALOG hits (repeats plus the sequence that `-d 10k` merges between them). Paralog recall: share of the PARALOG bp of a+b that a setting keeps. Copy recall: see "Yeast results".

| setting | human recall, all / even chromosomes | human precision | human bp precision (PAF) | human unsupported Mb | human paralog recall | yeast recall, tuning / holdout | yeast copy recall, holdout | yeast off-chromosome Mb, tuning / holdout |
|---|---|---|---|---|---|---|---|---|
| main | 0.9781 / 0.9634 | 0.9990 | 0.8496 | 147.2 | 0.8543 | 0.8573 / 0.8695 | 0.6216 | 220.75 / 376.66 |
| a | 0.9844 / 0.9753 | 0.9990 | 0.7995 | 250.1 | 0.8829 | 0.9174 / 0.9304 | 0.7054 | 288.99 / 482.72 |
| b | 0.9853 / 0.9777 | 0.9990 | 0.7722 | 310.5 | 0.9148 | 0.9570 / 0.9655 | 0.7952 | 323.00 / 537.26 |
| a+b | 0.9869 / 0.9791 | 0.9983 | 0.6873 | 532.4 | 1.0000 | 0.9722 / 0.9801 | 0.8410 | 374.76 / 599.61 |
| a, filter | 0.9840 / 0.9753 | 0.9990 | 0.8647 | 116.9 | 0.8613 | 0.9174 / 0.9304 | 0.7037 | 229.93 / 385.85 |
| b, filter | 0.9849 / 0.9777 | 0.9990 | 0.8548 | 132.8 | 0.8920 | 0.9570 / 0.9655 | 0.7878 | 249.44 / 413.52 |
| a+b, filter | 0.9868 / 0.9790 | 0.9983 | 0.8238 | 185.8 | 0.9827 | 0.9722 / 0.9801 | 0.8336 | 278.53 / 465.53 |
| a+b, ratio 0.1 alone | 0.9648 / 0.9464 | 0.9984 | 0.9290 | 39.0 | 0.5663 | 0.9722 / 0.9801 | 0.8336 | 207.45 / 361.69 |
| a+b, flank 2 kb | 0.9870 / 0.9791 | 0.9983 | 0.7639 | 321.7 | 0.9978 | 0.9727 / 0.9805 | 0.7579 | 269.98 / 424.67 |
| a+b, flank 5 kb | 0.9868 / 0.9788 | 0.9983 | 0.8222 | 189.0 | 0.9833 | 0.9707 / 0.9786 | 0.5061 | 242.75 / 357.88 |

Yeast precision: main 0.9790 / 0.9772, b with filter 0.9749 / 0.9742, a+b with filter 0.9738 / 0.9732.
Strata, yeast holdout recall main -> b with filter: subtelomere 0.7123 -> 0.8810, Ty 0.8727 -> 0.9705. Ty precision is 0.4336 -> 0.4181, off-chromosome bp in Ty regions 251.68 -> 263.45 Mb.

Multi-copy genes. AMY1A 294 of 394 copies, SMN1 148 of 148, RHD 142 of 142, CYP2D6 91 of 91 and LPA KIV-2 220 of 220 are found by every setting above. Spanning recall of NBPF10 and LPA is 1.0000 in main, a, b, a+b and the three filter rows. NBPF10 paralog recall: main 0.9293, b with filter 0.9535, a+b with filter 0.9991, a+b with ratio 0.1 alone 0.5777. Ratio 0.2 alone lowers NBPF10 spanning recall to 0.9740.

User CPU (query plus refine) and peak memory, 2 settings at a time, 8 threads each. Compare only inside a batch, the machine load differs between them (tables/runtime.tsv).

| batch | setting | human user s / GiB | yeast user s / GiB |
|---|---|---|---|
| time3 | main | 943 / 2.01 | 830 / 0.44 |
| time3 | b | 1,801 / 2.48 | 1,601 / 0.52 |
| time3 | b, filter (row b.rule10) | 1,584 / 2.52 | 1,210 / 0.49 |
| time3 | a+b, filter | 3,573 / 4.06 | 2,475 / 0.86 |
| time2 | main | 897 / 2.00 | 1,044 / 0.43 |
| time2 | a, filter | 3,068 / 3.62 | 1,832 / 0.86 |
| time2 | a+b | 4,201 / 3.83 | 3,044 / 0.83 |
| time2 | a+b, filter | 3,580 / 4.11 | 2,416 / 0.78 |
| time2 | a+b, flank 2 kb | 4,032 / 4.15 | 3,531 / 0.81 |

yeast12 (6 S. cerevisiae haplotypes, same regions, tuning / holdout recall): main 0.9091 / 0.9323, a 0.9456 / 0.9643, b 0.9719 / 0.9833, a+b 0.9785 / 0.9900. We ran only the ratio alone on it, not the final filter.

## Four syncmers per walk seed (user question, 2026-12-22)

`--syng-seed-walk-anchors 4`, one seed every 4 syncmers, with and without the filter (settings/s9.txt, 20-driver4.sh). The user CPU is query plus refine of one batch (time4 runs and w4), 2 settings at a time.

| | main (5) | 4, filter | 3, filter |
|---|---|---|---|
| human spanning recall, all / even chromosomes | 0.9781 / 0.9634 | 0.9825 / 0.9721 | 0.9849 / 0.9777 |
| human unsupported Mb | 147.2 | 103.0 | 132.8 |
| yeast spanning recall, holdout | 0.8695 | 0.9240 | 0.9655 |
| yeast subtelomere recall, holdout | 0.7123 | 0.7992 | 0.8810 |
| yeast copy recall, holdout | 0.6216 | 0.7038 | 0.7878 |
| yeast off-chromosome Mb, holdout | 376.7 | 360.7 | 413.5 |
| user CPU s, human / yeast | 939 / 841 | 1,035 / 886 | 2,180 / 1,192 |

The human CPU of 3 with filter was 1,584 s in batch time3 and 2,180 s here (main 943 and 939 s), with the same output, so the ratio to main is 1.68 to 2.32. The five gene copy counts equal main for every row.

By region length (21-by-length.py, tables/yeast.length.tsv, both halves): 6,509 of 7,191 yeast regions are shorter than 5 kb, where the 5 kb condition of the filter always holds. There the filter loses no spanning homolog, and copy recall falls at most 0.8353 to 0.8182 (3 syncmers, 1 to 2 kb, main 0.6981). 332 of 333 human regions are longer than 10 kb, so short human regions are not tested.

## A second search only for haplotypes without a result (user idea, 2026-12-22)

The first search uses seeds of N syncmers. A second search with shorter seeds runs only for the haplotypes that have no output in the region after the filter. "5 then 3" means N = 5, then 3. A haplotype with an incomplete result is not searched again. Prototype: impg branch exp/syng-adaptive 9042ca6, `--syng-seed-rescue-anchors` (local, no PR). We build its output from two finished runs (22-adaptive.py). Check on 4 then 3 against the direct run: all 452,449 yeast and 35,283 human query rows are equal, and all region and haplotype pairs with a spanning homolog in refine. Correction (2026-12-22): until 27ac8a8 the script decided separately for the refine file, so the spanning recall of every two-step row was too high (4 then 3: human 0.9852 instead of 0.9825, yeast holdout 0.9673 instead of 0.9431). 29-rebuild.sh rebuilt all rows. Every setting below except main uses the filter.

| setting | human recall, all / even chromosomes | human unsupported Mb | human paralog recall | yeast recall, tuning / holdout | yeast copy recall, holdout | yeast off-chromosome Mb, holdout | user CPU s, human / yeast |
|---|---|---|---|---|---|---|---|
| main (5, no filter) | 0.9781 / 0.9634 | 147.2 | 0.8543 | 0.8573 / 0.8695 | 0.6216 | 376.7 | 603 / 560 |
| 5 | 0.9778 / 0.9634 | 88.8 | 0.8372 | 0.8573 / 0.8695 | 0.6177 | 310.2 | 523 / 462 |
| 5 then 4 | 0.9778 / 0.9634 | 88.8 | 0.8372 | 0.8838 / 0.8955 | 0.6370 | 312.0 | 527 / 682 |
| 5 then 3 | 0.9778 / 0.9634 | 88.8 | 0.8373 | 0.9057 / 0.9143 | 0.6630 | 314.8 | 532 / 796 |
| 5 then 4 then 3 | 0.9778 / 0.9634 | 88.8 | 0.8373 | 0.9030 / 0.9122 | 0.6542 | 313.4 | not measured |
| 4 | 0.9825 / 0.9721 | 103.0 | 0.8645 | 0.9116 / 0.9240 | 0.7038 | 360.7 | 671 / 594 |
| 4 then 3 | 0.9825 / 0.9721 | 103.0 | 0.8646 | 0.9338 / 0.9431 | 0.7219 | 362.3 | 713 / 938 |
| 4 then 3 then 2 | 0.9825 / 0.9721 | 103.6 | 0.8647 | 0.9473 / 0.9554 | 0.7369 | 363.7 | table below |
| 4 then 2 | 0.9825 / 0.9721 | 103.9 | 0.8653 | 0.9487 / 0.9566 | 0.7486 | 365.4 | table below |
| 4 then 3, no spanning homolog | 0.9852 / 0.9780 | 103.0 | 0.8650 | 0.9584 / 0.9673 | 0.7288 | 385.7 | not measured |
| 3 | 0.9849 / 0.9777 | 132.8 | 0.8920 | 0.9570 / 0.9655 | 0.7878 | 413.5 | 941 / 788 |
| 2 | 0.9868 / 0.9790 | 221.1 | 0.9848 | 0.9824 / 0.9885 | 0.8638 | 498.2 | not measured on tux07 |

CPU: query plus refine on tux07 (25-timing-tux.sh, 27-timing-round3.sh, tables/time.tux07.tsv), 8 threads on 8 physical cores, the lowest of 2 rounds (4, 4 then 3, 3) or 3 rounds (the others). We take the lowest round because Slurm jobs of other projects shared the node: human 5 then 4 took 527, 742 and 587 s, yeast 5 took 465, 673 and 462 s, with identical output. The s10 timings of lambda01 ran beside COSIGT alignments and are not used. 5 then 4 then 3 (user question) comes from 22-adaptive.py on 5 then 4 and 3, because the prototype has one second search. Its CPU lies between 5 then 4 and that plus the extra CPU of 5 then 3 over 5: 527 to 536 s in human and 682 to 1,016 s in yeast. It finds fewer yeast copies than 5 then 3, because a haplotype that 4 syncmers find in part is not searched with 3. The second search finds homologs that the first one misses, but it does not add copies for a haplotype that already has one. The copies of AMY1A (294 of 394), SMN1, RHD, CYP2D6 and LPA KIV-2 are the same in every row except 2, which finds all 394 copies of AMY1A.

4 then 3 then 2 (user question 2026-12-22, 28-from4to2.sh) and 4 then 2: direct runs on lambda01 at the same time, 8 threads each (settings s14 and s15, impg branch exp/syng-search-down for the three searches, feat/syng-second-search for the others). Their query rows equal the rebuilt ones. User CPU s of query plus refine, comparable with each other and not with the tux07 column:

| setting | human | yeast |
|---|---|---|
| 4 | 1,306 | 1,014 |
| 4 then 3 | 1,252 | 1,637 |
| 4 then 2 | 1,317 | 2,178 |
| 4 then 3 then 2 | 1,283 | 2,710 |

4 then 2 finds more than 4 then 3 then 2 (yeast holdout 0.9566 against 0.9554) for less CPU, because a haplotype that 3 finds in part is not searched with 2. Over all yeast regions 4 then 2 finds 455 region and haplotype pairs whole that 4 then 3 then 2 does not, and misses 6 that it does. In all 455 the search with 4 finds nothing and the search with 3 finds a part: YBL101C (3,630 bp) in XXYS14 gives 2,069 bp with 3 and 3,629 bp with 2. In human the second search changes no spanning recall (0.9825 with 4 alone and with every second search). "4 then 3, no spanning homolog" searches again every haplotype without a homolog that spans the region: 7,141 of 7,191 yeast regions and 333 of 333 human regions gain a pair from the second search, so it costs a search with 3 almost everywhere.

Decision (user, 2026-12-22): 4 then 3 then 2 with the filter is the new default, pangenome/impg#470 (7c5922d), merged as 46ffa18. The PR build gives the same rows as the measured run (461,752 yeast, 35,389 human), and with `--syng-seed-walk-anchors 5 --syng-seed-rescue-anchors 0 --syng-min-chain-ratio 0` the same rows as the old default (444,352 and 52,191).

Transitive queries (30-transitive.sh, `-x -m 2`, 400 random yeast regions, 16 threads, one run each at the same time except 4 alone): every hop repeats the searches with 3 and 2, also for haplotypes that an earlier hop found. Off-chromosome output includes real copies of transposons, because the Ty tiles give most rows.

| setting | user CPU s | region and haplotype pairs | output Mb | on another chromosome Mb |
|---|---|---|---|---|
| old default | 172 | 16,431 | 240.9 | 192.8 |
| 4 alone | 217 | 16,697 | 271.0 | 220.5 |
| 4 then 3 then 2 in every hop (the PR) | 498 | 17,167 | 354.6 | 297.3 |
| 4 then 3 then 2, 3 and 2 only in the first hop (branch exp/syng-first-hop) | 248 | 17,066 | 288.9 | 236.8 |

Against the minimap2 truth (31-transitive-truth.py, 17,973 pairs with sequence), pairs with at least half of the true sequence, in the order of the table: 15,464 (86.0%), 15,885 (88.4%), 16,461 (91.6%), 16,370 (91.1%). True bp recovered: 0.8831, 0.9052, 0.9227, 0.9165. Of the 101 pairs that only the search in every hop finds, 51 overlap the true sequence. Human transitive queries are not measured. Decision (user, 2026-12-22): the searches with 3 and 2 stay in every hop.

## Graphs and the minimum shared run

graph/01-graphs.sh, graph/02-score.py: `impg query -o gfa:syng` with a minimum run of 3, 4 or 5 consecutive shared syncmers. impg sets it to the walk length, and only the SYNG graph engine uses it (the default engine is pggb). Share of the aligned base pairs between each path and the path of the queried region (minimap2 -x asm20, primary chains) that the graph puts on one node base, for 3, 4 and 5: human (333 regions) 0.8398, 0.8397, 0.8397 and yeast (566 tiles) 0.6212, 0.6200, 0.6183. The choice between 3, 4 and 5 does not change the graphs in practice.

## How we chose the filter, and which holdouts remain

1. We fixed ratio 0.1 alone on the yeast tuning half. The yeast holdout confirmed it, human did not: spanning recall 0.9869 -> 0.9648, below main (0.9781), and paralog recall 0.5663.
2. We looked for the cause on the yeast tuning half and the odd human chromosomes only (15-chain-rules.py). Ratio alone removes the short piece of a homolog that an insertion or a contig end separates from the main piece: 179 of 14,307 odd-chromosome pairs lose a region edge, 3 when a chain over query sequence that no better chain covers is kept. Keeping chains of 5 kb or more raises the kept paralog bp from 0.5429 to 0.9424.
3. Even human chromosomes are the holdout of that rule: a+b 0.9791, with filter 0.9790, main 0.9634. We had seen the NBPF10 and LPA totals of ratio 0.1 before we wrote the rule, so those two genes are not an untouched test.
4. We ran b with the filter last, after we had read all tables, because of the CPU of a.

Other ideas, all on a+b: caps of 5, 10 and 20 copies per haplotype (yeast copy recall, tuning, 0.5078, 0.7351, 0.7660 against 0.7786; on human every cap loses NBPF10, experiments/syng-cap-human), `--syng-min-chain-fraction` 0.1 and 0.2 (human recall 0.9512 and 0.9049), scaffold flank (table above).

What the filter leaves: 6,047 of the output intervals of a+b with filter are in CYP2C19 (chr10:94736958-94872697), the most of any region.

## Not checked

- Genotype accuracy next to COSIGT: impg genotype does not use these seeds (see "Human checks"), read in the code, not run.
- Graphs with the second search: only the minimum shared run was tested.
- A whole-genome human SYNG index: each index here holds one chromosome, so copies on other chromosomes do not exist in these numbers.
- The off-target sample of 40 intervals covers a+b without filter; the classes of all other intervals come from the same minimap2 rule, not from reading them.
- The 5 kb limit was compared with 1, 2 and 3 kb offline only.

## Runs

Host lambda01, cores 64-127 and 192-255, W = /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/syng-seed-defaults. All drivers ended with 0 (W/logs/driver.done, driver2.done, driver3.done). Drivers: 12-driver.sh (settings s5), 17-driver2.sh (s6, s7), 19-driver3.sh (s8); sweeps s1 to s4 and 11-yeast12.sh ran before. Every timing run gave the same q.bed as the run it repeats, where such a run exists (tables/qbed.md5).

## impg builds

- BASE: main 9d150ec. FIX: 3bb2a37. NEW: local branch exp/syng-seed-defaults 3232a52 (3bb2a37 on the scaffold flank de62091).
- RATIO: local branch feat/syng-min-chain-ratio 5a666f2 (3bb2a37 plus `--syng-min-chain-ratio R`, default 0 = off, ratio alone).
- RULE: the same branch at 667353b, the filter of the answer. TILED: local branch exp/syng-chain-rule-tiled ff28454, RULE without (a). Nothing is pushed and there is no PR; git bundles in W, worktree /home/guarracino/git/impg-wt-seed-defaults.
- `cargo test syng` on RATIO and RULE: all pass with our own TMPDIR. With /tmp one test fails on lambda01, because /tmp/impg_test_syng_render_bundle belongs to another user.

## Scripts

- 00-build.sh, config.sh: builds and paths. 01-human-run.sh, 02-yeast-run.sh: one setting (copies of syng-cap-human/02-run.sh and syng-missing-pairs/02-run.sh). 03-sweep.sh: a settings list.
- 04-offtarget-align.sh, split05.py, 05-human-split.py: every off-target piece of a+b (outside the PAF intervals) is aligned to its own region with minimap2, and split into PARALOG (at least 500 aligned region bp outside UCSC repeats, identity >= 0.9), REPEAT, and sequence without alignment.
- 06-yeast-copies.sh, 08-yeast-copies.py: copies of the 6,624 yeast genes on 47 haplotypes by minimap2, and the share each setting finds.
- 07-score.sh: all scores. 09-dump-chains.sh, dump-chains.patch, 10-chain-filters.py: every chain of a+b with its label, and an offline test of filters. 11-yeast12.sh: the same regions on yeast12. 15-chain-rules.py: the second offline round. 18-human-halves.sh: odd and even chromosomes. 13-show.sh, 14-sample.py: tables. 12, 17, 19: drivers.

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

These are the numbers behind step 1 of the filter choice. Ratio 0.2 loses 0.0252 of the copy recall of a+b, 0.1 loses 0.0052.

## Human checks

- AMY1A: the 100 of 394 copies that no setting finds are 0.908 to 0.912 identical and align from base 4,485 of AMY1A on; the 294 found copies are at least 0.998 identical.
- Off-target intervals that a+b adds outside segmental duplications (tables/human.sample.tsv, 14-sample.py): in a random sample of 40 of 69,850, all 40 align to the region only through a LINE, SINE or SVA (Retroposon) repeat. Example: HG01361#1#CM089031.1:28938153-28940106 for ORC6 aligns 766 bp, 0.99 of them in an SVA.
- impg genotype does not use the walk seeds: genotype.rs:571 calls query_region_with_anchors_ext, which passes SyngSeedFilter::default() (walk_anchors 1, no filter, src/syng.rs:4949-4967), so (a), (b) and the ratio cannot change its result. Read in the code, not run.
