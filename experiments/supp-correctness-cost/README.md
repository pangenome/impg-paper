# supp-correctness-cost: Supplementary Figure S2 of the paper

We answer two questions.
(A) When a user gives impg a region, are the sequences that it returns the right ones? We compare impg with minimap2 on yeast.
(B) What does one query cost on the human pangenome? We time impg beside Shredtools, a program that finds the same region in every haplotype through exact matches.

## A. Is it the right region? (lambda01, `02-yeast.sh`, `03-score.sh`)

impg is commit 71b79f359c8762921d6dde538c5e045a91f58448 (main of 2026-12-27) with `-d 25k`: impg joins two pieces of one sequence when at most 25 kb lie between them.
With the SYNG index we also give `--syng-max-chain-gap 30000`, as in the other commands of the paper (`/home/guarracino/git/impg-paper/experiments/yeast235/config.sh`).
impg then chains the matches on one sequence across gaps of at most 30 kb, and its default is 50 kb.
All other options have their defaults.
The regions, the truth and the scoring script are those of `/home/guarracino/git/impg-paper/experiments/syng-vs-paf-settings`, unchanged.
We ran all 7,191 regions of S288C on 48 yeast haplotypes and report the half called holdout there, the 4,031 regions on the chromosomes with an even number.
Homolog: minimap2 `-x asm20 -c` aligns one sequence of a haplotype, in order and on one strand, to at least 90% of the first and of the last 1 kb of the region (of the whole region when it is shorter), with at most 100 kb more sequence in between.
The 42 other S. cerevisiae haplotypes have 157,922 homologs of these regions.
Found: `impg refine --max-extension 0` gives an interval that covers every base of the first and of the last 1 kb and that overlaps a homolog (`05-place.py`, `tables/place.tsv`).
The name of the haplotype in the list of refine is not enough, because its interval can lie on another copy.
This is so for 288 pairs of region and haplotype with the FastGA alignments and for 752 with the SYNG index.
The found homologs do not come from joining two copies: for 154,423 of the 154,430 that we find with the FastGA alignments, the alignments on the homolog alone cover every base of both ends (`10-filter.py`, `tables/filter.tsv`, column `found_alone`).
Example: gene YFL063W (chrVI:6187-6643) has its homolog in AFI#0 at chrX:731661-732113, and with the SYNG index refine gives only chrXI:5208-5655.
Outside: bases that `impg query -o bed` returns and that lie outside the best minimap2 alignment of the region (the primary alignments, which also define the homologs).
These hold one copy of each part of the region, so a second copy counts as outside.
Example: gene YNL017C (chrXIV:595662-596001) has its homolog in Y12#0 at chrXIV:606637-606975.
impg with the SYNG index returns it and also seven other places of Y12#0, six of them on other chromosomes, and we count the seven as outside.
SGD notes that this gene lies over a tRNA gene (tI(AAU)N2).

| regions | number | homologs | found, FastGA alignments | found, SYNG index | returned bases outside, FastGA alignments | returned bases outside, SYNG index |
|---|---|---|---|---|---|---|
| all | 4,031 | 157,922 | 154,430 (97.8%) | 150,124 (95.1%) | 6,552,370 of 586,473,361 (1.1%) | 436,473,459 of 1,021,078,599 (42.7%) |
| unique sequence | 3,616 | 147,978 | 147,360 (99.6%) | 142,027 (96.0%) | 2,784,272 of 422,551,134 (0.7%) | 32,881,789 of 449,867,915 (7.3%) |
| Ty elements | 146 | 1,422 | 1,153 (81.1%) | 1,313 (92.3%) | 1,039,308 of 96,634,038 (1.1%) | 297,745,272 of 393,441,150 (75.7%) |
| subtelomeres | 269 | 8,522 | 5,917 (69.4%) | 6,784 (79.6%) | 2,728,790 of 67,288,189 (4.1%) | 105,846,398 of 177,769,534 (59.5%) |

`tables/correctness.tsv` holds this table, with the same rows for the default gap of 50 kb and for the alignments before the filter.
`tables/metrics.tsv` holds both halves and every setting (there `tp` counts the names in the list of refine).
On all 7,191 regions, with the FastGA alignments we find 274,976 of 281,313 homologs (97.7%), 11,885 of 16,771 (70.9%) in subtelomeres and 1,770 of 2,208 (80.2%) at Ty elements, and 1.0% of the returned bases are outside.
With the SYNG index we find 266,419 (94.7%), 12,991 (77.5%) and 2,004 (90.8%), and 40.6% are outside.
The bases outside are not all wrong.
We aligned each of the 4,031 regions to each haplotype again and kept every copy (`05-copies.sh`, minimap2 `-P`, `tables/copies.tsv`).
Of the bases outside, 2,955,056 of 6,552,370 (45.1%) with the FastGA alignments and 248,626,511 of 436,473,459 (57.0%) with the SYNG index lie in another copy of the region.
With the FastGA alignments another 2,993,908 (45.7%) lie in no single alignment, and impg returns them because `-d` joins two alignments across them.
refine also lists haplotypes that have no homolog, 650 pairs of region and haplotype with the FastGA alignments and 3,920 with the SYNG index.
In 379 and in 2,340 of them minimap2 `-P` aligns at least 90% of both ends of the region to that place.
The index also holds 5 haplotypes of other species (three of S. paradoxus, one of S. kudriavzevii, one of S. eubayanus), which the table leaves out.
There we find 9,882 of 10,264 homologs (96.3%) with the FastGA alignments and 170 (1.7%) with the SYNG index.

### How much depends on the aligner and on the rule that give the homologs (`05-place.py`, `tables/place.tsv`)

The same rule on the alignments of minimap2 `-x asm5` and of wfmash with its defaults (`/home/guarracino/git/impg-paper/experiments/syng-vs-paf-settings/review/r02-align.sh`), the 4,031 regions, 42 haplotypes.
Each cell gives the homologs and the share that we find with the FastGA alignments, with the FastGA alignments before the filter (last section of part A) and with the SYNG index.

| homologs from | all regions | Ty elements | subtelomeres |
|---|---|---|---|
| minimap2 asm20 (the figure) | 157,922, 97.8%, 98.7% and 95.1% | 1,422, 81.1%, 82.8% and 92.3% | 8,522, 69.4%, 84.1% and 79.6% |
| minimap2 asm5 | 155,938, 98.3%, 99.0% and 95.8% | 1,354, 84.3%, 85.5% and 94.8% | 7,325, 73.7%, 87.6% and 87.5% |
| wfmash | 154,790, 99.1%, 99.4% and 95.6% | 1,456, 79.2%, 79.9% and 90.5% | 6,005, 89.2%, 96.8% and 85.5% |

In subtelomeres we find more with the SYNG index than with the filtered FastGA alignments when minimap2 gives the homologs, and less when wfmash gives them.

The other choices of the rule, each one changed alone (4,031 regions, 42 haplotypes, `rules.py` and `rules.log` in `lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/d25k/regions/review`):

- Share of each end that must align: with 50% and with 95% in place of 90% we find 96.8% and 98.0% of all homologs with the FastGA alignments, and 94.6% and 95.2% with the SYNG index.
  At Ty elements the two inputs are far apart only when a part of an end may stay without alignment: 64.1% and 90.4% with 50%, 81.1% and 92.3% with 90%, and 96.9% and 97.1% when every base must align.
- Length of an end, 500 bases or 2 kb in place of 1 kb: the shares of all homologs change by up to 0.1 points, those at Ty elements by up to 3.1.
- Extra sequence between the ends, at most 20 kb or without limit in place of 100 kb: every share changes by less than 0.1 points.
- Border of the subtelomeres, 25 kb: the closer to the end of the chromosome, the fewer homologs we find.
  For the regions that overlap the last 10 kb these are 37.6% of 3,160 homologs with the FastGA alignments, 60.4% without the filter and 70.3% with the SYNG index, and for the last 50 kb 83.6%, 91.3% and 86.8% of 17,016.
  In the last 10 kb the order of the last two depends on the half: in the other half we find 75.8% of 3,177 homologs without the filter and 63.0% with the SYNG index.

### Where impg is weak (`05-place.py`, `tables/place.tsv`, `05-weak.py`, `tables/weak.tsv`)

- FastGA alignments: impg missed 3,492 homologs, 2,605 in subtelomeres, 269 at Ty elements and 618 in unique sequence.
  The last section of part A gives the reasons.
- SYNG index: impg missed 7,798 homologs.
  For 5,682 of them its interval on the homolog does not reach both ends, for 1,305 it returned nothing in that haplotype, and for 811 only another place.
- SYNG index: 394,401,412 of the 436,473,459 bases outside (90.4%) lie on another chromosome than the region, and 403,591,670 (92.5%) come from the 415 regions in subtelomeres and at Ty elements.

### What comes from the distance, from the impg version and from the SYNG gap (`04-compare.py`, `tables/compare.tsv`)

Until 2026-12-27 the figure showed impg a5e607e with `-d 10k` and the default gap of 50 kb.
We changed one thing at a time (4,031 regions, all strata).

| setting | found, FastGA alignments | bases outside | found, SYNG index | bases outside |
|---|---|---|---|---|
| `-d 10k`, SYNG gap 50 kb, a5e607e (the figure before, tables of commit dd9523b) | 154,359 (97.7%) | 4,935,833 of 583,248,648 (0.8%) | 150,130 (95.1%) | 385,470,741 of 970,017,763 (39.7%) |
| `-d 10k`, SYNG gap 30 kb, a5e607e and 71b79f3 | the same | the same | 150,129 (95.1%) | 381,714,603 of 966,215,384 (39.5%) |
| `-d 25k`, SYNG gap 30 kb, 71b79f3 (the figure) | 154,430 (97.8%) | 6,552,370 of 586,473,361 (1.1%) | 150,124 (95.1%) | 436,473,459 of 1,021,078,599 (42.7%) |
| `-d 25k`, SYNG gap 50 kb, 71b79f3 | the same | the same | 150,125 (95.1%) | 444,660,038 of 1,029,356,814 (43.2%) |

- impg version: it changes no number of the figure.
  With `-d 10k` a5e607e and 71b79f3 give the same rows of `impg query`, byte by byte (331,334 with the FastGA alignments, 461,752 with the SYNG index).
  71b79f3 corrects `impg refine --pansn-mode`, which stopped before it had listed every sequence.
  Its list holds all intervals of a5e607e, 2 more with the FastGA alignments (304,773 against 304,771) and 59 more with the SYNG index (310,855 against 310,796).
  The 2 are two haplotypes more, BGP_1a#0 in YGR010W and CFS#0 in YOR108C-A, both right and both in the half that we do not report here.
  The 59 lie in haplotypes that a5e607e also lists.
  The figure before came from refine without `--pansn-mode`, where a5e607e gives all these intervals too.
- Distance, FastGA alignments: with `-d 25k` we find 71 homologs more (38 in unique sequence, 19 at Ty elements, 14 in subtelomeres) and lose none.
  impg returns 1,616,537 bases more outside, and 1,576,416 of them lie in no single alignment.
- Distance, SYNG index: with `-d 25k` we lose 13 homologs and find 8 others.
  impg returns 54,758,856 bases more outside, 48,590,517 of them at Ty elements.
  The bases in other copies of the region do not grow (249,705,717 and 248,626,511), so the joining adds sequence that is no copy of the region.
- With the SYNG index a larger `-d` also loses bases (`11-syng-gap.sh`, `tables/syng-gap.tsv`).
  On the 7,191 regions impg returns 1,622,970,419 bases with `-d 0`.
  Of these it does not return 5,066,073 (0.3%) with `-d 10k` and 13,498,647 (0.8%) with `-d 25k`.
  With the FastGA alignments it returns with `-d 25k` every base of `-d 10k`.
  Cause: `-d` also enters the gap that impg allows in a chain of matches (region length plus `-d`, or plus 1 kb when `-d` is smaller, at least 3 kb and at most `--syng-max-chain-gap`, `query_scaled_chain_limits` in `/home/guarracino/git/impg/src/syng_transitive.rs`), so with a larger `-d` two copies fall into one chain.
  Pull request 200 of impg (2026-05-18) put `-d` there on purpose, and a unit test of impg asks for it.
  We ran `-d 25k` again and gave each region the gap that it has with `-d 0`.
  Then impg returns every base of `-d 0`, and we find 150,139 homologs instead of 150,124, among them the 13 that we lose above (`refgap.sh` in `lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/d25k/regions/review`).
  In the 90 tiles of 100 kb the gap is 30 kb with every `-d`, and there impg loses no base.
  Example: gene YAR029W (chrI:185450-187196) has two copies in AAR#0, chrI:164210-165264 (only a part of the gene) and chrI:166769-168514.
  impg returns both with `-d 0`, the stretch 164210-168514 with `-d 10k`, and with `-d 25k` only 165264-166769, the sequence between the copies.
  A chain may step back on the homolog by a fifth of its gap (`merge_mappings_into_chains` of sweepga).
  From `-d 14614` on this is 3,272 bases, enough to step back from the second copy to the first.
  The region then begins in the second copy and ends in the first, and impg swaps the two points and returns what lies between them (`refine_by_linear_projection` in `/home/guarracino/git/impg/src/syng_transitive.rs`).
  With `-d 14613` it still returns both copies.
  In this way 189 of the 456,630 rows with `-d 25k` begin at the last base of one interval of `-d 0` and end at the first base of a later one, and with `-d 10k` 13 of 461,752.
  The filter of weak chains loses bases too.
  impg drops a chain that spans less than 5 kb of the region when it has fewer than a tenth of the matches of the best chain of the haplotype and better chains cover at least half of its span (`--syng-min-chain-ratio`, default 0.1).
  With the longer gap other chains fall under this limit.
  Without this filter impg returns with `-d 25k` 5,314,751 of the 13,498,647 bases (`ratio.sh` in the same folder).

### Alignments before the filter of `impg align` (`09-seeds.sh`, `09-filter-cost.sh`, `10-filter.py`, `tables/filter.tsv`, `tables/filter-cost.tsv`)

`impg align` runs FastGA and then removes alignments in two steps.

1. The 1:1 step.
   For each pair of haplotypes an alignment stays only when it is the best one at some part of both its sequences (score: identity times the logarithm of the length).
2. The scaffold step.
   impg align links each alignment to the nearest next one of the same two sequences and strand, across gaps of at most 50 kb, and only chains of at least 10 kb stay.
   Then, to keep inversions, it puts back the alignments on the reverse strand that lie at most 2 kb from the diagonal of the next forward alignment of a chain, also when the 1:1 step removed them.
   So 4,635 of the 1,068,146 alignments of the default are not in the file of the 1:1 step, and no homolog depends on them.

With `--no-filter` both steps are off, with `--scaffold-jump 0` only the 1:1 step runs, and with `--num-mappings many:many` only the scaffold step.
Example: FastGA aligns gene YFL063W (chrVI:6187-6643) to 11 places of AFI#0, and one of them is the homolog (chrX:731661-732113).
After the 1:1 step only the place on chrV is left, after the scaffold step only the one on chrIV, and after both steps none.
We did not align again.
The filtered files hold 1,068,146 records (both steps), 1,183,658 (1:1 step) and 1,345,695 (scaffold step), and every one is among the 2,401,058 records before the filter, with the same coordinates, CIGAR and tags apart from the two chain tags (`lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/d25k/regions/logs/subset.log`).
The first file comes from impg 9d150ec, the other three from impg e6a5f90 (`/home/guarracino/git/impg-paper/experiments/sub48/ty/README.md`), and the filter code of both is that of 71b79f3.
FastGA is the same in e6a5f90 and 71b79f3, and between 9d150ec and them only its code for file names, messages and the limit of open files changed.

Homologs that we find with `-d 25k`, and the share of the returned bases outside (4,031 regions):

| alignments | all (157,922 homologs) | unique sequence (147,978) | Ty elements (1,422) | subtelomeres (8,522) |
|---|---|---|---|---|
| both steps (default) | 154,430 (97.8%), 1.1% | 147,360 (99.6%), 0.7% | 1,153 (81.1%), 1.1% | 5,917 (69.4%), 4.1% |
| only the 1:1 step | 154,625 (97.9%), 2.3% | 147,425 (99.6%), 0.8% | 1,160 (81.6%), 4.7% | 6,040 (70.9%), 7.5% |
| only the scaffold step | 155,437 (98.4%), 5.4% | 147,425 (99.6%), 1.9% | 1,166 (82.0%), 6.8% | 6,846 (80.3%), 20.9% |
| no filter | 155,851 (98.7%), 14.6% | 147,505 (99.7%), 4.3% | 1,177 (82.8%), 27.9% | 7,169 (84.1%), 38.8% |

Without the filter 100,271,621 of the 686,122,036 returned bases lie outside, 66,247,713 of them (66.1%) in another copy of the region and 23,037,198 (23.0%) in no single alignment.
refine lists 2,172 pairs of region and haplotype that have no homolog, against 650 with the default filter, and in 1,577 of them minimap2 `-P` has a copy at that place.
In subtelomeres we find more homologs without the filter than with the SYNG index (7,169 against 6,784), and fewer of the returned bases lie outside (38.8% against 59.5%).

Which step removes the homologs that come back without the filter:

| homologs | all | unique sequence | Ty elements | subtelomeres |
|---|---|---|---|---|
| missed with the default filter | 3,492 | 618 | 269 | 2,605 |
| found without the filter | 1,421 | 145 | 24 | 1,252 |
| of these, only the 1:1 step removes them | 963 | 63 | 11 | 889 |
| only the scaffold step removes them | 151 | 63 | 5 | 83 |
| each of the two steps removes them | 263 | 17 | 6 | 240 |
| each step alone keeps them, the two together remove them | 44 | 2 | 2 | 40 |
| missed also without the filter | 2,071 | 473 | 245 | 1,353 |

So of the 1,252 in subtelomeres, 123 are still there after only the 1:1 step and 929 after only the scaffold step.

Why we miss a homolog, with the default filter and without the filter (the single alignments in that haplotype, before impg joins them):

| alignments in the haplotype | all | unique sequence | Ty elements | subtelomeres |
|---|---|---|---|---|
| none | 2,369 and 420 | 213 and 48 | 53 and 12 | 2,103 and 360 |
| only on another copy | 330 and 809 | 22 and 68 | 2 and 21 | 306 and 720 |
| on the homolog, but on less than 90% of one or both ends | 241 and 262 | 60 and 32 | 38 and 34 | 143 and 196 |
| on the homolog, on at least 90% of both ends but not on every base | 550 and 579 | 322 and 325 | 175 and 178 | 53 and 76 |
| on both ends, and `-d 25k` does not join them | 2 and 1 | 1 and 0 | 1 and 0 | 0 and 1 |

The filter leaves no alignment for 2,103 homologs in subtelomeres.
Before the filter FastGA had aligned 1,038 of them at the place of the homolog, 705 only at another copy and 360 not at all.

- For most homologs that stay in the first two rows without the filter, the cause is the limit on the seeds of FastGA.
  `impg align` runs FastGA with `-f2` (its option `--fastga-frequency`), and FastGA then keeps a seed (the longest start of a 40-mer that the haplotype also holds) only when it occurs once in the haplotype and at most 96 times in all 48.
  We aligned S288C to the 48 haplotypes again with the same FastGA and higher limits (`09-seeds.sh`).
  Of the 1,229 homologs that have no alignment on them before the filter (420 and 809), FastGA aligns none with `-f2`, 978 (79.6%) with `-f10` and 1,131 (92.0%) with `-f50`, on at least 90% of both ends.
  In subtelomeres these are none, 855 and 988 of 1,080.
  Of the other 98, 80 have an insertion of 109 to 1,173 bases in the haplotype inside one of the two ends.
  FastGA ends one alignment before it and begins the next one after it, and the two leave out 54 to 184 bases of the region, more than 10% of that end (`f50gap.py` and `f50end.py` in `lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/d25k/regions/review`).
  Of the last 18, FastGA aligns 6 on the homolog but on less than 90% of one end, 10 only at another copy and 2 not at all, and for these the cause is unknown.
  We did not run `impg align` with a higher limit on all pairs, so its cost and the other bases that it would add are unknown.
- These homologs have copies.
  In subtelomeres 997 of the 1,080 (92.3%) have a second copy in the same haplotype, against 2,327 of the 7,169 homologs that we find without the filter (32.5%).
  A second copy is one alignment of minimap2 `-P` outside the homolog with matches at half of the bases of the region or more.
  With matches at 90% of the bases or more these are 887 (82.1%) and 1,827 (25.5%) (`second.py` in the folder of `f50gap.py`).
- In 400 of the 720 cases in subtelomeres with only another copy, that copy has as many matching bases as the homolog or more (minimap2 `-P`), so FastGA aligned a copy that is no worse.
- In the fourth row the rule of refine is the reason: it asks for every base of both ends, and our definition of a homolog asks for 90%.
  Example: gene YBR013C (chrII:265882-266272) in AAR#0, where the alignment begins at 265884.
  At Ty elements this is the reason for 178 of the 245 homologs that we miss without the filter.
- With only the scaffold step we lose 10 homologs that we find with the default filter, all in the half that we do not report here, 8 in three S. cerevisiae haplotypes (ALI#2, CCT_1a#0, CNT#2) and 2 in WX20#0 of S. paradoxus.
  In all four, short alignments between repeats, which the 1:1 step would have removed, take the link to the nearest next alignment, and the alignments behind them form a chain of less than 10 kb, which goes.

What the four sets cost.
We timed `impg index` and `impg query -o bed -d 25k` on octopus07 (AMD EPYC 7402P) with no other job, in three rounds with the alignments in the page cache, and give the medians.
Intervals and bases per region are the median and the 90th percentile over the regions, in all 48 haplotypes together.

| | both steps (default) | only the 1:1 step | only the scaffold step | no filter |
|---|---|---|---|---|
| alignments (PAF), bytes | 3,800,040,485 | 3,861,195,389 | 4,063,828,763 | 4,693,429,584 |
| index, bytes | 29,006,871 | 32,652,946 | 39,110,738 | 76,596,087 |
| `impg index`, 32 threads | 4.4 s, 317 MiB | 4.6 s, 350 MiB | 4.6 s, 400 MiB | 5.7 s, 634 MiB |
| `impg query`, one thread, all 7,191 regions | 10.2 s, 16 MiB | 10.4 s, 16 MiB | 10.5 s, 16 MiB | 11.0 s, 19 MiB |
| the 6,407 regions in unique sequence | 9.6 s | 9.6 s | 9.8 s | 9.7 s |
| the 253 regions at Ty elements | 0.27 s | 0.28 s | 0.29 s | 0.41 s |
| the 531 regions in subtelomeres | 0.41 s | 0.45 s | 0.53 s | 0.82 s |
| intervals per region, unique sequence | 48 and 48 | 48 and 48 | 48 and 49 | 48 and 51 |
| intervals per region, Ty elements | 48 and 51 | 51 and 70 | 49 and 67 | 97 and 214 |
| intervals per region, subtelomeres | 41 and 48 | 45 and 59 | 48 and 92 | 82 and 291 |
| bases per region, unique sequence | 79,243 and 164,764 | 79,451 and 164,861 | 79,751 and 166,383 | 80,552 and 171,453 |
| bases per region, Ty elements | 147,521 and 4,336,331 | 169,764 and 4,385,115 | 170,978 and 4,457,554 | 277,793 and 4,783,018 |
| bases per region, subtelomeres | 54,337 and 420,302 | 70,135 and 489,745 | 91,385 and 871,504 | 131,652 and 957,898 |
| regions in unique sequence with the same intervals as with the default | 6,407 | 5,764 | 5,595 | 4,914 |

We did not time `impg align` on a free host.
Both steps of the filter run after FastGA has written all alignments.
In the run without filter FastGA took 872 of the 912 s, with 20 threads and other jobs on the host (`octopus10:/scratch/guarracino/tmp/impg-paper/ty48/raw.log`).

In unique sequence the filter changes little.
Of the 6,407 regions 4,914 give the same intervals with and without it.
In the 4,031 regions we find 147,505 homologs without the filter and 147,360 with it, of 147,978 (99.7% and 99.6%), and 18,989,669 and 2,784,272 of the returned bases lie outside (4.3% and 0.7%).
Half of the bases that impg returns more come from 47 of the 6,407 regions.
The two with the most are the tiles chrIV:1519495-1539495 and chrIV:1532510-1537510.
They end 27 and 29 kb before the end of the chromosome, so they lie just outside the 25 kb that we call subtelomere.

When to use which.
We keep the default filter when we want one place per region and haplotype.
In unique sequence we lose 145 of the 147,978 homologs with it (0.1%).
We use `impg align --no-filter` for questions about copies near chromosome ends or at repeats.
There we find 7,169 homologs instead of 5,917 of 8,522 in subtelomeres (84.1% and 69.4%) and 1,177 instead of 1,153 of 1,422 at Ty elements (82.8% and 81.1%).
We pay with 14.6% of all returned bases outside instead of 1.1%, and with an index of 76.6 MB instead of 29.0 MB.
With `--num-mappings many:many`, which turns off only the 1:1 step, we find 6,846 homologs in subtelomeres (80.3%), and 5.4% of all returned bases lie outside.

## B. What does one query cost? (octopus02 with no other job, `experiments/hprc-index/scripts/14-main.sh a5e607e d25k`)

impg is commit a5e607ee0d05cb0e22ceec7cb3c3f7ab9089c829, the head of pull request 473, which was merged into main as aba9afa with the same source tree. We give `-d 25000` and leave all other options at their defaults.
71b79f3, the impg of part A, has the same query code: between the two commits only `src/commands/refine.rs` and its test changed. It gave the same 800 answers, byte by byte.
octopus09 was busy, so we ran the queries on octopus02, which has the same CPU (AMD EPYC 7402P) and 1,003 GB of memory instead of 377 GB, with copies of the index, the TPA files, the Shredtools index and the Python environment of Shredtools on its local disk. Before the first query we read the two indexes and the TPA files into the page cache and dropped the sequences from it.
At first the Python environment of Shredtools was on the network storage, where Shredtools waited a median of 0.20 s per query (wall minus CPU time) for its Python files. So we repeated its 400 queries of both runs below from the local disk (`/moosefs/guarracino/tmp/impg-paper/hprc-index/main-a5e607e.d25k.shred`, same node, no other job, same 400 answers). impg is one program file on the network storage, and its approximate mode waits 0.01 s.
The alignments are the 466 TPA files of HPRC release 2 (389,234,668 alignments made with wfmash). A TPA file holds no CIGAR but tracepoints, positions along an alignment with at most 128 differences between two of them (the value in the header of all 466 files) or one longer insertion or deletion. In two of the files (NA18970_hap1 and NA18971_hap2, 14,194,881 segments between tracepoints) we decoded every segment: 2,951,943 have two lengths that differ by more than 128 bp, and all of these are one insertion or deletion.
We ran one query per region with one thread, on 100 random regions of CHM13 for each of four lengths, with impg in its exact mode (default), with impg `--approximate` and with Shredtools v0.2.0.

| region | impg exact | impg approximate | Shredtools | answered by impg | answered by Shredtools |
|---|---|---|---|---|---|
| 10 kb | 2.95 s, 526,224 KiB | 0.07 s, 72,930 KiB | 0.50 s, 124,240 KiB | 100 of 100 | 93 of 100 |
| 100 kb | 3.40 s, 532,836 KiB | 0.07 s, 69,516 KiB | 0.50 s, 124,128 KiB | 100 of 100 | 91 of 100 |
| 1 Mb | 4.83 s, 560,724 KiB | 0.08 s, 69,796 KiB | 0.51 s, 147,400 KiB | 100 of 100 | 96 of 100 |
| 10 Mb | 5.37 s, 580,852 KiB | 0.12 s, 69,944 KiB | 0.51 s, 146,770 KiB | 100 of 100 | 90 of 100 |

These are medians of the wall time and of the peak memory over the regions that got an answer, that is at least one interval. `tables/cost.tsv` also has the 10th and the 90th percentile.
The index does not depend on `-d`, so we did not build it again. On octopus09 it took 146.50, 107.51 and 110.16 s with 48 threads (median 110.16 s) and 95,040,792, 100,623,424 and 97,010,472 KiB of memory (median 97,010,472 KiB), and its file has 19,054,688,486 bytes. In the first of these three runs the input files were not in the page cache.

What each program returns (`06-human-ends.py`, `tables/human-ends.tsv`):

- impg exact aligns the sequences again between the two tracepoints around each end of the region and projects that end base by base (`project_overlapping_interval` in `src/impg.rs` of impg).
- impg approximate does not read the sequences and interpolates between the tracepoints. Both modes return 336,025 intervals, the same number on every sequence. Their ends differ by at most 113 bp, and at each region length 90% of them differ by at most 21 bp. One interval, NA19682#1#CM094153.1:50552008-50592000 of the region chr9:51496683-52496683, is on another strand in the two modes, because impg joins pieces of both strands there. It joins them in the order of their starts and keeps the strand of the longer one at each step. In the approximate mode a piece of 961 bp starts 1 bp before one of 12,960 bp, and in the exact mode both start at the same base. By the same rule the strand that impg prints is the one with fewer bases for 1,658 of the 336,025 intervals of the exact mode (2,913 of 420,817 with `-d 10000`, counted from the pieces before the joining, with the scripts in `/moosefs/guarracino/tmp/impg-paper/d25k-human-review`).
- Shredtools looks for the closest multi-MUMs outside the region. A multi-MUM is a match that occurs once in every one of its 476 haplotypes. The published index also holds local ones, which occur once between two such matches, and joins neighbours that a single-base difference separates (https://benlangmead.github.io/aws-indexes/mumemto, `hprcv2_enhanced_merged.bumbl`). When an edge of the region lies inside a multi-MUM, Shredtools starts or ends the interval at that base. When it does not, Shredtools returns the interval up to the closest multi-MUM and prints the distance as "left margin" or "right margin" (README of Shredtools v0.2.0 and its `extract_from_mums.py`, function `find_anchors`). We ran it without `--enhance`, which runs Mumemto again between the two multi-MUMs to find closer ones, so its time and its distances with that option are unknown. Both edges lay in a multi-MUM for 247 of the 370 regions that it answered, and for 72 regions the larger of the two distances was 10 kb or more, up to 35.8 Mb. It gave no interval for the other 30 regions. For 16 of them, which are all the regions that we drew on chromosome X, it found no multi-MUM on at least one side and ended with exit status 1. For 14 it ended with exit status 0 and an empty BED, because the two closest multi-MUMs lay on two chromosomes. For chr16:872248-882248 they lay on chr15 and on chr16.

The exact mode takes longer than Shredtools. Part of its time is the reading of the sequences, which are on network storage (466 FASTA files, 416,009,791,548 bytes). An exact query read a median of 61, 100, 116 and 106 MB from it at the four lengths, and no approximate query read from it (`read_512b` in `experiments/hprc-index/tables/main-a5e607e/query.*.tsv`). The first of the 400 exact queries also read the `.fai` and `.gzi` files of all FASTA files (351,646,392 bytes) and took 8.10 s, and the others found these files in the page cache. The storage servers can have held the sequences in their own memory, because an untimed check of the same answers had read them 1.8 hours before (Slurm job 3004154). We did not measure what this changes.
`07-second-pass.sh` ran the 400 regions again right after the first run, with the sequences that they need in the page cache (no query read from the storage), and gave each region to impg with both distances (`tables/second-pass.tsv`, medians):

| region | impg exact, `-d 25000` | impg exact, `-d 10000` | impg approximate, `-d 25000` | impg approximate, `-d 10000` | Shredtools |
|---|---|---|---|---|---|
| 10 kb | 1.98 s (CPU 1.50 s) | 1.99 s (CPU 1.51 s) | 0.07 s (CPU 0.07 s) | 0.07 s (CPU 0.07 s) | 0.50 s (CPU 0.49 s) |
| 100 kb | 2.56 s (CPU 2.07 s) | 2.58 s (CPU 2.09 s) | 0.07 s (CPU 0.06 s) | 0.07 s (CPU 0.07 s) | 0.50 s (CPU 0.50 s) |
| 1 Mb | 2.96 s (CPU 2.47 s) | 2.97 s (CPU 2.47 s) | 0.08 s (CPU 0.07 s) | 0.08 s (CPU 0.07 s) | 0.51 s (CPU 0.50 s) |
| 10 Mb | 3.09 s (CPU 2.59 s) | 3.10 s (CPU 2.63 s) | 0.12 s (CPU 0.12 s) | 0.12 s (CPU 0.12 s) | 0.51 s (CPU 0.50 s) |

With the sequences in memory an exact query still waits 0.48 s (wall minus CPU time), mostly to open files on the network storage. For every query impg reads the 466 `.fai` files twice, and for each FASTA file that the answer needs htslib opens five files (the `.fai`, and the FASTA and its `.gzi` twice, counted with strace on one query). Over the 400 regions the wait is 0.13 s plus 0.75 ms per FASTA file (r = 0.81). A program of ours that only opens the 466 FASTA files (`openfa.c` beside the `phases.tsv` below) waits 0.27 s, and the approximate mode, which opens none of them, waits 0.01 s.
The work on the sequences takes most of the time. We ran the 400 exact queries once more with the sequences in memory and took the time of each line of the log (`/moosefs/guarracino/tmp/impg-paper/hprc-index/main-a5e607e.d25k.shred/phases.tsv`, no other job). impg needs 0.11 s to start, to open the index and to look up the names of all sequences in the `.fai` files, 0.08 s to read these files again, and then 1.80, 2.41, 2.80 and 2.91 s for the query itself at the four lengths (medians). To open the 466 FASTA files takes 0.51 s of this (measured alone, with the htslib version of impg), and the approximate mode needs at most 0.12 s for a whole query (median). So 1.2 to 2.3 s remain for what only the exact mode does, to read the sequences around both ends of the region and to align them.

### What the merge distance changes (`06-human-ends.py`, `tables/human-ends.tsv`)

Until 2026-12-27 the figure showed the same program with `-d 10000` (tables of commit dd9523b, run on octopus09). The answers of the exact mode with the two distances:

| region | intervals, `-d 10000` | intervals, `-d 25000` | bases, `-d 10000` | bases, `-d 25000` | regions with the same answer |
|---|---|---|---|---|---|
| 10 kb | 49,988 | 48,808 (-2.4%) | 501,381,225 | 520,664,099 (+3.8%) | 92 of 100 |
| 100 kb | 65,210 | 61,541 (-5.6%) | 4,851,802,072 | 4,913,420,750 (+1.3%) | 85 of 100 |
| 1 Mb | 99,048 | 84,771 (-14.4%) | 46,130,171,013 | 46,364,756,844 (+0.5%) | 60 of 100 |
| 10 Mb | 206,571 | 140,905 (-31.8%) | 454,155,749,510 | 455,183,424,541 (+0.2%) | 19 of 100 |

Each answer with `-d 25000` is the answer with `-d 10000` after we join the intervals of one sequence with at most 25,000 bp between them. `06-human-ends.py` checks this for all 800 answers of the two modes. The approximate mode returns the same numbers of intervals, except 206,566 at 10 Mb with `-d 10000`, and its bases differ from those of the exact mode by at most 0.01%.
Example: for the 10 kb region chr20:26803314-26813314 impg returned 3,065 intervals with 37,647,918 bp, and now it returns 2,073 with 54,135,705 bp.
impg still answers 400 of 400 regions in both modes, and the 400 answers of Shredtools, which has no merge distance, are the same.

- impg exact took 2.95, 3.40, 4.83 and 5.37 s in the first run, against 3.23, 3.87, 4.80 and 4.87 s with `-d 10000`. The distance is not the cause. In the second run we compared the two distances region by region, and the median difference lies between -0.01 and 0.00 s at each length, because impg joins the intervals only after it has projected them (`output_results_bed` in its `src/main.rs`).
  The cause is the network storage. The first run took 0.97, 0.84, 1.87 and 2.28 s longer than the second one (at most 0.08 s of it CPU time), against 1.26, 1.32, 1.84 and 1.82 s with `-d 10000` on octopus09. The change of the node adds at most 0.05 s: in the second run with `-d 10000` impg took 1.99, 2.58, 2.97 and 3.10 s on octopus02 and 1.98, 2.56, 2.96 and 3.05 s on octopus09.
  For the last region (chr12:63070585-73070585) we have the full record of both first runs. In both impg read 119,304,192 bytes from the storage and took 2.74 s of CPU time, and the query lasted 5.05 s with `-d 10000` and 5.34 s with `-d 25000`.
- impg approximate took 0.07, 0.07, 0.08 and 0.12 s, against 0.08, 0.07, 0.08 and 0.12 s with `-d 10000`. The distance is not the cause, because in the second run it took the same time with both. The difference of 0.01 s is one step of GNU time.
- Shredtools took 0.50, 0.50, 0.51 and 0.51 s, against 0.73, 0.72, 0.72 and 0.75 s on octopus09. The cause is the place of its Python environment, which is now on the local disk and was on the network storage before. From the network storage it took 0.74, 0.73, 0.73 and 0.72 s on octopus02, and we do not know the cause of these differences of 0.01 to 0.03 s between the two nodes.
- The medians of the peak memory changed by at most 0.9%.

## Figure (`08-figure.py`)

`figure/figS2-region-cost.pdf`, copied to `/home/guarracino/git/impg-paper/drafts/bioinformatics-2027-01/fig/figS2-region-cost.pdf`. The `.gitignore` of the repository leaves out every PDF, so `git add` needs `-f` for both.
Fonts and sizes are those of `experiments/figures/plot_figures.py`. That script has no colours for FastGA and SYNG since commit 7e6e51d, so we took those of the version before it (dark blue and filled for alignments, blue and hollow for the SYNG index).

## Run again

```
01-build.sh WARM_TREE                                                             # lambda01, all steps of part A. WARM_TREE: an impg tree with a target directory. Not needed while $IMPG of config.sh exists
02-yeast.sh index 32                                                              # paf.raw, paf.only1to1 and paf.onlyscaffold of config.sh are copies of octopus10:/scratch/guarracino/tmp/impg-paper/ty48/*/alignments.paf
for n in syng.g30000.d25k syng.g50000.d25k syng.g30000.d10k; do 02-yeast.sh run $n 24; done & for n in paf.d25k paf.d10k paf.raw.d25k paf.raw.d10k paf.only1to1.d25k paf.onlyscaffold.d25k; do 02-yeast.sh run $n 8; done & wait
05-copies.sh && 03-score.sh && 09-seeds.sh 30 && 11-syng-gap.sh 30
09-filter-cost.sh submit NODE                                                     # octopus01, a node with no other job
python3 -I 10-filter.py S W /moosefs/guarracino/tmp/impg-paper/d25k-regions/cost.tsv tables   # lambda01, S and W of config.sh
../hprc-index/scripts/14-main.sh submit a5e607e d25k                              # octopus01, part B, the queries on the index of main-a5e607e. On octopus02 we ran this script and the next one with `run` in one job, and only the Shredtools queries of both in a second job (main-a5e607e.d25k.shred)
07-second-pass.sh submit JOB                                                      # JOB: the Slurm job of 14-main.sh
python3 -I 06-human-ends.py RUN_DIR OLD_DIR 25000 tables/human-ends.tsv           # octopus02, run directories main-a5e607e.d25k and main-a5e607e
python3 08-figure.py tables/metrics.tsv tables/place.tsv tables/copies.tsv ../hprc-index/tables/main-a5e607e .   # laptop
```

Outputs of impg stay on lambda01 (`/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/d25k/regions`, and the older runs with a5e607e in `/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/supp-correctness-cost`), on the shared storage of octopus and lambda01 (`/moosefs/guarracino/tmp/impg-paper/hprc-index/main-a5e607e.d25k/out`, and the logs, tables and phases of the second job in `/moosefs/guarracino/tmp/impg-paper/hprc-index/main-a5e607e.d25k.shred`), and with `-d 10000` on octopus09 (`/scratch/guarracino/tmp/impg-paper/hprc-index/main-a5e607e/out`).
