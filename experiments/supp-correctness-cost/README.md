# supp-correctness-cost: Supplementary Figure S2 of the paper

We answer two questions with one impg version.
(A) When a user gives impg a region, are the sequences that it returns the right ones? We compare impg with minimap2 on yeast.
(B) What does one query cost on the human pangenome? We time impg beside Shredtools, a program that finds the same region in every haplotype through exact matches.

impg is commit a5e607ee0d05cb0e22ceec7cb3c3f7ab9089c829, the head of pull request 473, which was merged into main as aba9afa with the same source tree. We use default options and `-d 10k` (impg joins intervals closer than 10 kb).

## A. Is it the right region? (lambda01, `02-yeast.sh`, `03-score.sh`)

The regions, the truth and the scoring script are those of `/home/guarracino/git/impg-paper/experiments/syng-vs-paf-settings`, unchanged.
We ran all 7,191 regions of S288C on 48 yeast haplotypes and report the half called holdout there, the 4,031 regions on the chromosomes with an even number.
Homolog: minimap2 `-x asm20 -c` aligns one sequence of a haplotype, in order and on one strand, to at least 90% of the first and of the last 1 kb of the region (of the whole region when it is shorter), with at most 100 kb more sequence in between. The 42 other S. cerevisiae haplotypes have 157,922 homologs of these regions.
Found: `impg refine --max-extension 0` gives an interval that covers every base of the first and of the last 1 kb and that overlaps a homolog (`05-place.py`, `tables/place.tsv`). The name of the haplotype in the list of refine is not enough, because its interval can lie on another copy. This is so for 288 pairs of region and haplotype with the FastGA alignments and for 752 with the SYNG index.
Example: gene YFL063W (chrVI:6187-6643) has its homolog in AFI#0 at chrX:731661-732113, and with the SYNG index refine gives only chrXI:5208-5655.
Outside: bases that `impg query -o bed` returns and that lie outside the best minimap2 alignment of the region (the primary alignments, which also define the homologs). These hold one copy of each part of the region, so a second copy counts as outside.
Example: gene YNL017C (chrXIV:595662-596001) has its homolog in Y12#0 at chrXIV:606637-606975. impg with the SYNG index returns it and also seven other places of Y12#0, six of them on other chromosomes, and we count the seven as outside. SGD notes that this gene lies over a tRNA gene (tI(AAU)N2).

| regions | number | homologs | found, FastGA alignments | found, SYNG index | returned bases outside, FastGA alignments | returned bases outside, SYNG index |
|---|---|---|---|---|---|---|
| all | 4,031 | 157,922 | 154,359 (97.7%) | 150,130 (95.1%) | 4,935,833 of 583,248,648 (0.8%) | 385,470,741 of 970,017,763 (39.7%) |
| unique sequence | 3,616 | 147,978 | 147,322 (99.6%) | 142,033 (96.0%) | 1,387,030 of 420,359,351 (0.3%) | 29,621,262 of 446,469,727 (6.6%) |
| Ty elements | 146 | 1,422 | 1,134 (79.7%) | 1,314 (92.4%) | 969,675 of 96,228,037 (1.0%) | 252,557,108 of 348,258,508 (72.5%) |
| subtelomeres | 269 | 8,522 | 5,903 (69.3%) | 6,783 (79.6%) | 2,579,128 of 66,661,260 (3.9%) | 103,292,371 of 175,289,528 (58.9%) |

`tables/correctness.tsv` holds this table, `tables/metrics.tsv` holds both halves and every setting (there `tp` counts the names in the list of refine).
On all 7,191 regions, with FastGA alignments we find 274,853 of 281,313 homologs (97.7%), 11,839 of 16,771 (70.6%) in subtelomeres and 1,749 of 2,208 (79.2%) at Ty elements, and 0.9% of the returned bases are outside. With the SYNG index we find 266,429 (94.7%), 12,986 (77.4%) and 2,006 (90.9%), and 37.8% are outside.
The bases outside are not all wrong. We aligned each of the 4,031 regions to each haplotype again and kept every copy (`05-copies.sh`, minimap2 `-P`, `tables/copies.tsv`). Of the bases outside, 2,914,935 of 4,935,833 (59.1%) with the FastGA alignments and 250,508,365 of 385,470,741 (65.0%) with the SYNG index lie in another copy of the region.
The index also holds 5 haplotypes of other species (three of S. paradoxus, one of S. kudriavzevii, one of S. eubayanus), which the table leaves out. There we find 9,879 of 10,264 homologs (96.2%) with the FastGA alignments and 170 (1.7%) with the SYNG index.

### How much depends on the aligner that gives the homologs (`05-place.py`, `tables/place.tsv`)

The same rule on the alignments of minimap2 `-x asm5` and of wfmash with its defaults (`experiments/syng-vs-paf-settings/review/r02-align.sh`), the 4,031 regions, 42 haplotypes. Each cell gives the homologs and the share that we find with the FastGA alignments and with the SYNG index.

| homologs from | all regions | Ty elements | subtelomeres |
|---|---|---|---|
| minimap2 asm20 (the figure) | 157,922, 97.7% and 95.1% | 1,422, 79.7% and 92.4% | 8,522, 69.3% and 79.6% |
| minimap2 asm5 | 155,938, 98.3% and 95.8% | 1,354, 82.9% and 94.9% | 7,325, 73.5% and 87.5% |
| wfmash | 154,790, 99.1% and 95.6% | 1,456, 77.9% and 90.5% | 6,005, 89.0% and 85.5% |

In subtelomeres we find more with the SYNG index when minimap2 gives the homologs, and more with the FastGA alignments when wfmash gives them.

### Where impg is weak (`05-place.py`, `tables/place.tsv`, `05-weak.py`, `tables/weak.tsv`)

- FastGA alignments, subtelomeres: impg missed 2,619 homologs. For 2,103 of them it returned nothing in that haplotype, and the PAF holds no record there either. For 315 it returned only another place, and for 201 an interval that does not reach both ends.
- FastGA alignments, Ty elements: impg missed 288 homologs, 233 of them because its interval does not reach both ends.
- SYNG index: impg missed 7,792 homologs. For 5,682 of them its interval on the homolog does not reach both ends, for 1,305 it returned nothing in that haplotype, and for 805 only another place.
- SYNG index: 349,953,701 of the 385,470,741 bases outside (90.8%) lie on another chromosome than the region, and 355,849,479 (92.3%) come from the 415 regions in subtelomeres and at Ty elements.

### Differences from the older numbers (`04-compare.py`, `tables/compare.tsv`)

The older experiment counted a homolog as found when refine lists the haplotype. We count so in this section too.

- FastGA alignments, impg 9d150ec against a5e607e: none. All 331,334 rows of `impg query` and all 304,771 rows of `impg refine` are the same, byte by byte (`cmp`).
- SYNG index, prototype (9042ca6, joined offline from finished runs) against a5e607e: 150,880 against 150,882 homologs found, and 39.5% against 39.7% of the returned bases outside (381,714,603 of 966,215,384 against 385,470,741 of 970,017,763). Two causes:
  1. The older run set `--syng-max-chain-gap 30000`, and the default of impg is 50000. With 30000, a5e607e returns the same 461,752 rows as the prototype and as impg 7c5922d (pull request 470). The default joins matches across longer gaps, so it adds 3,802,379 returned bases and one homolog, APG#0 in the 100 kb region tile100k:ty:024.
  2. The prototype missed one homolog, Y12#0 in gene YNL017C, that a5e607e and 7c5922d find with the same options. The prototype took this haplotype from a run that searches with 2 syncmers only, where `impg refine --pansn-mode haplotype` stops at 47 haplotypes, before it reaches Y12#0. We ran that region again: 47 haplotypes without Y12#0 when refine counts haplotypes, 48 with it when refine counts sequences.
- That early stop changes no name in the 4,031 regions. We ran refine a second time without `--pansn-mode`, where it never stops early, and got the same haplotypes with both inputs. `05-place.py` reads this second run, because it lists every interval. In the other half it hides 2 homologs with the FastGA alignments (BGP_1a#0 in YGR010W, CFS#0 in YOR108C-A) and none with the SYNG index.

## B. What does one query cost? (octopus09 with no other job, `experiments/hprc-index/scripts/14-main.sh a5e607e`)

The alignments are the 466 TPA files of HPRC release 2 (389,234,668 alignments made with wfmash). A TPA file holds no CIGAR but tracepoints, positions along an alignment with at most 128 differences between two of them (the value in the header of all 466 files) or one longer insertion or deletion. In two of the files (NA18970_hap1 and NA18971_hap2, 14,194,881 segments between tracepoints) we decoded every segment: 2,951,943 have two lengths that differ by more than 128 bp, and all of these are one insertion or deletion.
We ran one query per region with one thread, on 100 random regions of CHM13 for each of four lengths, with impg in its exact mode (default), with impg `--approximate` and with Shredtools v0.2.0.

| region | impg exact | impg approximate | Shredtools | answered by impg | answered by Shredtools |
|---|---|---|---|---|---|
| 10 kb | 3.23 s, 528,140 KiB | 0.08 s, 73,616 KiB | 0.73 s, 123,760 KiB | 100 of 100 | 93 of 100 |
| 100 kb | 3.87 s, 534,122 KiB | 0.07 s, 69,754 KiB | 0.72 s, 123,716 KiB | 100 of 100 | 91 of 100 |
| 1 Mb | 4.80 s, 560,116 KiB | 0.08 s, 69,518 KiB | 0.72 s, 147,200 KiB | 100 of 100 | 96 of 100 |
| 10 Mb | 4.87 s, 582,224 KiB | 0.12 s, 70,140 KiB | 0.75 s, 146,300 KiB | 100 of 100 | 90 of 100 |

These are medians of the wall time and of the peak memory over the regions that got an answer, that is at least one interval. `tables/cost.tsv` also has the 10th and the 90th percentile.
The index took 146.50, 107.51 and 110.16 s with 48 threads (median 110.16 s) and 95,040,792, 100,623,424 and 97,010,472 KiB of memory (median 97,010,472 KiB), and its file has 19,054,688,486 bytes. In the first run the input files were not in the page cache.

What each program returns (`06-human-ends.py`, `tables/human-ends.tsv`):

- impg exact aligns the sequences again between the two tracepoints around each end of the region and projects that end base by base (`project_overlapping_interval` in `src/impg.rs` of impg).
- impg approximate does not read the sequences and interpolates between the tracepoints. We compared its ends with those of the exact mode for 420,736 of 420,817 intervals. They differ by at most 113 bp, and at each region length 90% of them differ by at most 21 bp. The other 81 intervals lie on 7 contigs (`06-left-out.py`, `tables/human-ends.left-out.tsv`). There one mode merged two intervals across a gap close to the merge distance of 10,000 bp, and the other mode did not (gap 10,006 to 10,048 bp). When we merge them in both modes, the ends differ by at most 44 bp.
- Shredtools looks for the closest multi-MUMs outside the region. A multi-MUM is a match that occurs once in every one of its 476 haplotypes. The published index also holds local ones, which occur once between two such matches, and joins neighbours that a single-base difference separates (https://benlangmead.github.io/aws-indexes/mumemto, `hprcv2_enhanced_merged.bumbl`). When an edge of the region lies inside a multi-MUM, Shredtools starts or ends the interval at that base. When it does not, Shredtools returns the interval up to the closest multi-MUM and prints the distance as "left margin" or "right margin" (README of Shredtools v0.2.0 and its `extract_from_mums.py`, function `find_anchors`). We ran it without `--enhance`, which runs Mumemto again between the two multi-MUMs to find closer ones, so its time and its distances with that option are unknown. Both edges lay in a multi-MUM for 247 of the 370 regions that it answered, and for 72 regions the larger of the two distances was 10 kb or more, up to 35.8 Mb. It gave no interval for the other 30 regions. For 16 of them, which are all the regions that we drew on chromosome X, it found no multi-MUM on at least one side and ended with exit status 1. For 14 it ended with exit status 0 and an empty BED, because the two closest multi-MUMs lay on two chromosomes. For chr16:872248-882248 they lay on chr15 and on chr16.

The exact mode takes longer than Shredtools. Part of its time is the reading of the sequences, which are on network storage (466 FASTA files, 416,009,791,548 bytes).
`07-second-pass.sh` ran the 400 regions again right after the first run, with the sequences that they need in the page cache, and with impg 46ffa18 beside a5e607e on each region (`tables/second-pass.tsv`, medians):

| region | impg exact, a5e607e | impg exact, 46ffa18 | impg approximate | Shredtools |
|---|---|---|---|---|
| 10 kb | 1.98 s (CPU 1.55 s) | 2.04 s (1.61 s) | 0.07 s | 0.70 s |
| 100 kb | 2.56 s (2.11 s) | 2.69 s (2.25 s) | 0.07 s | 0.70 s |
| 1 Mb | 2.96 s (2.53 s) | 3.08 s (2.66 s) | 0.08 s | 0.71 s |
| 10 Mb | 3.05 s (2.64 s) | 3.24 s (2.80 s) | 0.12 s | 0.71 s |

### Differences from the run of 2026-12-26 with impg 46ffa18 (`experiments/hprc-index/tables/main-46ffa18/`)

All 1,200 answers are the same, byte by byte (`tables/human-ends.tsv`, last three columns).

- Index: 19,054,688,486 bytes against 33,477,139,154, 110.16 s against 135.75 s, and 97,010,472 KiB against 123,282,728 KiB (medians of three runs). Cause: pull request 473 keeps fewer bytes per alignment. On this host the version before it (5816381) took 130.01 s and 120,746,592 KiB, and a5e607e 107.42 s and 95,737,108 KiB (`experiments/hprc-index/README.md`, section "A smaller index").
- impg approximate: 0.08, 0.07, 0.08 and 0.12 s against 0.10, 0.09, 0.10 and 0.15 s. Cause: the smaller index. In the same section, with both versions side by side, the medians of 300 queries are 0.09, 0.08, 0.09 and 0.13 s against 0.10, 0.09, 0.10 and 0.14 s.
- impg exact: 3.23, 3.87, 4.80 and 4.87 s against 2.51, 3.16, 3.80 and 3.95 s. Cause: the network storage, not impg. In the second pass a5e607e took no longer than 46ffa18 (table above). The same program took 1.26, 1.32, 1.84 and 1.82 s less in the second pass than in the first, while the approximate mode, which reads the same index and alignment files but no sequences, took at most 0.01 s less.
  The full record of the time is still there for the last query of each run (10000000_099). Both versions read 119,304,192 bytes from the storage, 46ffa18 with 2.98 s of CPU time in 4.01 s, a5e607e with 2.74 s in 5.05 s, so for this query the storage answered more slowly on 2026-12-27. The other 399 queries have no such record.
- Shredtools: 0.73, 0.72, 0.72 and 0.75 s against 0.71, 0.71, 0.74 and 0.74 s. The program and its answers are the same, so this is the variation between two runs.

## Figure (`08-figure.py`)

`figure/figS2-region-cost.pdf`, copied to `/home/guarracino/git/impg-paper/drafts/bioinformatics-2027-01/fig/figS2-region-cost.pdf`. The `.gitignore` of the repository leaves out every PDF, so `git add` needs `-f` for both.
Fonts and sizes are those of `experiments/figures/plot_figures.py`. That script has no colours for FastGA and SYNG since commit 7e6e51d, so we took those of the version before it (dark blue and filled for alignments, blue and hollow for the SYNG index).

## Run again

```
01-build.sh /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/onecmd/T5          # lambda01, all steps of part A
02-yeast.sh index 48
02-yeast.sh run paf.d10k 8 & 02-yeast.sh run syng.g50000.d10k 32 & 02-yeast.sh run syng.g30000.d10k 32 & wait
03-score.sh && 05-copies.sh
../hprc-index/scripts/14-main.sh submit a5e607e                                   # octopus01, part B
07-second-pass.sh submit JOB                                                      # JOB: the Slurm job of 14-main.sh
python3 -I 06-human-ends.py RUN_DIR OLD_RUN_DIR tables/human-ends.tsv             # octopus09, run directories main-a5e607e and main-46ffa18
python3 -I 06-left-out.py DIR tables/human-ends.left-out.tsv                       # DIR: approx and exact folders with the 10000000_*.bed of that run
python3 08-figure.py tables/metrics.tsv tables/place.tsv tables/copies.tsv ../hprc-index/tables/main-a5e607e .   # laptop
```

Outputs of impg stay on lambda01 (`/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/supp-correctness-cost`) and on octopus09 (`/scratch/guarracino/tmp/impg-paper/hprc-index/main-a5e607e/out`).
