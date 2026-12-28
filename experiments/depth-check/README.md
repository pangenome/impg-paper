# impg depth against programs that are not impg (2026-12-26 and 2026-12-27)

## Question

With `impg depth` we count, for each base of a set of sequences, the samples that have a homolog of it, which is a base of another sample aligned to it.
Until 2026-12-26 the paper gave four percentages from `impg depth` on 48 yeast haplotypes.
Of 572.4 Mb, 71.23% had a homolog in all 47 samples, 20.58% in 24 to 46 samples, 1.97% in 5 to 23 and 6.22% in at most 4 (`/home/guarracino/git/impg-paper/drafts/bioinformatics-2027-01/sections/04.results.tex` before commit 595d3b9, tables of `/home/guarracino/git/impg-paper/experiments/sub48/results/` before commit ea7e699).
We had checked these numbers only with impg itself.
In test A we counted the samples again from the same alignments with a program of ours, to see how impg counts.
In test B we aligned the 48 haplotypes with minimap2, to see how much the percentages depend on the alignments.
In test C we counted the samples that share exact k-mers (stretches of 31 or 101 bases), without any alignment, to see which count misses homologs that exist.
While we worked, the draft and `experiments/sub48` changed to the numbers of region mode, the option `-b` of `impg depth` (58%, 36%, 2% and 4%, commits ea7e699 and 595d3b9 of 2026-12-26, 20:59 and 22:04 CET), and the default of `--merge-tolerance` became 0 (impg 8ab755b of 2026-12-26, 20:50 CET).
Below, "the old rows" are the rows of the command behind the first four percentages, and "the draft" is the text since commit 595d3b9.

## Answer

The four percentages 71%, 21%, 2% and 6% do not hold, and the four percentages of the draft, 58%, 36%, 2% and 4%, hold for its alignments.
When we count every sample that the same alignments give to each base, 57.94% of the bases have a homolog in all 47 samples, 36.02% in 24 to 46, 2.33% in 5 to 23 and 3.70% in at most 4, and region mode of impg gives the same samples at every base.
With minimap2, counted by the same rule, the four shares are 62.12%, 36.39%, 0.84% and 0.65% with the setting `sens`, and 18.48%, 76.65%, 1.43% and 3.43% with the stricter setting `asm20`.
So the share of bases in at least 24 of the 47 samples differs by at most 4.5 points between the aligners (93.97% with the alignments of the paper, 98.51% with `sens`, 95.14% with `asm20`), while the share in all 47 depends on whether the aligner reaches the two farthest species.

There are two ways to count an alignment.
By extents, every base from the start to the end of the alignment counts, also a base that faces a gap, and impg counts this way.
By aligned columns, only the bases that the alignment pairs count.
We compare two numbers only when both follow the same rule.

| % of the bases with a homolog in | counted by | all 47 samples | 24 to 46 | 5 to 23 | at most 4 |
|---|---|---|---|---|---|
| the old rows, `impg depth --ref S288C` with the old default `--merge-tolerance 0.05` | extents | 71.23 | 20.58 | 1.97 | 6.22 |
| `impg depth --ref S288C --merge-tolerance 0` | extents | 57.81 | 33.94 | 2.01 | 6.24 |
| the draft, `impg depth -b` (region mode), equal to our count of the same alignments | extents | 57.94 | 36.02 | 2.33 | 3.70 |
| `impg depth -b` on the FastGA alignments before the filter of `impg align`, equal to our count | extents | 61.32 | 36.42 | 1.32 | 0.94 |
| minimap2 `sens` | extents | 62.12 | 36.39 | 0.84 | 0.65 |
| minimap2 `all.sens` | extents | 64.59 | 34.25 | 0.56 | 0.60 |
| minimap2 `asm20` | extents | 18.48 | 76.65 | 1.43 | 3.43 |
| minimap2 `all.asm20` | extents | 19.16 | 76.53 | 0.98 | 3.33 |
| our count of the alignments of the paper | aligned columns | 55.78 | 38.02 | 2.44 | 3.76 |
| our count of the FastGA alignments before the filter | aligned columns | 59.06 | 38.51 | 1.45 | 0.99 |
| minimap2 `sens` | aligned columns | 57.80 | 38.65 | 2.56 | 0.98 |
| minimap2 `all.sens` | aligned columns | 60.18 | 38.18 | 0.88 | 0.76 |
| minimap2 `asm20` | aligned columns | 17.99 | 75.50 | 2.77 | 3.73 |
| minimap2 `all.asm20` | aligned columns | 18.75 | 76.55 | 1.25 | 3.46 |

![Share of the bases per class and way of counting](results/classes.png)

All bars are by extents, with the draft in blue and the old numbers in orange.

- impg reads and counts the alignments as we do. In region mode, where we name a region and impg counts every sample with an alignment to it, impg gives the same samples and the same haplotypes as our count at every base, with the alignments of the paper and with those before the filter.
- The 71% comes from an output option. `impg depth` joined neighbor intervals whose numbers of samples differ by at most 5% (`--merge-tolerance`, default 0.05 until impg 8ab755b) and gave all of them the union of the samples, so an interval with 45 samples next to one with 47 became 47.
- The 6% has two parts. Of the 35,627,725 bp in at most 4 samples in the old rows, 20,664,698 (58.00%) have at most 4 samples in the alignments too. The other 14,963,027 (42.00%) have 5 or more, and there the default mode of impg lost samples, at 13,407,871 bp only because it reports each base in one row, and at the other 1,555,156 bp also or only because a row carries the count of its anchor (test A).
- The 4% of the draft is a property of the filter of `impg align`. Of its 21,187,296 bases, 15,807,760 (74.61%) have 5 samples or more in the FastGA alignments before the filter, and 13,375,871 of these are in Ty elements, LTRs and the last 30 kb of the chromosomes. `impg align` keeps, for each two haplotypes, alignments that are the best at some position and that lie in chains of at least 10 kb, so it drops copies of repeated sequence.
- The class of all 47 samples depends on *S. eubayanus* CL216 and *S. kudriavzevii* CR85. With `asm20` minimap2 aligns 25% of S288C to the first and 42% to the second, with `sens` 83% and 88%, and in the file of the paper they are 79% and 83%. Without these two samples 64.60% of the bases are in all 45 others with the alignments of the paper, 63.76% with `asm20` and 70.01% with `sens`.

For the paper we recommend to keep the numbers of region mode, 58%, 36%, 2% and 4% of 572.1 Mb, and to give the minimap2 numbers by the same rule with the name of the setting, 62%, 36%, 1% and 1% for minimap2 with short seeds (`sens`) and 18%, 77%, 1% and 3% for its preset `asm20`.
We should also say in the text that `impg align` drops copies of repeated sequence and alignments in chains shorter than 10 kb, because without this filter the 4% become 1% (0.94%).

## Words

- A haplotype is one set of chromosomes of one strain, and a sample is the strain. AIS is the only strain with two haplotypes, so the 48 haplotypes are 47 samples, and impg counts samples. Each count includes the sample of the base itself.
- A homolog of a base is a base of another sample aligned to it, anywhere in that sample, so a copy on another chromosome counts too.
- `impg depth` writes rows. A row has an anchor interval on one sequence and, for each sample, at most one homologous interval. Its depth is the number of samples, the sample of the anchor included.
- A pair is one base and one other sample that has an alignment to it. We use pairs to count what one method finds and the other does not. All tables of pairs are by aligned columns, because a pair of bases needs a column.
- Extents and aligned columns are the two rules of counting above. minimap2 bridges whole insertions, so 196,572,856 of the 415,558,036 pairs (47.3%) that the extents of `sens` hold in Ty elements and LTRs face a gap, against 576,537 of 101,525,879 (0.6%) for the alignments of the paper.
- Region mode is `impg depth -b`. The default mode goes through all sequences, S288C first (`--ref S288C`), and its rows hold 572,353,756 bp, because 251,976 bp appear in two rows. Percentages of the rows, and every comparison with them, are shares of these. Region mode and the other counts of the first table have 572,101,780 bp, each base once.
- The 48 haplotypes are 43 of *S. cerevisiae* (AIS included), 3 of *S. paradoxus*, 1 of *S. eubayanus* (CL216) and 1 of *S. kudriavzevii* (CR85). The last five are the outgroup sequences.
- PAF is the text format of the alignments, one record per line, and the CIGAR is the list of matches, mismatches and gaps of a record.
- Ty elements are the retrotransposons of yeast, LTRs are the repeats at their ends, and rDNA is the array of ribosomal RNA genes on chromosome XII. All three are repeated sequence.

## Scripts

We ran all heavy steps on octopus02 with Slurm (at most 24 CPUs), in `octopus01:/moosefs/guarracino/tmp/impg-paper/depth-check/` and `octopus02:/scratch/guarracino/tmp/impg-paper/depth-check/`.
On `/moosefs` we kept the three FastGA files (12 GB), the rows of impg (231 MB), and the samples of every base for each set of alignments as 32 compressed files (`masks/` and `seeds/`, 1.2 GB, each compared with the original byte by byte).
On `/scratch` we kept the minimap2 alignments (29 GB).
Before a new run of a step after 04, decompress `masks/*.zst` into `masks/` on `/scratch`, or run `04-masks.sh` again (15 minutes at 24 CPUs).
We used impg 46ffa18, minimap2 2.28-r1209, the FastGA of impg e6a5f90 and the inputs in `octopus01:/moosefs/guarracino/tmp/impg-paper/night-recheck/input/` (`sub48.fa` 572,101,780 bp, `sub48.paf` 1,068,146 FastGA records).

- `00-build.sh`: we copied the scripts to octopus01 and compiled the C++ programs.
- `01-depth.sh`: we ran the old command of the paper (`experiments/yeast235/07-fig5.sh` line 30 before commit ea7e699), then the same with `--merge-tolerance 0`, with and without `--ref S288C`.
- `02-minimap2.sh`: we aligned each haplotype to the 47 others, in four settings, 48 runs each (17:40 to 21:37 CET, 28,104.5 CPU seconds for `asm20`, 56,674.1 for `sens`, 80,901.1 for `all.asm20` and 149,598 for `all.sens`).
- `03-places.sh`: we marked chromosome ends (30 kb), ends of contigs that are pieces of a chromosome (30 kb), mitochondrion, Ty elements with their LTRs, and rDNA.
- `04-masks.sh`: we wrote the samples of every base as one 64-bit number per base (`mask.cpp`), by both rules, and we recorded why a row leaves a sample out (`claims.cpp`) and how often the filtered file has two alignments of a base to one haplotype (`two.py`).
- `05-compare.sh`: we compared the rows with every set of samples (`compare.cpp`, `merge.py`, `dropped.py`, `coverage.py`, `ends.py`).
- `06-region.sh`: we ran `impg depth -b` on all sequences, with the alignments of the paper and with those before the filter, and compared both with our count (`region.py`).
- `07-why.sh`: we ran FastGA six times on all 48 haplotypes, with other seeds and lower limits (`seeds.py`), and we looked up the columns that one aligner lacks in the other runs, with their copies and identity (`why.cpp`). The 48 runs of one setting took 12 minutes with `-f2` and 91 minutes with the lower limits, at 16 CPUs.
- `08-kmers.sh`: we counted the samples that share an exact k-mer covering each base (`kmers.cpp`, `kmers.py`), and `kmers_test.py` compares the counter with a direct count on small sequences.
- `09-extents.sh`: we counted the four classes by both rules for every set of alignments, for 47, 45 and 42 samples (`extents.py`).
- `10-tracks.sh`: we compared the tracks of Fig. 5a with our count of the haplotypes (`tracks.py`), and we counted the other strains at the Ty2 element of its caption and the chromosomes of their homologs (`ty2.py`).
- `examples.sh`: we reproduced the defects of impg on small cases, with the output in `results/examples.txt`.
- `tables.py`, `why.py` and `figure.py`: we copied the tables of octopus01 (`out/` and `depth/noref.summary.txt`) into `results/`, and we made `tables.md`, `why.md` and the figure from them. All tables are in `results/tables.md` and `results/why.md`, and only the main ones are on this page.
- `check.py`: we looked up the numbers of this page in `results/`.

## Test A, the same alignments and another counter

We walked the CIGAR of all 1,068,146 records and wrote the samples aligned to every base.
We then compared them with the rows, base by base, by extents.

| impg rows | bases compared | same number of samples | same samples | same class |
|---|---|---|---|---|
| region mode | 571,842,483 | 571,842,483 (100%) | 571,842,483 (100%) | 571,842,483 (100%) |
| region mode, FastGA before the filter | 572,101,780 | 572,101,780 (100%) | 572,101,780 (100%) | 572,101,780 (100%) |
| the old rows, all bases | 572,353,756 | 417,683,148 (72.98%) | 415,825,387 (72.65%) | 468,188,049 (81.80%) |
| the old rows, only the anchor intervals | 41,264,813 | 23,107,798 (56.00%) | 23,102,588 (55.99%) | 26,760,857 (64.85%) |
| `--merge-tolerance 0`, all bases of the rows | 572,353,756 | 504,095,123 (88.07%) | 502,378,845 (87.77%) | 536,181,689 (93.68%) |
| `--merge-tolerance 0`, only the anchor intervals | 41,264,813 | 25,643,503 (62.14%) | 25,643,503 (62.14%) | 28,445,692 (68.93%) |
| `--merge-tolerance 0`, only the anchor intervals on S288C | 12,242,942 | 12,157,704 (99.30%) | 12,157,704 (99.30%) | 12,223,099 (99.84%) |

Of the 1,234 sequences, 37 (259,297 bp) have no alignment in the file of the paper.
`impg depth -b` stops with the error "Sequence 'CFF#1#chrIII_8' not found in index" and exit code 1 when the BED file holds one of them, and we tried all 37 (`results/no_alignment.txt`).
So `06-region.sh` leaves them out of the BED file, and we counted them as one sample.
The haplotypes in the cells of the rows of region mode are the same as ours too, at all of these bases.
The tracks of Fig. 5a come from region mode of impg 9d150ec, and all their 143,016 values (haplotypes per species in 35,754 bins of 1 kb along S288C, YPS138 and CR85) equal our count to the third decimal (`results/tracks.tsv`).
Row by row, 13,242 of the 44,130 old rows (18,999,922 of 41,264,813 bp) and 27,021 of the 62,093 rows without merging (20,765,489 bp) hold exactly the samples that have an alignment in the anchor interval (`results/intervals.tsv`).
`results/matrix.tsv.gz` has the full matrix, each number of samples from 1 to 47 against each.

Classes of the old rows (lines) against our count of the same alignments (columns), in bp.

| | 47 | 24 to 46 | 5 to 23 | 1 to 4 | sum |
|---|---|---|---|---|---|
| 47 | 324,082,614 | 83,518,445 | 74,545 | 358 | 407,675,962 |
| 24 to 46 | 733,998 | 115,539,836 | 1,483,757 | 16,325 | 117,773,916 |
| 5 to 23 | 38,612 | 2,830,725 | 7,900,901 | 505,915 | 11,276,153 |
| 1 to 4 | 6,645,840 | 4,424,130 | 3,893,057 | 20,664,698 | 35,627,725 |
| sum | 331,501,064 | 206,313,136 | 13,352,260 | 21,187,296 | 572,353,756 |

104,165,707 bp are in another class, and all of them follow from three rules of `impg depth` (`results/classes.tsv.gz` and `results/rules.tsv`).

| rule | the row has more samples than the alignments | the row has fewer | bp | share |
|---|---|---|---|---|
| merging | 72,574,292 | 0 | 72,574,292 | 69.67% |
| the count of the anchor for the whole row | 13,025,053 | 3,139,017 | 16,164,070 | 15.52% |
| each base in one row only | 0 | 14,271,659 | 14,271,659 | 13.70% |
| the last two together, neither is enough | 0 | 648,170 | 648,170 | 0.62% |
| either of the last two is enough | 0 | 507,516 | 507,516 | 0.49% |
| all | 85,599,345 | 18,566,362 | 104,165,707 | 100.00% |

**Merging.**
Of the 407,675,962 bp that the old rows count in all 47 samples, 330,857,970 are in intervals with 47 samples before the merging, 60,000,940 in intervals with 46, 16,499,382 with 45 and 317,670 with 42 to 44 (`results/merge.tsv`).
One example is S288C chromosome IV from 159,370 to 178,270, one row of 47 samples.
CFF has no alignment to its last 8,958 bp, and CL216 has none to its first 174 bp and its last 167 bp.

**Each base in one row only.**
impg starts from S288C, then takes the other sequences one by one, and a base that a row reported does not come back.
A later row therefore lacks the samples whose homolog an earlier row reported.
The effect is largest in AIS, the strain with two haplotypes.
A row holds one interval per sample, so the second haplotype of AIS waits for a later row, and all its homologs are gone by then.
In the old rows 49.26% of the 23,472,116 bp of AIS are in at most 4 samples, and in our count 2.96%.
AIS#2 chromosome I from 25,210 to 113,975 has depth 1 in the old rows, while region mode finds 44 to 47 samples along the same 88,765 bp.

**The count of the anchor for the whole row.**
impg counts the samples along the anchor interval and gives the count to the homologous intervals of the other samples too.
A base of those intervals gets a sample that aligns to the anchor even when this base and the sample have no alignment to each other, so the count can be too high.
It misses a sample that aligns to this base and not to the anchor, so the count can also be too low.
On the anchor intervals themselves no row without merging holds a sample without an alignment (0 pairs).

We measured the last two rules on the pairs as well.
The rows without merging leave out 639,408,210 pairs that the alignments have, 498,213,193 on the anchor intervals and 141,195,017 on the homologous intervals (`results/left_out.tsv`).
For 548,619,137 of them (85.80%) the sample aligns to a base of the anchor interval, so impg saw it and left it out because its homolog was in an earlier row.
For 90,789,073 (14.20%) it aligns to no base of the anchor interval, so the count of the anchor cannot hold it.
On the anchor intervals the homolog is in an earlier row for 493,951,122 pairs (99.14%), and for 4,121,072 the base faces a gap of the alignment and the position that impg computes there is in an earlier row.

The numbers of the default mode also depend on the order of the anchors.
Without `--ref S288C` and without merging impg gives 56.43%, 34.72%, 2.57% and 6.27% of 572,101,780 bp (`results/noref.summary.txt`), against 57.81%, 33.94%, 2.01% and 6.24% with it.

## Test B, minimap2 alignments

### Settings

We gave minimap2 one haplotype as target and the 47 others as queries, 48 times, with base-level alignments (`-c --eqx`).

- `asm20` is the preset `-x asm20`, which the authors of minimap2 recommend for a divergence of several percent (manual of v2.28). It scores +1 for a match and -4 for a mismatch, so an alignment only gains above 80% identity.
- `sens` is `-x asm20 -k 13 -w 5 -A 2 -B 4 -O 4,24 -E 2,1`, with shorter seeds and the default scores of minimap2 (+2 and -4), which gain above 67% identity. We added it for the outgroup sequences.
- `all.asm20` and `all.sens` add `-P`, so minimap2 keeps every chain, also the copies that a longer chain hides.

We chose `sens` because it reaches the two farthest species, and the class of all 47 samples depends on this choice.
Of the 12,242,942 bp of S288C minimap2 aligns 3,022,716 to *S. eubayanus* and 5,181,554 to *S. kudriavzevii* with `asm20`, and 10,122,842 and 10,755,089 with `sens`, against 9,674,218 and 10,143,686 in the FastGA file of the paper (extents, `results/coverage.tsv`).
In the 242,461,755 bp where region mode has a higher class than `asm20` because of the aligner, only outgroup samples are missing at 222,124,135 (91.61%).
So we also counted the classes without these two samples, and among the 42 *S. cerevisiae* samples alone (`results/extents.tsv`).

| % of the bases, by extents | bp | in all samples | in more than half | in more than a tenth | the rest |
|---|---|---|---|---|---|
| 45 samples, without CL216 and CR85, alignments of the paper | 548,423,481 | 64.60 | 29.94 | 2.16 | 3.29 |
| 45 samples, without CL216 and CR85, FastGA before the filter | 548,423,481 | 68.44 | 29.91 | 1.11 | 0.54 |
| 45 samples, without CL216 and CR85, minimap2 `asm20` | 548,423,481 | 63.76 | 34.05 | 1.10 | 1.09 |
| 45 samples, without CL216 and CR85, minimap2 `sens` | 548,423,481 | 70.01 | 29.06 | 0.64 | 0.29 |
| 45 samples, without CL216 and CR85, minimap2 `all.sens` | 548,423,481 | 72.83 | 26.51 | 0.40 | 0.26 |
| 42 samples, only *S. cerevisiae*, alignments of the paper | 512,296,797 | 65.72 | 29.15 | 2.02 | 3.11 |
| 42 samples, only *S. cerevisiae*, FastGA before the filter | 512,296,797 | 69.71 | 28.96 | 0.94 | 0.38 |
| 42 samples, only *S. cerevisiae*, minimap2 `asm20` | 512,296,797 | 69.74 | 28.91 | 0.83 | 0.51 |
| 42 samples, only *S. cerevisiae*, minimap2 `sens` | 512,296,797 | 71.46 | 27.79 | 0.51 | 0.24 |
| 42 samples, only *S. cerevisiae*, minimap2 `all.sens` | 512,296,797 | 73.91 | 25.57 | 0.31 | 0.22 |

Without the two samples `asm20` and `sens` give 63.76% and 70.01% in all samples, on both sides of the 64.60% of the alignments of the paper.
We use `sens` below, and `results/tables.md` holds the same tables for the other settings.

### Agreement per base

By extents, as impg counts.

| counts compared | same number of samples | at most 2 samples apart | same class |
|---|---|---|---|
| the old rows and minimap2 `sens` | 398,317,538 (69.59%) | 89.24% | 447,574,820 (78.20%) |
| `--merge-tolerance 0` and minimap2 `sens` | 431,280,869 (75.35%) | 89.10% | 484,383,609 (84.63%) |
| our count of the same alignments, as region mode, and minimap2 `sens` | 434,333,429 (75.89%) | 90.73% | 491,962,052 (85.95%) |
| the old rows and minimap2 `asm20` | 128,616,839 (22.47%) | 78.61% | 221,858,174 (38.76%) |
| our count of the same alignments, as region mode, and minimap2 `asm20` | 150,410,680 (26.28%) | 84.27% | 296,847,080 (51.86%) |

Classes of our count of the same alignments, which is region mode and the draft (lines), against minimap2 `sens` (columns), in bp.

| | 47 | 24 to 46 | 5 to 23 | 1 to 4 | sum |
|---|---|---|---|---|---|
| 47 | 317,437,205 | 13,819,955 | 207,830 | 36,074 | 331,501,064 |
| 24 to 46 | 36,299,457 | 169,357,070 | 498,764 | 157,845 | 206,313,136 |
| 5 to 23 | 611,738 | 10,873,566 | 1,749,671 | 117,285 | 13,352,260 |
| 1 to 4 | 1,097,194 | 14,327,022 | 2,344,974 | 3,418,106 | 21,187,296 |
| sum | 355,445,594 | 208,377,613 | 4,801,239 | 3,729,310 | 572,353,756 |

Classes of the old rows (lines) against minimap2 `sens` (columns), in bp.

| | 47 | 24 to 46 | 5 to 23 | 1 to 4 | sum |
|---|---|---|---|---|---|
| 47 | 335,928,082 | 71,281,640 | 350,098 | 116,142 | 407,675,962 |
| 24 to 46 | 10,637,969 | 106,693,533 | 364,628 | 77,786 | 117,773,916 |
| 5 to 23 | 363,053 | 9,457,577 | 1,436,673 | 18,850 | 11,276,153 |
| 1 to 4 | 8,516,490 | 20,944,863 | 2,649,840 | 3,516,532 | 35,627,725 |
| sum | 355,445,594 | 208,377,613 | 4,801,239 | 3,729,310 | 572,353,756 |

### Where the classes differ, and which step causes it

For each base we followed the class from the first count to minimap2, one step at a time, and we took the last step whose class still differs from minimap2 as the cause.
From region mode, which is the draft, there are two steps, the filter of `impg align` (our count of the FastGA alignments before the filter) and the aligner.
From the old rows there are two more before them, the merging and the other two rules of test A.
Both tables are by extents, as impg counts.

Classes of region mode, which is the draft, against minimap2 `sens`, 80,391,704 bp in another class (14.05%).

| place | filter of `impg align` | another aligner | bp |
|---|---|---|---|
| rest of the chromosomes | 12,571,894 | 38,088,751 | 50,660,645 |
| chromosome ends (30 kb) | 11,251,702 | 4,031,888 | 15,283,590 |
| Ty elements and LTRs | 5,324,904 | 3,103,690 | 8,428,594 |
| ends of contig pieces (30 kb) | 2,223,404 | 1,463,576 | 3,686,980 |
| rDNA | 2,189,323 | 35,040 | 2,224,363 |
| mitochondrion | 32,014 | 75,518 | 107,532 |
| all | 33,593,241 (41.79%) | 46,798,463 (58.21%) | 80,391,704 |

- Where the cause is the filter, region mode has fewer samples at all 33,593,241 bp, because the filter only removes alignments.
- Where the cause is the aligner, region mode has fewer samples at 31,960,710 bp and more at 14,837,753, and at 12,298,603 of these (82.89%) only outgroup samples change.
- Against `asm20` 275,506,676 bp are in another class, 22,699,990 (8.24%) by the filter and 252,806,686 (91.76%) by the aligner. There region mode has more samples at 242,461,755 bp, and at 222,124,135 of these (91.61%) only outgroup samples change.

Classes of the old rows against minimap2 `sens`, 124,778,936 bp in another class.

| place | merging | other two rules of the rows | filter of `impg align` | another aligner | bp |
|---|---|---|---|---|---|
| rest of the chromosomes | 52,414,702 | 11,436,485 | 7,498,666 | 20,408,037 | 91,757,890 |
| chromosome ends (30 kb) | 1,360,010 | 1,741,288 | 10,360,749 | 3,794,595 | 17,256,642 |
| Ty elements and LTRs | 39,574 | 147,606 | 5,250,285 | 3,093,470 | 8,530,935 |
| ends of contig pieces (30 kb) | 1,680,230 | 182,175 | 1,288,312 | 861,169 | 4,011,886 |
| rDNA | 0 | 1,110,049 | 1,930,169 | 34,350 | 3,074,568 |
| mitochondrion | 0 | 47,238 | 28,660 | 71,117 | 147,015 |
| all | 55,494,516 (44.47%) | 14,664,841 (11.75%) | 26,356,841 (21.12%) | 28,262,738 (22.65%) | 124,778,936 |

- Where the cause is merging, the old rows always have more samples than minimap2.
- Where the cause is the filter, the old rows have fewer samples at 26,347,649 of the 26,356,841 bp.
- Where the cause is the aligner, the old rows have more samples at 15,178,653 bp, and at 12,171,972 of these (80.19%) only outgroup samples change. They have fewer at 13,084,085 bp.

If we compare the old rows, which follow extents, with minimap2 by aligned columns, the change of the rule is a step of its own.
Then 140,199,528 bp are in another class, 61,394,585 (43.79%) by merging, 14,939,413 (10.66%) by the other two rules of the rows, 7,114,258 (5.07%) by the change from extents to aligned columns, 20,899,681 (14.91%) by the filter and 35,851,591 (25.57%) by the aligner.

The class of at most 4 samples differs most in repeated sequence.

| % of the bases in at most 4 samples, by extents | bp | region mode, alignments of the paper | FastGA before the filter | minimap2 `sens` | minimap2 `asm20` |
|---|---|---|---|---|---|
| rest of the chromosomes | 494,712,443 | 0.92 | 0.62 | 0.43 | 3.20 |
| chromosome ends (30 kb) | 41,955,705 | 20.17 | 4.47 | 3.69 | 7.67 |
| Ty elements and LTRs | 10,622,676 | 66.87 | 2.94 | 0.14 | 2.44 |
| ends of contig pieces (30 kb) | 20,338,601 | 3.97 | 0.11 | 0.07 | 0.26 |
| rDNA | 3,656,862 | 3.64 | 0.13 | 0.08 | 0.08 |
| mitochondrion | 815,493 | 15.51 | 11.26 | 4.02 | 34.72 |
| all | 572,101,780 | 3.70 | 0.94 | 0.65 | 3.43 |

The limit of 30 kb for a chromosome end follows from the data (`results/ends.tsv`, by extents).
In our count of the same alignments a base has 10.72 samples on average in the first 5 kb, 40.86 from 25 to 30 kb and 43.07 from 30 to 40 kb, and with minimap2 `sens` 38.10, 43.56 and 44.53.
The two averages differ by 27.38 samples in the first 5 kb, by 2.70 from 25 to 30 kb, by 1.46 from 30 to 40 kb and by 0.68 to 1.09 beyond 40 kb.

### What the filter of impg align removes

`impg align` filters the alignments of FastGA for each two haplotypes in two steps.
In the 1:1 step (`--num-mappings 1:1 --overlap 0.95`) it keeps whole every alignment that is the best one at some position of both haplotypes, and drops one only if more than 95% of the shorter of the two overlaps a better one.
So a base can keep two alignments to one haplotype, and in the file of the paper this happens for 58,455,867 of the 24,673,889,591 pairs of a query base and another haplotype (0.24%), at 16,810,751 bases (2.94%, `results/two.tsv`).
In the scaffold step (`--scaffold-mass 10k --scaffold-jump 50k`) it keeps only alignments in chains of at least 10 kb, with gaps of at most 50 kb.
We split their effect with the FastGA files of `experiments/sub48/ty`, one with only the 1:1 step and one with only the scaffold step.
Before the filter 5,379,536 bases are in at most 4 samples (extents), with only the 1:1 step 10,704,501, with only the scaffold step 12,631,080, and with both 21,187,296.

Over all 572,101,780 bases impg removes 776,539,869 of the 25,053,906,409 pairs of FastGA (`results/filter.tsv`, aligned columns).
minimap2 finds most of them too, although it saw only the sequences.

| pairs that FastGA has before the filter | pairs | also in minimap2 `sens` | also in `all.sens` | also in `asm20` |
|---|---|---|---|---|
| kept by the filter | 24,277,366,540 | 24,107,021,367 (99.30%) | 24,177,171,749 (99.59%) | 22,904,460,077 (94.34%) |
| removed, the 1:1 step alone does it | 270,900,664 | 194,010,761 (71.62%) | 266,694,079 (98.45%) | 179,854,870 (66.39%) |
| removed, the scaffold step alone does it | 172,431,470 | 124,999,058 (72.49%) | 170,215,096 (98.71%) | 111,538,092 (64.69%) |
| removed, each step alone does it | 253,072,618 | 147,960,098 (58.47%) | 248,246,266 (98.09%) | 129,009,511 (50.98%) |
| removed, only the two steps together do it | 80,135,117 | 69,317,344 (86.50%) | 79,586,923 (99.32%) | 63,675,719 (79.46%) |
| removed, all | 776,539,869 | 536,287,261 (69.06%) | 764,742,364 (98.48%) | 484,078,192 (62.34%) |

Of the removed pairs 395,200,055 are at chromosome ends, 189,175,497 in Ty elements and LTRs, 97,818,253 in the rest of the chromosomes, 50,506,854 in rDNA, 43,111,980 at ends of contig pieces and 727,230 in the mitochondrion.
Of all removed pairs 593,320,191 (76.41%) have two or more alignments to that haplotype in `all.sens`, so they belong to repeated sequence, 170,097,429 (21.90%) have one and 13,122,249 (1.69%) have none.
The filter does not remove only copies on other chromosomes, because of the 657,952,078 removed pairs between *S. cerevisiae* sequences 405,134,364 (61.58%) have an alignment to the chromosome of the same name.

One example is the gap that the caption of Fig. 5a explains, the Ty2 element YFLWTy2-1 on chromosome VI of S288C (139,039 to 144,998, 5,959 bp).
By aligned columns, and without counting S288C itself, 1 other strain (BY4742) aligns to each of its bases in the alignments of the paper, 14 to 25 before the filter, and 38 to 46 with minimap2 `all.sens` (`results/ty2.tsv`).
The scaffold step alone leaves 1 other strain, and the 1:1 step alone 5 to 9.
Without any aligner, half of its bases share an exact 101-mer with 34 other strains or more.
Before the filter 23 other strains have at least half of the element in aligned columns, 2 of them on chromosome VI (BY4742 and DBVPG6765) and 21 only on other chromosomes (`results/ty2.where.tsv`).
With minimap2 `all.sens` they are 43, 17 with a homolog on chromosome VI and 26 only on other chromosomes.
The element is 5,959 bp long, so an alignment of a copy elsewhere is a chain shorter than 10 kb, and the scaffold step drops it.
So other strains have copies of this element, and the gap in the figure is about this position and not about the element.

### Pairs of base and sample that only one method finds

These tables are by aligned columns.
The old rows and minimap2 `sens` share 23,644,552,660 pairs.
minimap2 has 1,299,264,998 pairs that the rows lack, and the rows have 301,181,501 that minimap2 lacks.

| pairs that only minimap2 `sens` has | rest | chromosome ends | Ty and LTRs | contig pieces | rDNA | mitochondrion | all |
|---|---|---|---|---|---|---|---|
| in the alignments, the rows leave it out (test A) | 472,581,791 | 85,224,626 | 6,966,040 | 8,107,170 | 24,756,523 | 342,173 | 597,978,323 (46.02%) |
| only the 1:1 step of the filter removes it | 17,838,684 | 114,501,109 | 8,048,822 | 9,911,918 | 18,209,881 | 56,887 | 168,567,301 (12.97%) |
| only the scaffold step removes it | 13,068,386 | 63,392,359 | 22,791,605 | 17,219,059 | 71,037 | 123,521 | 116,665,967 (8.98%) |
| each step alone removes it | 8,661,326 | 92,568,079 | 37,096,229 | 6,079,759 | 94,477 | 40,435 | 144,540,305 (11.12%) |
| only the two steps together remove it | 2,396,583 | 46,600,273 | 4,781,411 | 4,016,118 | 1,471,675 | 9,402 | 59,275,462 (4.56%) |
| FastGA has no alignment, even before the filter | 49,248,350 | 93,332,234 | 47,066,278 | 8,600,984 | 9,860,701 | 502,562 | 208,611,109 (16.06%) |
| the base faces a gap of the FastGA alignment, before the filter | 210,130 | 1,357,138 | 181,445 | 152,548 | 76,450 | 7,213 | 1,984,924 (0.15%) |
| the base faces a gap of the FastGA alignment, after the filter | 1,081,133 | 357,321 | 48,416 | 46,620 | 94,062 | 14,055 | 1,641,607 (0.13%) |

The filter explains 489,049,035 of these pairs, those that minimap2 finds and the old rows lack.
The 536,287,261 of the previous section are more, because the old rows hold the others through the merging or the count of the anchor.

| pairs that only the old rows have | rest | chromosome ends | Ty and LTRs | contig pieces | rDNA | mitochondrion | all |
|---|---|---|---|---|---|---|---|
| FastGA aligns the base, minimap2 does not | 120,086,073 | 11,659,588 | 2,918,734 | 2,936,760 | 2,690,769 | 543,170 | 140,835,094 (46.76%) |
| merging adds the sample | 93,898,714 | 8,959,550 | 710,787 | 3,600,005 | 340,866 | 6,049 | 107,515,971 (35.70%) |
| the base faces a gap of the FastGA alignment | 31,901,625 | 2,093,060 | 270,669 | 798,106 | 80,335 | 78,975 | 35,222,770 (11.69%) |
| the sample aligns to the anchor of the row, not to this base | 9,156,866 | 4,032,478 | 809,567 | 422,139 | 3,070,572 | 116,044 | 17,607,666 (5.85%) |

### Why one aligner lacks the alignment

**Copies of repeated sequence.**
With `-P` minimap2 keeps every chain, so the number of alignments of `all.sens` from a base to one haplotype measures the copies of the base there.
We split the pairs of minimap2 `sens` by this number.

| pairs of minimap2 `sens` | none | 1 alignment to the haplotype | 2 | 3 or more |
|---|---|---|---|---|
| also in the old rows | 0.02% | 90.54% | 5.62% | 3.82% |
| in the alignments, the rows leave it out (test A) | 0.04% | 77.17% | 8.09% | 14.71% |
| only the 1:1 step of the filter removes it | 0.03% | 25.89% | 15.78% | 58.30% |
| only the scaffold step removes it | 0.12% | 33.55% | 5.85% | 60.48% |
| each step alone removes it | 0.05% | 14.43% | 8.01% | 77.51% |
| only the two steps together remove it | 0.08% | 7.96% | 11.57% | 80.39% |
| FastGA has no alignment, even before the filter | 0.74% | 28.28% | 7.19% | 63.79% |

**What each aligner lacks, and which change finds it.**
We looked up the aligned columns of one aligner in the other one, and we tried to find the missing ones with more complete runs of the second aligner, one run after the other, on all 48 haplotypes (`results/why.tsv` and `results/why.md`, each column seen from both of its bases).
`impg align` runs FastGA with `-H -f2`, and a seed then has two limits (`choose_seeds` in `FastGA.c`, lines 667, 717 and 737 of commit f43c3a3 of our fork).
It must occur once in the target haplotype, and at most 96 times (2 x 48) in all 48 haplotypes together.
We ran FastGA again with five changes.
In the first one we gave it one haplotype as the only target and all 48 as queries, so only the first limit is left.
The others are seeds from both sequences (`-S`), seeds that occur up to 9 times (`-f10`) or up to 49 times (`-f50`) in the target haplotype, and `-f50` with two lower limits, the identity of an alignment from 70% to 60% (`-i.6`) and the bases that the seeds of a chain cover from 85 to 42 (`-c42`).

| columns of minimap2 `sens` that FastGA lacks before the filter, by the first change that finds them | columns | share |
|---|---|---|
| the base faces a gap of a FastGA alignment to that sample | 81,323,770 | 8.5% |
| FastGA finds it with `-f2` and one haplotype as the only target, so without the limit on all haplotypes | 264,429,391 | 27.7% |
| with seeds from both sequences, `-f2 -S` | 23,770,195 | 2.5% |
| with `-f10` | 364,455,872 | 38.2% |
| with `-f50` | 55,797,550 | 5.8% |
| with `-f50` and the lower limits, `-i.6 -c42` | 148,872,935 | 15.6% |
| in none of these, cause unknown | 15,709,869 | 1.6% |
| all | 954,359,582 | 100% |

| FastGA columns of the paper that minimap2 `sens` lacks | columns | share |
|---|---|---|
| the base faces a gap of a `sens` alignment to that sample | 159,137,987 | 50.3% |
| minimap2 finds it when it keeps every chain (`all.sens`) | 72,878,820 | 23.0% |
| in none of these, cause unknown | 84,428,001 | 26.7% |
| all | 316,444,808 | 100% |

| FastGA columns of the paper that minimap2 `asm20` lacks | columns | share |
|---|---|---|
| the base faces a gap of an `asm20` alignment to that sample | 103,285,003 | 3.8% |
| minimap2 finds it when it keeps every chain (`all.asm20`) | 94,297,625 | 3.5% |
| with shorter seeds and the default scores (`sens`) | 2,348,836,156 | 87.2% |
| in none of these, cause unknown | 147,431,220 | 5.5% |
| all | 2,693,850,004 | 100% |

**Copies and limits.**
The same runs, by the number of copies, over the pairs of all 572,101,780 bases that minimap2 `sens` has and FastGA lacks before the filter (`results/seeds.tsv`, aligned columns).
Each column of the table is one run of FastGA and holds the pairs that it finds.

| alignments to the haplotype (`all.sens`) | pairs that FastGA lacks | `-f2` | `-f2`, one target | `-f2 -S` | `-f10` | `-f50` | `-f50 -i.6 -c42` |
|---|---|---|---|---|---|---|---|
| none | 2,242,991 | 4,926 (0.2%) | 44,593 (2.0%) | 58,999 (2.6%) | 233,091 (10.4%) | 432,642 (19.3%) | 1,762,425 (78.6%) |
| 1 | 132,596,721 | 600,900 (0.5%) | 14,455,198 (10.9%) | 8,644,611 (6.5%) | 15,951,678 (12.0%) | 19,154,621 (14.4%) | 95,593,400 (72.1%) |
| 2 | 17,815,543 | 40,165 (0.2%) | 5,190,487 (29.1%) | 5,399,805 (30.3%) | 11,695,033 (65.6%) | 13,066,183 (73.3%) | 16,841,210 (94.5%) |
| 3 or more | 137,945,078 | 153,677 (0.1%) | 51,483,056 (37.3%) | 53,254,118 (38.6%) | 117,137,908 (84.9%) | 132,670,410 (96.2%) | 137,121,414 (99.4%) |
| all | 290,600,333 | 799,668 (0.3%) | 71,173,334 (24.5%) | 67,357,533 (23.2%) | 145,017,710 (49.9%) | 165,323,856 (56.9%) | 251,318,449 (86.5%) |
| only between S288C and the others | 9,608,030 | 15,042 (0.2%) | 2,563,836 (26.7%) | 2,514,046 (26.2%) | 6,047,562 (62.9%) | 6,539,032 (68.1%) | 8,507,799 (88.5%) |

- The limit on all haplotypes together explains 71,173,334 of the 290,600,333 missing pairs (24.5%). FastGA finds them with the same `-f2` when one haplotype is the only target, and 799,668 (0.3%) when all 48 are.
- For bases with two or more copies in the haplotype the two limits of the seeds explain most missing pairs. FastGA finds 193,842 of these 155,760,621 pairs (0.1%) with `-f2` and 145,736,593 (93.6%) with `-f50`, which raises both limits.
- For bases with one copy the limits of identity and of chain coverage explain most of them. FastGA finds 19,154,621 of 132,596,721 pairs (14.4%) with `-f50`, and 95,593,400 (72.1%) when we lower these two limits too. We lowered both together, so we do not know how much each of them does.
- S288C alone does not stand for all haplotypes. With `-f10` FastGA finds 6,047,562 of its 9,608,030 missing pairs (62.9%) and 145,017,710 of all 290,600,333 (49.9%).
- Control. With `-f2`, as in `impg align`, our runs find 24,493,713,401 of the 24,643,308,628 pairs that both files have (99.4%) and 319,389,737 of the 410,597,781 that only the FastGA file has (77.8%). `impg align` gives FastGA one file, which FastGA aligns to itself, and we gave it two, one haplotype and all, to save disk. With the same options and sequences FastGA writes 2,401,058 records in the first way and 1,640,570 in the second (`results/columns.tsv`, `results/seeds.runs.tsv`). So `impg align` could find more with these options than the tables say.

**Identity.**
Each aligner lacks the largest share of the columns of the other one in blocks below 70% identity, and the next largest from 70 to 80% (blocks of 100 alignment columns, `results/why.md`).

| identity of the block | of the columns of minimap2 `sens`, FastGA before the filter lacks | of the FastGA columns of the paper, minimap2 `sens` lacks | of the same columns, `asm20` lacks |
|---|---|---|---|
| 95 to 100% | 389,236,210 of 41,786,426,960 (0.9%) | 79,711,278 of 40,072,756,838 (0.2%) | 94,232,866 of 40,072,756,838 (0.2%) |
| 90 to 95% | 131,940,171 of 3,104,812,126 (4.2%) | 26,008,382 of 2,602,617,132 (1.0%) | 75,906,724 of 2,602,617,132 (2.9%) |
| 85 to 90% | 87,109,758 of 2,878,725,554 (3.0%) | 33,870,654 of 2,597,269,898 (1.3%) | 306,363,920 of 2,597,269,898 (11.8%) |
| 80 to 85% | 81,319,784 of 2,097,378,156 (3.9%) | 37,876,663 of 1,888,952,386 (2.0%) | 646,910,217 of 1,888,952,386 (34.2%) |
| 70 to 80% | 163,130,901 of 2,121,574,714 (7.7%) | 81,544,700 of 1,813,637,116 (4.5%) | 1,176,524,093 of 1,813,637,116 (64.9%) |
| below 70% | 101,622,758 of 433,431,528 (23.4%) | 57,433,131 of 445,478,906 (12.9%) | 393,912,184 of 445,478,906 (88.4%) |
| all | 954,359,582 of 52,422,349,038 (1.8%) | 316,444,808 of 49,420,712,276 (0.6%) | 2,693,850,004 of 49,420,712,276 (5.5%) |

This table shows where the missing columns are, and not that low identity causes them.
The runs with other settings are the test of the cause.
Of the 148,872,935 columns that FastGA finds only with the lower limits, 121,683,324 (81.7%) are in blocks below 80% identity, and `sens` has 2,348,836,156 of the 2,693,850,004 columns that `asm20` lacks (87.2%).

## Test C, shared k-mers and no aligner

If a base lies in a sequence of 101 bases that another sample has too, the homolog exists, whatever an aligner says.
We listed the samples that share an exact 101-mer (either strand, anywhere) covering each base, and we asked how many of these pairs each count has.
A diverged homolog can share no 101-mer, so with this test we find missing homologs and cannot find false ones.
We repeated it with 31-mers.

The 48 haplotypes have 16,598,136,023 pairs with a shared 101-mer and 20,098,565,451 with a shared 31-mer (`results/kmers.tsv`, each base once).
A k-mer of 4 other samples means 5 samples with the own one, so such a base is in the wrong class when a count puts it in at most 4.

| count | counted by | 101-mer pairs that it has | 31-mer pairs that it has | bases in at most 4 samples | of these, with a 101-mer of 4 other samples or more | with a 31-mer of 4 other samples or more |
|---|---|---|---|---|---|---|
| the old rows | extents | 94.65% | 94.03% | 35,612,896 | 23,424,830 (65.78%) | 26,457,132 (74.29%) |
| `--merge-tolerance 0` | extents | 94.62% | 93.99% | 35,677,230 | 23,485,735 (65.83%) | 26,520,688 (74.34%) |
| region mode, our count of the same alignments | extents | 96.93% | 96.20% | 21,187,296 | 11,633,298 (54.91%) | 14,103,178 (66.56%) |
| FastGA before the filter | extents | 99.30% | 99.05% | 5,379,536 | 254,159 (4.72%) | 417,481 (7.76%) |
| minimap2 `sens` | extents | 99.69% | 99.56% | 3,729,223 | 24,099 (0.65%) | 69,112 (1.85%) |
| minimap2 `all.sens` | extents | 99.99% | 99.97% | 3,427,474 | 1,645 (0.05%) | 14,462 (0.42%) |
| minimap2 `asm20` | extents | 99.48% | 99.13% | 19,626,197 | 145,605 (0.74%) | 669,868 (3.41%) |
| our count of the same alignments | aligned columns | 96.90% | 96.15% | 21,496,749 | 11,666,119 (54.27%) | 14,164,272 (65.89%) |
| FastGA before the filter | aligned columns | 99.28% | 99.00% | 5,657,157 | 265,154 (4.69%) | 441,947 (7.81%) |
| minimap2 `sens` | aligned columns | 98.71% | 98.43% | 5,626,744 | 552,992 (9.83%) | 762,129 (13.54%) |
| minimap2 `all.sens` | aligned columns | 99.96% | 99.90% | 4,365,592 | 22,398 (0.51%) | 55,906 (1.28%) |
| minimap2 `asm20` | aligned columns | 98.67% | 98.23% | 21,361,696 | 950,967 (4.45%) | 1,723,581 (8.07%) |

- By extents a sample counts at a base that faces a gap of its alignment, so in Ty elements and LTRs minimap2 `sens` has 92.03% of the 101-mer pairs by extents and 51.34% by aligned columns. For the question which alignments are missing the aligned columns are the stricter test.
- Of the 21,187,296 bases in at most 4 samples in region mode, 11,633,298 (54.91%) share an exact 101-mer with 4 other samples or more. So more than half of the 4% of the draft has homologs in 4 other samples or more, whatever an aligner says.
- We cannot turn this into an upper limit for the class. 60,245,676 bases (10.53%) share a 31-mer with fewer than 4 other samples, and we cannot see diverged homologs with k-mers.
- `all.sens` has almost all of the homologs with a shared k-mer and is the most complete count that we have, with 64.59% of the bases in all 47 samples and 0.60% in at most 4 by extents, and 60.18% and 0.76% by aligned columns.
- Region mode lacks 510,074,075 of the 101-mer pairs, 202,281,848 (39.7%) in Ty elements and LTRs, 185,432,174 (36.4%) at chromosome ends, 58,174,316 (11.4%) in rDNA and 41,744,541 (8.2%) in the rest of the chromosomes. In Ty elements and LTRs it has 23.96% of the 101-mer pairs by extents, FastGA before the filter 76.64% and `all.sens` 99.99%.
- The old rows lack 888,509,512 of them. 357,896,896 (40.3%) are in the rest of the chromosomes, where region mode lacks 41,744,541, so most of these follow from the rules of the rows.
- Most samples that impg adds by merging share no 101-mer with the base. Of the 62,351,674 *S. cerevisiae* pairs that merging adds, 4,732,504 (7.59%) share one, against 81.36% of all *S. cerevisiae* pairs without merging.

## Four defects of impg depth

`examples.sh IMPG OUT_DIR` reproduces each one with a few PAF records, and `results/examples.txt` has the output.
The lines are those of impg e311b66. Between 46ffa18 and e311b66 only `src/commands/genotype.rs` changed, and `src/commands/depth.rs` is the same in impg aba9afa, the main of 2026-12-27 10:36 CET.
The help of `impg depth` says that the command counts "how many samples have a homolog at each position", and that the default mode gives "each base reported in one row".

1. The depth of a merged row is the size of the union of the samples, which can be larger than the depth of every part, while the help of `--merge-tolerance` promises "the max depth and the union of samples" (`src/commands/depth.rs` 667-723 and 490-492, `src/main.rs` 5887-5889). In the example `merge` A has 3 samples at every base and the row says 4. On the 48 haplotypes 478 rows with 8,612,945 bp are deeper than each of their parts, and the tolerance of 0.05 moves 76,817,992 bp with 42 to 46 samples into the class of 47. Since impg 8ab755b the default is 0, so only a user who sets the option gets such rows.
2. The second haplotype of a sample gets a row of its own without the samples that the first one used (`src/commands/depth.rs` 578-589 and 1119-1134, samples from line 70). In the example `twohap` A, B#1 and B#2 are the same sequence and the row of B#2 has depth 1. Here it affects AIS, with 49.26% of its bases in at most 4 samples against 2.96% in our count. We did not run it on human haplotypes, where every sample has two. The help promises one row per base, so this is a decision for us and not only a bug.
3. impg can drop a sample from a row although no row has reported its homolog (`src/commands/depth.rs` 578-589 and 1119-1134). For each interval between the starts and ends of the alignments impg takes one alignment of the sample. The code compares how much each alignment overlaps the interval, but the interval is cut at every start and end, so all of them overlap it equally and the first in the list wins, which is the one that starts first on the anchor. Only then impg looks whether an earlier row of the same anchor region reported its homolog, and if so it drops the sample, also when a second alignment leads to a free copy. In the example `first1` the alignment to the reported copy starts first, and impg drops B although the alignment to the free copy is longer. In `first2` the alignment to the free copy starts first and is the shorter one, and impg keeps B. The comment at lines 545-547 says that each sample reports "the alignment that overlaps an interval the most", which is not what happens. Here it affects 82,926 pairs on 12,705 anchor bases (`results/dropped.tsv`), too few to change a percentage.
4. With `--fai-list`, a sequence of a sample that has no alignment at all gets a row without any name (`src/commands/depth.rs` 1654-1660). The 48 haplotypes have no such sample, so no row is affected.

## What stays unknown

- We do not know the true percentages. By extents, minimap2 `sens`, `all.sens` and FastGA before the filter agree within 4 percentage points on each class, but none of them is a known answer.
- We do not know which count is right in diverged sequence. A base needs *S. eubayanus* and *S. kudriavzevii* to be in the class of all 47 samples, and only 4,303,623 bases (0.75%) share a 31-mer with all 46 other samples, so we cannot check that class with test C.
- We do not know why FastGA lacks 15,709,869 of the 954,359,582 columns of minimap2 `sens` that it lacks (1.6%), and why minimap2 lacks 84,428,001 of 316,444,808 FastGA columns with `sens` (26.7%) and 147,431,220 of 2,693,850,004 with `asm20` (5.5%). We lowered the limits of FastGA on identity and on chain coverage together, so we cannot separate them.
- We did not measure the default mode of `impg depth` on human haplotypes, where every sample has two and the second defect above concerns every sample.
- We did not run the 176 haplotypes of the paper, and we did not test `impg depth` on SYNG or wfmash alignments.

## Checks

- Numbers. We reran the old command of the paper with impg 46ffa18, and its summary is byte for byte the file from which we took the 4 percentages. We looked up the numbers of this page in `results/` with `check.py`. Of the 612 numbers with a thousands separator 601 are in the tables and 11 are positions or times from the logs, listed in `check.py` with their source. Of the 457 percentages and decimals 409 are in a table line that also holds another number of the same sentence, 9 are the ratio of two numbers next to them, and we compared the other 39 with the tables by eye, and the 61 whole percentages too.
- Causes. We assigned a cause to all 104,165,707 bp of test A and to all bases of test B that are in another class, and to all 639,408,210 pairs that the rows leave out. The copies of repeated sequence that impg removes are measured on all pairs. For the alignments that one aligner lacks we tried other settings on all 48 haplotypes, and 1.6% of the columns that FastGA lacks and 26.7% of those that minimap2 `sens` lacks stay without a cause.
- Methods against a known answer. Our count equals bedtools on the 810,119 intervals of the 47 samples. Region mode equals our count at every base for two files. In the eight PAF files all 251,111,299,993 aligned columns agree with the bases of the sequences (`results/columns.tsv`). The k-mer counter equals a direct count at all 6,127 bases of six small sequences for k of 11, 31 and 101 (`results/kmers.test.tsv`). We did not check the aligners on simulated sequences with known homologs.
- Choices. We chose `sens` by the coverage of the outgroup sequences, and we give the classes without them and with `asm20` next to it. We chose 30 kb by the number of samples along the chromosome end, and we give k-mers of two lengths and both rules of counting. No measurement supports three other choices, the limits for a copy of the rDNA unit (500 bp and 80% identity) and the 100 columns of an identity block.
- Reruns. We ran the steps from 04 on again for this version, and the 24 files with the samples of every base that both rounds wrote are byte for byte the same. Step 05 with the final scripts gives the same tables byte for byte. Step 07 ran in parts, four of the FastGA runs with an earlier version of the script and the other two and all counts with the final one. We ran `-f2 -S` with both, and the files are the same.
