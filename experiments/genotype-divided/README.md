# A panel haplotype that several contigs divide: `impg genotype` writes all its contigs

The user decided on 2026-12-28 that impg must never score one thing and write another, so this is part of the pull request with the fixes of `impg genotype`.

## The problem

An assembly can cross a region with two contigs, for example HG00735#2 in chr13:57039180-57417863, with 101,310 bases in one contig and 243,954 in the other.
impg main (323d957) makes each contig a candidate of its own.
The first version of the branch (dbd0b24, called final here) gives such a divided haplotype one score with all its contigs, and then writes only the largest contig.
The version of the pull request (326341c, called contigs here) writes all the contigs in every output, and counts a contig as a piece of the haplotype only when the bases of the contig that the region holds without an alignment are at most as many as the aligned ones.
Without this last rule 141 more contigs came out in the yeast calls, and 64 of them were wrong repeats near the end of a contig.
The rule also drops some true contigs, for example a short one that is mostly an inversion.
In 2,400 random simulated panels (11,048 samples) main has 9,967 right genotypes, final 10,449 and contigs 10,440, with 13 lost and 4 won against final.
In the same panels main writes 18,019 of 22,035 contigs at the right place, final 19,645 of 22,185 and contigs 21,244 of 23,815.
The pull request is https://github.com/pangenome/impg/pull/475 (its last commit ea00596 has the same files as 326341c).

## Yeast

`data/yeast.tsv` holds the share of bases where both haplotypes are right, on the bases that the calls cover, for the 12 read sets of Fig. 4a,b.
They are from the score before 2026-12-28 20:20 CET, where one contig without a homologous interval made the whole window wrong (`/home/guarracino/git/impg-paper/experiments/fig4-independent-reads/README.md` has the new score of `contigs`, and COSIGT on all 534 regions).
The numbers below use `-d 25k`, the reads of BBF are simulated and BBF is not in the panel, the reads of AIS and CIH are public.

| Version | BBF 2X | BBF 5X | BBF 10X | BBF 30X | AIS | CIH |
|---|---|---|---|---|---|---|
| main | 0.5532 | 0.5585 | 0.5843 | 0.5736 | 0.8535 | 0.7241 |
| final | 0.5478 | 0.5308 | 0.5601 | 0.5793 | 0.8578 | 0.7904 |
| contigs | 0.5523 | 0.5368 | 0.5785 | 0.5858 | 0.8569 | 0.8248 |
| COSIGT, 406 regions | 0.4572 | 0.4976 | 0.4892 | 0.4930 | 0.7125 | 0.4952 |
| main, 406 regions | 0.5654 | 0.5708 | 0.5972 | 0.5862 | 0.8687 | 0.7380 |
| contigs, 406 regions | 0.5645 | 0.5487 | 0.5913 | 0.5987 | 0.8722 | 0.8408 |

The pull request is below main on BBF at 2X, 5X and 10X, and above main at 30X.
`windows.py` lists the windows that are right with only one of the two: 26 windows change, main alone is right in 46 pairs of window and read set, the pull request alone in 20.
Eight of the windows that main alone gets right have 20 kb or more, and in seven of them the pull request calls a haplotype of CIH, whose assembly is divided (chrVII:900165, chrXII:100181, chrV:400153, chrIX:9787, chrI:100174, chrVII:739561 and chrXVI:769856).
In chrVII:900165 both versions call the same two haplotypes, and only the pull request writes also the second contig of CIH#2 (7.9 kb), which is wrong for BBF and makes the whole window of 177 kb count as wrong.
`divided-calls.py` counts the called divided haplotypes of BBF in windows of 10 kb or more: 33 right and 37 wrong, against 1,079 and 327 for the whole ones.

## Human

We compared the candidates of final and contigs in all 1,182 pairs of region and panel of the nine tests with a SYNG index (`regions.py`), and they differ in 45.
On these we ran every person of the tests, 2,848 calls or 5,696 haplotypes (`data/human/summary.tsv`).
A haplotype is right when its QV is above 33.

| Program | Right haplotypes of 5,696 |
|---|---|
| impg, final | 4,992 |
| impg, contigs | 4,993 |
| COSIGT 4b345e6 | 4,841 |
| Locityper 1.8.2 | 4,739 |

The version with all contigs calls another pair in 30 of the 2,848 calls, wins 2 right haplotypes and loses 1, all three in chr17:43136966-43423832.
In these regions impg has fewer right haplotypes than COSIGT in 20 of the 63 pairs of test and region (52 haplotypes) and more in 21 (204 haplotypes), and against Locityper fewer in 20 (46) and more in 27 (300).
The largest losses are chr20:64102394-64242253 (88 right, COSIGT 98, Locityper 92, of 100), chr12:121429096-121581023 in the new people (45, 52, 53, of 68) and chr7:107923799-108003187 in the new people (30, 35, 33, of 68).
In chr12 the cause is the divided haplotype NA19650#1, in the other two impg calls another whole haplotype and we did not measure the cause.

Contigs calls a divided haplotype in 24 calls, 9 haplotypes in 7 regions (`data/human/divided.tsv`).
Writing all the contigs raises the sum of the two QV in each of the 24 calls, but the divided haplotype stays wrong in all of them (at most 22.8).
Of the 48 haplotypes of these calls main has 17 right, final 12, contigs 12, COSIGT 23 and Locityper 22.
COSIGT keeps only the assemblies where one contig crosses the whole region, so by its rule a divided haplotype is never a candidate.
Two haplotypes make 16 of the 24 calls: HG00735#2 in 9 people in chr13:57039180-57417863, and NA19650#1 in 7 people in chr12:121429096-121581023.

## Why the score prefers a haplotype that lacks sequence

`why-divided.py` compares, for each of the 24 calls, the divided haplotype with the panel haplotype of one contig that has the highest QV for the same true haplotype (`data/human/why.tsv`).
The divided haplotype has the higher score in 24 of 24.
The reads of the missing part do not reach the region: in the 11 calls where the panel holds a right haplotype, the syncmers that the divided haplotype lacks have 10% to 48% of the expected coverage (median 27%).
So a haplotype without this part fits the reads better than the right one.
When we add the missing syncmers to the divided haplotype its score falls in 23 of the 24 calls.
In the other 13 calls the panel haplotypes of one contig have a QV of at most 28.7, so no program can be right there with a sequence of one contig.

## A limit on the bases that miss between two contigs

We tried to keep a divided haplotype only when at most N bases of the region miss between two of its contigs (`contig-gap.patch` on 326341c, `gaps.py` measures these bases in `data/gaps.tsv`).
With N = 2,000 the human regions win 11 right haplotypes and lose none (5,004 against 4,993), 7 of them in chr12:121429096-121581023 in the new people.
In yeast the same limit loses in five of the six read sets: BBF 0.5364, 0.5289, 0.5646 and 0.5779, AIS 0.8569 (equal), CIH 0.8021.
With N = 0 the human regions stay at 5,004, and CIH falls to 0.6602.
When we also mask the nodes of the dropped haplotypes (mask2000) BBF rises to 0.5952, 0.5877, 0.6155 and 0.6367, mostly in five windows of 89 to 177 kb where impg then no longer calls the other haplotype of CIH, but CIH falls to 0.7960 and the human regions to 4,966.
No limit wins on both, so the pull request has none.

## Files

- `build.sh`, `yeast.sh` (lambda01), `human-regions.sh` and `regions.py` (all candidates of two versions), `human-run.py`, `human-count.py`, `human-table.py`, `human-paper.py`, `why-divided.py` (Slurm) in the order of use. `human-count.py` needs samtools in the PATH.
- `random-panels.py` counts the random simulated panels.
- `table.py` makes `data/yeast.tsv`, `divided-calls.py` counts how often a divided haplotype is right, `windows.py` lists the windows that change between two versions.
- `data/human/changed.tsv` has every call that differs between two versions of impg, with the QV of all programs.
