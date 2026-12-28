# A panel haplotype that several contigs divide: should `impg genotype` write all its contigs?

We tested this on 2026-12-28 (user: "prova") on the branch `try/genotype-all-contigs` of impg (4eb5c07), without a pull request.

## The problem

An assembly can cross a region with two contigs, for example HG00735#2 in chr13:57039180-57417863, with 101,310 bases in one contig and 243,954 in the other.
The branch of the pull request (`fix/genotype-older-bugs`, 89fd732, called base here) gives such a divided haplotype one score with all its contigs, and then writes only the largest contig.
The trial (4eb5c07, called half here) writes all the contigs, and counts a contig as a piece of the haplotype only when the bases of the contig that the region holds without an alignment are at most as many as the aligned ones.
Without this rule (called try here) 141 more contigs come out in the yeast calls, and 64 of them are wrong repeats near the end of a contig.

## Yeast

`data/yeast.tsv` holds the share of bases where both haplotypes are right, on the bases that the calls cover, for the 12 read sets of Fig. 4a,b.
With `-d 25k` writing all contigs raises strain CIH (public reads) from 0.7904 to 0.8305, and COSIGT has 0.4952 on its 406 regions, where half has 0.8467.
The four simulated sets of strain BBF go from 0.5478, 0.5308, 0.5601 and 0.5793 to 0.5523, 0.5368, 0.5785 and 0.5858.
Strain AIS goes from 0.8573 to 0.8569, and its two positive controls from 0.8726 to 0.8707 and from 0.8864 to 0.8845.

## Human

We took the 40 pairs of region and panel, of the nine tests with a SYNG index, where a panel haplotype is divided or where the candidates of base and half differ.
On them we ran every person of the tests, 2,655 calls or 5,310 haplotypes (`data/human/summary.tsv`).
A haplotype is right when its QV is above 33.

| Program | Right haplotypes of 5,310 |
|---|---|
| impg, base | 4,500 |
| impg, half | 4,500 |
| COSIGT 4b345e6 | 4,092 |
| Locityper 1.8.2 | 4,250 |

Half calls a divided haplotype in 24 of the 2,655 calls, 9 haplotypes in 7 regions (`data/human/divided.tsv`).
Writing all the contigs raises the sum of the two QV in each of the 24 calls, but the divided haplotype stays wrong in all of them (at most 22.8).
Of the 48 haplotypes of these calls the impg of the paper has 17 right, base 12, half 12, COSIGT 23 and Locityper 22.
In the impg of the paper each contig is a candidate of its own.
COSIGT keeps only the assemblies where one contig crosses the whole region, so by its rule a divided haplotype is never a candidate.

Two haplotypes make 16 of the 24 calls.
HG00735#2 is called in 9 people in chr13:57039180-57417863, and NA19650#1 in 7 people in chr12:121429096-121581023.
The two contigs of NA19650#1 have 149,983 bases, and the other haplotype of the same calls has 153,689 to 153,744, so about 3.7 kb (2.4%) are missing between the contigs.
This gives a QV of 16, which is what we measure (16.02 to 16.07).
We did not measure why the score prefers a haplotype that lacks this sequence.

## Files

- `build.sh`, `yeast.sh` (lambda01) and `human-regions.sh` (`divided.sh` on the server), `human-run.py`, `human-count.py`, `human-table.py`, `human-paper.py` (Slurm, tux06) in the order of use. `human-count.py` needs samtools in the PATH.
- `table.py` makes `data/yeast.tsv`, `lost.py` makes `data/bbf-lost.txt` (the windows that BBF loses), `divided-calls.py` counts how often a divided haplotype is right.
- `data/human/changed.tsv` has every call that differs between base and half, with the QV of the four programs.
