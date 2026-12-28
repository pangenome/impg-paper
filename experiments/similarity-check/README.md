# similarity-check: `impg similarity` against odgi, edlib, ksw2, numpy and R

## Question

We write in the paper that `impg similarity` computes the pairwise identity of the homologs of a region and their principal components (Fig. 2d).
A homolog is a sequence that `impg query` returns for a region of S288C, and one haplotype can have several homologs in a region.
Until now we had compared `impg similarity` only with itself, SYNG input against FastGA input (/home/guarracino/git/impg-paper/experiments/syng-commands/06-similarity.sh).
Here we compare every output column with programs that are not impg.
We used the five gene regions of the paper and 1,225 windows of 10 kb that cover the 16 nuclear chromosomes of S288C, with all 48 haplotypes (43 of S. cerevisiae and 5 of three other species).

## Answer

In the paper we should call the column `estimated.identity` identity, and give its full name at first use, gap-compressed identity.
Gap-compressed identity is the number of matching bases divided by matches plus mismatches plus gaps, where each gap counts once, whatever its length.
The value that impg prints often differs from the gap-compressed identity of the best alignment of the two sequences alone.
Of 1,357,983 pairs of sequences in the windows, 261,747 (19.3%) differ by more than 0.01 from the best alignment that ksw2 finds.
Of the 1,090,988 pairs between S. cerevisiae haplotypes, 140,218 (12.9%) do.
Two things make this difference, and we know only of the first that it is an error.
First, impg counts one gap several times when other sequences of the region hold bases inside it.
This lowers the identity by more than 0.01 in 161,156 pairs of the windows, and we can fix it in impg.
Second, impg aligns all homologs of the region together, and in this common alignment two sequences can stand in another way than in the best alignment of the two.
When we count every gap once, 139,037 pairs (10.2%) still differ by more than 0.01: 46,996 of 1,090,988 pairs of S. cerevisiae (4.3%), 19,374 of 158,362 pairs with S. paradoxus (12.2%) and 72,667 of 108,633 pairs with S. eubayanus or S. kudriavzevii (66.9%).
We do not know for the yeast pairs which of the two alignments is right.
In simulated regions with a known alignment of every pair the answer depends on the distance (section on the truth in Test B).
In 12 regions of 10 kb the common alignment is nearer to the truth in 939 of 983 pairs of a S. cerevisiae-like and a far sequence where the two disagree, and the best alignment of the pair is nearer in 385 of 385 pairs with a S. paradoxus-like sequence.
So the fix of the gap count does not bring every pair to the value of its best alignment.
After it, 117,248 of 385,394 pairs with a partial homolog (30.4%), 84,346 of 292,906 pairs with a gap of 50 bp or more (28.8%), and 561 of the 1,128 pairs of haplotypes in the CUP1 region still differ by more than 0.01.
In CUP1 the median over the 1,128 pairs is 0.9596 as printed, 0.9796 when we count every gap once, and 0.9930 in the best alignment of each pair.
When we want the identity of two sequences alone, we must run impg on two haplotypes at a time (`--subset-sequence-list`), and then 6,729 of 6,730 pairs with S288C are within 0.01 of ksw2.
A reader who has only the output of impg can use this rule: where `jaccard.similarity` is at least 0.95, `estimated.identity` is within 0.01 of the best alignment, in 855,646 of 856,306 pairs of the windows and in 1,692 of 1,692 pairs of the gene regions.

We fixed the gap count in impg 26e3327 (2026-12-28) and drew Fig. 2d again, and we must write in the paper which build of impg we used.
The numbers of this README are those of impg 46ffa18, before the fix, and "with every gap counted once" is what the fixed impg prints.
SPOA, the library that makes the common alignment, can return an alignment below its own best score.
The default build of impg (`cargo build --release`) runs SPOA with the vector instructions of the processor, which handle several numbers at once, and a build with PORTABLE=1 runs it without them.
We ran both builds on all regions, and their identities differ by more than 0.01 in 61,369 pairs of the windows (4.5%).
With SPOA 4.1.6 and vector instructions we get the values of the PORTABLE=1 build in every pair.
impg computes the components of Fig. 2d correctly, but from the Jaccard similarity and not from the identity.

![(a) Share of the pairs of sequences of the windows that differ from ksw2 by more than a value. (b to d) Identity between the 48 haplotypes in the CUP1 region as impg prints it, with every gap counted once, and from ksw2.](fig-similarity-check.png)

| column | can we trust it | for what |
|---|---|---|
| `group.a.length`, `group.b.length` | Yes. We projected the regions through the PAF without impg and got the same 58,032 homologs, 57,664 with the same ends and all within 34 bp. odgi gives other lengths for 0 of 1,361,952 pairs. | Bases of the homologs of each group, with the unaligned bases between the aligned pieces that impg joins into one homolog (`-d 25k` joins pieces up to 25 kb apart). |
| `intersection`, `jaccard.similarity`, `cosine.similarity`, `dice.similarity`, one homolog per haplotype | The count is right. odgi gives the same values on the same alignment for 1,361,952 of 1,361,952 pairs of sequences. The common alignment itself misses shared sequence in some regions. The Jaccard similarity is more than 0.1 below the one of ksw2 in 15,581 of 1,357,983 pairs of the windows (1.1%) with all matches, which includes chance, in 8,037 (0.59%) with the matches in stretches of 70%, and in 5,216 (0.38%) with the matches in exact runs of 20 bp. | How much sequence two haplotypes share. Every missing base lowers them, so they mix copy number, length and identity. |
| the same four, haplotypes with several homologs | Not always. 528 of 30,965 pairs are too high, by up to 971 bases and 0.137 of Jaccard. | The same, after we fix the rule in impg. |
| `estimated.identity` | Yes where `jaccard.similarity` is at least 0.95 (660 of 856,306 pairs of the windows and 0 of 1,692 pairs of the gene regions differ from ksw2 by more than 0.01). Yes for two S. cerevisiae homologs that both cover the region and have no gap of 50 bp or more (class "none" of Test B, which also leaves out inversions, haplotypes with several homologs, and 5% or more of mismatches): 178 of 764,001 such pairs of the windows differ by more than 0.01. Only 13 of the 2,352 pairs of CUP1 and ENA, the regions of Fig. 2, belong to this class. Over all pairs of the windows 261,747 of 1,357,983 differ by more than 0.01, 260,036 downwards and 1,711 upwards, and 139,037 still do when we count every gap once. For haplotypes with several homologs 12,839 of 30,699 pairs differ by more than 0.01 from ksw2 on their homologs one to one. | Identity of the aligned bases in the common alignment, without the length of the gaps. |
| `PC.value`, `PC.rank` 1 and 2 | Yes, up to the sign of the axis. numpy and R give the same coordinates within 0.000005 in all 1,230 regions, except the second axis of one window with 3 haplotypes, where the true coordinates are 0. | Position of the haplotypes by 1 - Jaccard, that is by shared sequence and not by identity. |
| `PC.value`, `PC.rank` 3 and 4 (only with `--pca-components`) | Yes, up to the sign of the axis, within 0.000053 of numpy in all regions. | The same. |
| `PC.value`, `PC.rank` 5 to 10 (only with `--pca-components`) | Not always. 37 axes in 37 windows hold a wrong vector. | We should not use them before the fix. |
| the columns of `--distances` | Yes. They are 1 minus the columns above within 0.0000001 (tested on the five gene regions). | The same as the columns above. |

## Definition of every output column

We read the definitions in src/commands/similarity.rs of https://github.com/pangenome/impg at commit e311b66.
impg aligns all homologs of the region together, the longest first (partial order alignment with the library SPOA, `--gfa-engine poa`), and counts on the columns of this one alignment.
We call it the common alignment.
For two sequences, M is the number of columns where both hold the same base, X the number of columns where they hold different bases, G the number of bases that face a gap in the other sequence, and g the number of gaps, which are runs of such columns.
The two lengths La and Lb add up to 2M + 2X + G.

| column | definition | with M, X, G and g |
|---|---|---|
| `chrom`, `start`, `end` | the region of `-r` or `-b` | |
| `group.a`, `group.b` | without `--delim` one homolog as `sequence:start-end` on the forward strand (impg does not print the strand), with `--delim '#' --delim-pos 2` one haplotype with all its homologs | |
| `group.a.length`, `group.b.length` | bases of the homologs of the group after `-d` joins their pieces | La, Lb |
| `intersection` | bases that the two groups share | M |
| `jaccard.similarity` | shared bases over the bases that either group holds | M / (M + 2X + G) |
| `cosine.similarity` | shared bases over the geometric mean of the two lengths | M / sqrt(La Lb) |
| `dice.similarity` | twice the shared bases over the sum of the two lengths | M / (M + X + G/2) |
| `estimated.identity` | gap-compressed identity | M / (M + X + g) |
| `jaccard.distance`, `cosine.distance`, `dice.distance`, `estimated.difference.rate` with `--distances` | 1 minus the four values above | |
| `group`, `PC.rank`, `PC.value` with `--pca` | coordinate of the haplotype on each axis of a classical multidimensional scaling of 1 - `jaccard.similarity`, two axes by default | |

Pairs without a shared base have no row unless we give `--all` (1,815 pairs of sequences and 8 pairs of haplotypes with several homologs), and every other pair has two rows with the same values.
For two haplotypes with several homologs impg counts the matches of a column as the smaller of two numbers, the pairs of equal bases (the sum over the bases of copies in one haplotype times copies in the other) and the number of sequences of the haplotype that has fewer there.
What BLAST calls identity is M / (M + X + G), matches over all columns of the alignment, and `impg similarity` does not print it.
Classical multidimensional scaling is "also known as principal coordinates analysis (Gower, 1966)" (`?cmdscale` in R 4.5.3), so the axes are principal coordinates of the Jaccard distances.
`--pca-measure` accepts jaccard, cosine and dice, and not the identity.

## Data and programs

- Sequences: octopus01:/moosefs/guarracino/tmp/impg-paper/night-recheck/input/sub48.fa, 572,101,780 bp, 48 haplotypes of 47 strains (43 haplotypes of S. cerevisiae, 3 of S. paradoxus, 1 of S. eubayanus, 1 of S. kudriavzevii).
- Alignments: octopus01:/moosefs/guarracino/tmp/impg-paper/night-recheck/input/sub48.paf, FastGA with CIGAR.
- Gene regions: ACT1, ASP3, CUP1, ENA and MAL1 (y12.candidates.bed in the same directory), 243 homologs and 5,784 pairs of sequences.
- Windows: 57,789 homologs and 1,357,983 pairs of sequences.
  The last window of a chromosome is shorter than 10 kb, except on chrIX, where we joined its last 36 bp to the window before because `impg query` refuses regions below 101 bp.
- impg: octopus01:/moosefs/guarracino/tools/impg-main-46ffa18/impg, built with PORTABLE=1, so SPOA runs without vector instructions.
  Between 46ffa18 and e311b66 only src/commands/genotype.rs differs.
  On 2026-12-28 at 10:32 CET main is at 323d957, 12 commits after e311b66 and one after 71b79f3, with the same src/commands/similarity.rs, the same src/graph.rs, and the same versions of nalgebra and SPOA.
- Commands: `impg similarity -r REGION -d 25k --gfa-engine poa --delim '#' --delim-pos 2`, the same with `--pca` (/home/guarracino/git/impg-paper/experiments/yeast235/05-region.sh lines 102 and 103 at commit dd9523b), and both without `--delim`.
- Other programs: odgi v0.9.0, edlib v1.2.7, ksw2 at commit 289609b, WFA2-lib at commit add8f26, numpy 2.5.5 on Python 3.12.16, R 4.5.3, nalgebra 0.33.3 and 0.34.2, SPOA at commit 08957f6 and 4.1.6.

## Test A: the measures from the graph

We wrote three graphs of every region.
The first is the graph of `impg query -o gfa --gfa-engine poa`.
The second is the common alignment with one node per column and base (we made it with maf2gfa.py from `impg query -o maf`).
The third is the second graph after gfaffix, the program that impg runs on its graphs to merge equal neighbouring nodes.
We ran `odgi build` and `odgi similarity` on each graph, with and without `-D '#' -p 2`, and compared every shared column of every pair (06-odgi-compare.py, tables/a.summary.tsv).

| graph and pairs | pairs | intersection differs | largest difference in bases | Jaccard | cosine | dice |
|---|---|---|---|---|---|---|
| alignment, pairs of sequences, gene regions | 5,748 | 0 | 0 | 5e-07 | 6e-07 | 5e-07 |
| alignment, pairs of sequences, windows | 1,356,204 | 0 | 0 | 5e-07 | 6e-07 | 5e-07 |
| alignment, haplotypes with one homolog, gene regions | 5,223 | 0 | 0 | 5e-07 | 6e-07 | 5e-07 |
| alignment, haplotypes with one homolog, windows | 1,293,055 | 0 | 0 | 5e-07 | 6e-07 | 5e-07 |
| alignment, haplotypes with several homologs, gene regions | 274 | 1 | 1 | 0.000732 | 0.000375 | 0.000375 |
| alignment, haplotypes with several homologs, windows | 30,691 | 527 | 971 | 0.137 | 0.102 | 0.101 |
| `impg query -o gfa`, pairs of sequences, gene regions | 5,748 | 2,126 | 25 | 0.00542 | 0.00635 | 0.00334 |
| `impg query -o gfa`, pairs of sequences, windows | 1,356,204 | 482,405 | 98 | 0.0154 | 0.00987 | 0.00946 |
| `impg query -o gfa`, haplotypes with one homolog, gene regions | 5,223 | 1,936 | 25 | 0.00542 | 0.00635 | 0.00334 |
| `impg query -o gfa`, haplotypes with one homolog, windows | 1,293,055 | 463,384 | 98 | 0.0154 | 0.009 | 0.00875 |

On the alignment itself odgi and impg agree on every pair of single sequences, and the differences of at most 0.0000006 are the rounding of the printed digits.
We found no pair that only one of the two programs prints, and no pair with other lengths.
On the graph of `impg query -o gfa` odgi counts more shared bases, because gfaffix merges equal bases that stand in different columns of the alignment.
We measured this on every pair: the second graph has no difference, and after gfaffix it gives the same intersection as the graph of impg for all but 978 pairs of 20 windows.
In these windows we kept the graph that impg itself gives to gfaffix (22-gfaffix.sh, tables/a.gfaffix.tsv).
Before gfaffix it gives the intersection of `impg similarity` for 23,005 of 23,005 pairs, so gfaffix alone makes the difference: it merges other bases when the same alignment comes with other node lengths and node numbers.
For haplotypes with several homologs impg counts too many matches, because of the rule in the section above (see Defects of impg).
When we apply that rule to the alignment we get the value of impg for all 30,973 pairs, and when we count the bases that the two sets share we get the value of odgi for all of them.
Both programs print a column `estimated.identity`, but odgi prints 2J / (1 + J) under it, where J is the Jaccard similarity.
This is the dice value (largest difference between the two columns of odgi 0.000001), so it differs from the column of impg by up to 0.946, and we did not use odgi to test the identity.

## Test B: the identity

We took every homolog from the alignment that impg writes and compared it with the bases that we cut from sub48.fa without impg (0 of 58,032 differ, 11-checks.py).
This test takes the ends from impg, so we also projected every region through the CIGARs of sub48.paf with our own program and joined the pieces up to 25 kb apart (29-projection.sh, tables/b.projection.tsv).
We got the same 58,032 homologs and the same number per haplotype in 1,230 of 1,230 regions, with the same ends for 57,664, within 1 bp for 57,899 and within 34 bp for all.
`impg query -o fasta` returns the same bases, but it keeps the two strands apart, so it cuts 194 homologs of 75 regions in other places than `impg similarity` (194 of the 194 have pieces on both strands that together cover the same bases).
We then aligned every pair of homologs end to end with two exact aligners (pairs.cpp).
edlib finds the smallest number of edits, where every inserted or deleted base is one edit, and its identity is matches over all columns of the alignment.
ksw2 finds the best alignment under the scores that impg gives to SPOA (match 2, mismatch -4, a gap of n bases minus the smaller of 4 + 2n and 23 + n), and we count its gap-compressed identity, the definition of impg.

| `estimated.identity` minus | pairs | mean | median | 1% | 99% | range | median without sign | above 0.01 | Pearson | Spearman |
|---|---|---|---|---|---|---|---|---|---|---|
| ksw2 gap-compressed, gene regions | 5,784 | -0.0589 | -0.0064 | -0.7989 | 0.0066 | -0.9655 to 0.0943 | 0.0069 | 2,752 (47.6%) | 0.715 | 0.817 |
| ksw2 gap-compressed, windows | 1,357,983 | -0.0145 | -0.0005 | -0.3009 | 0.0000 | -0.9992 to 0.2887 | 0.0005 | 261,747 (19.3%) | 0.827 | 0.933 |
| edlib, gene regions | 5,784 | 0.2047 | 0.1472 | -0.1504 | 0.6744 | -0.5393 to 0.7648 | 0.1646 | 3,669 (63.4%) | 0.644 | 0.814 |
| edlib, windows | 1,357,983 | 0.0456 | 0.0012 | -0.0045 | 0.6261 | -0.9106 to 0.9639 | 0.0014 | 362,070 (26.7%) | 0.732 | 0.947 |

The column that follows the edit distance is `jaccard.similarity`, with a Pearson correlation of 0.974 on the gene regions and 0.971 on the windows (`estimated.identity` 0.644 and 0.732), because both count every base of a gap.
Of the pairs above 0.01 impg is higher than ksw2 in 32 of 2,752 on the gene regions and in 1,711 of 261,747 on the windows, and lower in the others.
impg prints no value for 1,815 pairs (1,779 of the windows and 36 of the gene regions), because they share no base in the common alignment.
We give them the identity 0, and all of them are above 0.01.
Without them 259,968 of 1,356,204 pairs of the windows (19.2%) and 2,716 of 5,748 of the gene regions (47.3%) are above 0.01.

Many pairs have several alignments with the best score, and an aligner returns one of them.
We aligned every pair again with WFA2-lib, another exact aligner, under the same scores (26-second.sh, tables/b.second.tsv).
It reaches the score of ksw2 in 1,363,767 of 1,363,767 pairs, and the two identities differ by more than 0.001 in 66,206 pairs and by more than 0.01 in 194, at most by 0.142.
So the counts have a small range: 261,747 (19.3%) with ksw2 and 266,505 (19.6%) with WFA2-lib as printed, and 139,037 (10.2%) and 144,200 (10.6%) with every gap counted once.
On the gene regions they are 2,752 and 2,772 as printed, and 1,486 and 1,546 with every gap counted once.

The share depends on the species of the pair (tables/b.terms.tsv and tables/b.second.tsv).

| windows, the farther species of the pair | pairs | above 0.01 as printed | with every gap once |
|---|---|---|---|
| S. cerevisiae | 1,090,988 | 140,218 (12.9%) | 46,996 (4.3%) |
| S. paradoxus | 158,362 | 39,910 (25.2%) | 19,374 (12.2%) |
| S. eubayanus or S. kudriavzevii | 108,633 | 81,619 (75.1%) | 72,667 (66.9%) |

### Why they differ

We split the difference from edlib into four terms on every pair, and the terms add up to the difference within 0.0000001 (09-identity.py, tables/b.terms.tsv).
The first two terms are the difference from ksw2, and the last two come from the definition that edlib needs.

| term | gene regions, mean | median | pairs above 0.01 | windows, mean | median | pairs above 0.01 |
|---|---|---|---|---|---|---|
| impg counts one gap several times | -0.0395 | -0.0024 | 2,335 | -0.0098 | -0.0001 | 161,156 |
| the pair stands in the common alignment in another way than in its best alignment | -0.0193 | -0.0007 | 1,486 | -0.0047 | -0.0003 | 139,037 |
| edlib identity counts every base of a gap | 0.2747 | 0.2161 | 4,000 | 0.0639 | 0.0023 | 460,703 |
| edlib charges every gap base the same, so it finds another alignment | -0.0111 | -0.0017 | 1,547 | -0.0038 | -0.0000 | 128,159 |

An example of the first term is the CUP1 region of S288C (30,171 bp) against the one of DBVPG6044 (10,181 bp), which lacks 19,984 bp of the array.
ksw2 finds 4 gaps, the common alignment has 43 gaps between the two, and impg counts 423, because insertions of other haplotypes cut the long gap in pieces.
impg prints 0.9486, the count with every gap once is 0.9839, and ksw2 gives 0.9942.

Only a base of another sequence can cut a gap of the pair, so the first term comes from the other sequences of the region.
For the second term we took all pairs that are more than 0.01 from ksw2 although we count every gap once, 139,037 of the windows and 1,486 of the gene regions, and aligned the two sequences of each pair alone with SPOA, the library that makes the common alignment (25-alone-all.sh, tables/b.alone.all.tsv).
Alone, 2,403 of these 140,523 pairs (1.7%) are still more than 0.01 from ksw2, so for all others this term comes from the other sequences of the region too.
We aligned these 2,403 pairs again with a corrected SPOA (next section), which returned the best score in all of them (tables/b.alone.fixed.tsv).
2,342 come within 0.01 of ksw2, so an error of SPOA explains them, and the other 61 have several alignments with the best score.
We also ran impg itself with two haplotypes: we ran `impg similarity` on S288C and one other haplotype alone (`--subset-sequence-list`, 15-alone.sh), for every haplotype in the gene regions and for every window pair of S288C with one homolog each that differs from ksw2 by more than 0.01.

| pairs with S288C | pairs | identity, all 48: median difference from ksw2 | above 0.01 | identity, alone | above 0.01 | Jaccard, all 48 | above 0.01 | Jaccard, alone | above 0.01 |
|---|---|---|---|---|---|---|---|---|---|
| gene regions, one homolog each | 180 | 0.02860 | 126 | 0.00000 | 0 | 0.00033 | 15 | 0.00000 | 2 |
| gene regions, several homologs | 52 | 0.00260 | 14 | 0.00176 | 2 | 0.02796 | 50 | 0.02307 | 50 |
| windows, one homolog each | 6,550 | 0.02744 | 6,550 | 0.00002 | 1 | 0.01730 | 4,353 | 0.00015 | 143 |

Alone, all but 1 of the 6,730 pairs with one homolog each are within 0.01 of the identity of ksw2.
The small differences that stay have two causes.
The first is an error in SPOA (next section): 146 of these pairs still differ by more than 0.01 in the identity or in the Jaccard similarity, and in 146 of them the alignment of SPOA scores below the one of ksw2 (tables/b.alone.scores.tsv).
The second is pairs with several best alignments.
With the error corrected, SPOA and ksw2 reach the same best score in all 6,730 pairs, and 347 of them still differ by more than 0.001 in the identity (at most 0.0093), because two alignments with the same score can place the gaps in different ways.

### SPOA can return an alignment that is not its best

SPOA adds the homologs to the common alignment one by one.
For each homolog it computes the best score, and then it reads the alignment with this score back from its matrices.
We ran the same homologs in the same order through SPOA without impg (spoa.cpp, 21-spoa.sh), and we compared the best score with the score of the alignment that SPOA returns.
With the SPOA commit that impg uses, our program writes the alignment of impg byte by byte in all 1,230 regions, so this happens inside impg too.
With vector instructions it gives the counts of the vector build of the same impg commit, which we ran on all 1,230 regions: the intersection and the identity are the same in 1,363,767 of 1,363,767 pairs (27-vector.sh, tables/b.vector.tsv).
We added 56,802 homologs with each of four builds of SPOA (tables/b.spoa.sequences.tsv and tables/b.spoa.tsv).

| build of SPOA | homologs below the best score | largest loss | windows, identity as printed: pairs above 0.01 from ksw2 | windows, every gap once | windows, Jaccard from runs of 20 bp lower by more than 0.1 | gene regions, as printed | every gap once | Jaccard lower |
|---|---|---|---|---|---|---|---|---|
| 08957f6 without vector instructions, as in our impg binary (built with PORTABLE=1) | 6,083 | 1,852 | 261,747 | 139,037 | 5,216 | 2,752 | 1,486 | 96 |
| 08957f6 with vector instructions, as `cargo build --release` compiles it by default | 5,858 | 19,276 | 280,161 | 150,155 | 7,128 | 2,732 | 1,376 | 96 |
| 4.1.6, the newest, with vector instructions | 6,083 | 1,852 | 261,747 | 139,037 | 5,216 | 2,752 | 1,486 | 96 |
| 08957f6 with our correction (spoa.patch) | 0 | 0 | 268,243 | 143,309 | 5,285 | 2,695 | 1,337 | 91 |

SPOA charges a gap of n bases the smaller of 4 + 2n and 23 + n, and it keeps one matrix for each of the two.
When it reads a gap back it goes on as long as one of the two matrices allows it, so it can start in one matrix and go on in the other, and then the gap ends at the wrong base.
The shortest example that we found has 7 and 4 bases: for GCAGTGG and GGCT the best score is -16, SPOA returns an alignment with the score -18, and `impg similarity` prints the identity 0.4 instead of 0.5.
We changed three conditions so that a gap stays in its matrix, and then every homolog got the best score.
On the 6,730 pairs of S288C alone the best score of SPOA equals the one of ksw2 in 6,730, SPOA returned a lower one in 3,551, and with the correction in 0 (tables/b.spoa.alone.tsv).

The vector build has a second error: it stops a long gap as soon as one of the two matrices does.
So two builds of impg 46ffa18 print different values: the identity differs by more than 0.01 in 61,369 of 1,357,983 pairs of the windows and in 735 of 5,784 pairs of the gene regions.
Of the five gene regions the median identity over the pairs of sequences changes most in MAL1, from 0.8274 without to 0.8152 with vector instructions.
SPOA corrected the second error in commit 7bb70e7, released in 4.1.5.
With 4.1.6 and vector instructions we get the values of the build without them in all 1,363,767 pairs, and the source file of the engine without vector instructions is the same in both versions of SPOA.
We compiled with `-march=native` on one type of processor (AMD EPYC 7402P) and did not test others.
The two errors of SPOA explain little of the second term of the difference from ksw2.
With both corrected and every gap counted once, 143,309 pairs of the windows are more than 0.01 from ksw2, against 139,037 before (1,337 against 1,486 on the gene regions).
The correction moves the identity by more than 0.1 downwards in 1,118 pairs of the windows and upwards in 956.
The second term comes from the other sequences of the region, because 138,120 of the 140,523 pairs above are within 0.01 of ksw2 when SPOA aligns the two sequences alone.

### Which of the two alignments is nearer to the truth

For the yeast pairs nobody knows the true alignment, so we simulated regions where we know it (28-truth.sh, tables/b.truth.tsv).
In each region 43 sequences like S. cerevisiae, 3 like S. paradoxus and 2 far ones evolve from one ancestor by substitutions and gaps, and every base keeps its origin, so the true alignment of every pair is known.
We ran impg and ksw2 on 12 regions in each of 6 sets: 4 kb, 10 kb, 10 kb with half and with twice as many gaps, 10 kb with far species that are nearer, and 10 kb with deletions of 200 to 3,000 bp and insertions of 300 to 3,000 bp in the S. cerevisiae-like sequences.
For each pair we compared three values with the true gap-compressed identity: the one that impg prints, the common alignment with every gap counted once, and ksw2.
Here are the pairs with a S. cerevisiae-like sequence in three of the sets.
In the table a number in parentheses counts the pairs more than 0.01 from the truth, and the last three columns count the pairs where the common alignment with every gap once and ksw2 are more than 0.01 apart, and which of the two is nearer to the truth.

| set | pair with | pairs | true identity, median | impg as printed, mean minus truth | every gap once | ksw2 | apart | common alignment nearer | ksw2 nearer |
|---|---|---|---|---|---|---|---|---|---|
| 10 kb | S. cerevisiae | 10,836 | 0.9903 | -0.0006 (2) | -0.0003 (0) | -0.0000 (0) | 0 | 0 | 0 |
| 10 kb | S. paradoxus | 1,548 | 0.8700 | -0.0077 (473) | -0.0043 (275) | +0.0023 (0) | 385 | 0 | 385 |
| 10 kb | far | 1,032 | 0.7610 | -0.0035 (343) | +0.0005 (213) | +0.0206 (1,032) | 983 | 939 | 44 |
| 10 kb with nearer far species | S. cerevisiae | 10,836 | 0.9903 | -0.0005 (0) | -0.0003 (0) | -0.0000 (0) | 0 | 0 | 0 |
| 10 kb with nearer far species | S. paradoxus | 1,548 | 0.8700 | -0.0051 (253) | -0.0020 (0) | +0.0023 (0) | 3 | 1 | 2 |
| 10 kb with nearer far species | far | 1,032 | 0.8225 | -0.0086 (404) | -0.0045 (76) | +0.0075 (209) | 637 | 403 | 234 |
| 10 kb with long gaps | S. cerevisiae | 10,836 | 0.9902 | -0.0182 (5,182) | -0.0071 (1,737) | -0.0051 (834) | 1,883 | 463 | 1,420 |
| 10 kb with long gaps | S. paradoxus | 1,548 | 0.8700 | -0.0132 (774) | -0.0054 (153) | +0.0013 (34) | 376 | 8 | 368 |
| 10 kb with long gaps | far | 1,032 | 0.7608 | -0.0026 (388) | +0.0055 (401) | +0.0210 (1,018) | 770 | 740 | 30 |

For a far sequence the best score is not the true alignment: ksw2 lines up more equal bases than evolution kept, so its identity is too high, by 0.021 on average in the regions of 10 kb.
With far sequences that are nearer (true identity 0.82 instead of 0.76) the common alignment is nearer to the truth in 403 of 637 pairs, and ksw2 in 234.
With a S. paradoxus-like sequence ksw2 is nearer in most pairs, and also between S. cerevisiae-like sequences with long gaps (1,420 of 1,883 pairs).
Between S. cerevisiae-like sequences without long gaps the two never differ by more than 0.01.
So a difference from ksw2 is not always an error of impg, above all for the 72,667 pairs with S. eubayanus or S. kudriavzevii that stay above 0.01 with every gap counted once.
The simulated sequences have no inversions and no copies, so they do not tell which alignment is right for a given yeast pair.

### Where they differ

We gave every pair the features that can make the two differ, and we measured them on the alignments of the PAF and of ksw2, not on the result.
Outgroup means that at least one of the two is not S. cerevisiae.
Diverged means that both are S. cerevisiae and at least 5% of the aligned bases differ.
Inversion means that exactly one of the two has 100 bp or more that align only on the opposite strand.
Partial means that one of the two covers less than 99% of the region.
Different parts means that the two overlap on less than half of the part of the region that the less complete of the two covers, so these pairs are partial too.
Long gap means a gap of 50 bp or more inside the ksw2 alignment.
Copies means that one of the two haplotypes has several homologs in the region.
In the table we give the pairs of the windows, the difference between `estimated.identity` and ksw2, which of the first two terms is larger on the pairs above 0.01, and how many pairs stay above 0.01 when we count every gap once (tables/b.causes.tsv, which also has the gene regions).

| feature | pairs with only this feature | median difference | above 0.01 | cut gaps larger | common alignment larger | above 0.01 with every gap once | all pairs with the feature | above 0.01 | above 0.01 with every gap once |
|---|---|---|---|---|---|---|---|---|---|
| none | 764,001 | 0.00020 | 178 (0.02%) | 122 | 56 | 117 (0.02%) | | | |
| outgroup | 108,289 | 0.00417 | 15,104 (13.95%) | 40 | 15,064 | 12,595 (11.63%) | 266,995 | 121,529 (45.5%) | 92,041 (34.5%) |
| diverged | 1,987 | 0.00519 | 515 (25.92%) | 2 | 513 | 484 (24.36%) | 34,104 | 27,708 (81.2%) | 18,094 (53.1%) |
| inversion | 146 | 0.01173 | 73 (50.00%) | 32 | 41 | 41 (28.08%) | 6,685 | 5,589 (83.6%) | 4,296 (64.3%) |
| partial | 84,863 | 0.00073 | 19,093 (22.50%) | 17,624 | 1,469 | 2,848 (3.36%) | 385,394 | 219,407 (56.9%) | 117,248 (30.4%) |
| different parts | 0 | | | | | | 5,853 | 5,810 (99.3%) | 5,621 (96.0%) |
| long gap | 76,136 | 0.00403 | 22,734 (29.86%) | 18,999 | 3,735 | 5,719 (7.51%) | 292,906 | 156,817 (53.5%) | 84,346 (28.8%) |
| copies | 6,691 | 0.00020 | 0 (0.00%) | 0 | 0 | 0 (0.00%) | 64,576 | 47,565 (73.7%) | 16,911 (26.2%) |
| several features | 315,870 | 0.01605 | 204,050 (64.60%) | 112,846 | 91,204 | 117,233 (37.11%) | | | |
| all pairs | 1,357,983 | 0.00050 | 261,747 (19.27%) | 149,665 | 112,082 | 139,037 (10.24%) | | | |

The fix of the gap count is enough for most pairs with only a partial homolog or only a long gap, but most of these pairs have a second feature.
So 30.4% of all pairs with a partial homolog and 28.8% of all pairs with a long gap stay above 0.01.
The number of copies alone changes nothing between two homologs (0 of 6,691 pairs above 0.01).
With `--delim` impg puts all homologs of a haplotype together, and we compared this value with ksw2 on the best assignment of the homologs of the two haplotypes (13-haplotypes.py, tables/b.haplotypes.summary.tsv).
On the windows 12,839 of 30,699 pairs of haplotypes with several homologs differ by more than 0.01 (median -0.0048), and 6,352 still do when we count every gap once and the shared bases as odgi does.
On the gene regions the numbers are 181 and 107 of 274 pairs.
The part that stays has two causes, the common alignment and our assignment, because impg compares all homologs of a haplotype together and we compare them one to one.
In 3,056 of the 6,352 pairs of the windows the alignment is the larger part, and in 3,296 the assignment (68 and 39 of 107 on the gene regions, tables/b.haplotypes.terms.tsv).

The difference grows with the length of the longest gap of the pair, which here can also stand at an end of the alignment (tables/b.gaps.tsv).
In the first columns we take the pairs of the windows without any other feature, and in the last three all pairs of the windows.
The last column is the effect of the gap count alone, the first term.

| longest gap, bp | pairs without another feature | median difference | above 0.01 | cut gaps larger | all pairs | above 0.01 | moved by more than 0.01 by the gap count alone |
|---|---|---|---|---|---|---|---|
| 0 to 9 | 536,460 | 0.00010 | 90 (0.02%) | 82 | 604,430 | 2,919 (0.5%) | 469 (0.1%) |
| 10 to 49 | 226,792 | 0.00040 | 80 (0.04%) | 38 | 361,741 | 36,604 (10.1%) | 1,832 (0.5%) |
| 50 to 99 | 21,622 | 0.00081 | 140 (0.65%) | 30 | 54,758 | 14,146 (25.8%) | 3,252 (5.9%) |
| 100 to 199 | 9,675 | 0.00161 | 572 (5.91%) | 215 | 48,617 | 17,172 (35.3%) | 5,816 (12.0%) |
| 200 to 299 | 4,506 | 0.00286 | 559 (12.41%) | 343 | 27,195 | 11,642 (42.8%) | 4,956 (18.2%) |
| 300 to 399 | 21,815 | 0.00773 | 7,212 (33.06%) | 5,455 | 62,459 | 27,117 (43.4%) | 15,702 (25.1%) |
| 400 to 499 | 982 | 0.00857 | 425 (43.28%) | 261 | 13,399 | 6,963 (52.0%) | 3,947 (29.5%) |
| 500 to 999 | 4,122 | 0.01167 | 2,393 (58.05%) | 2,027 | 38,465 | 23,420 (60.9%) | 14,491 (37.7%) |
| 1,000 or more | 14,163 | 0.04741 | 11,441 (80.78%) | 10,670 | 146,919 | 121,764 (82.9%) | 110,691 (75.3%) |

The median identity over the pairs of a window is more than 0.01 below the one of ksw2 in 175 of 1,225 windows, and more than 0.01 above it in 0 (tables/b.regions.tsv).
Of the 111 windows within 30 kb of a chromosome end 41 are such windows (37%), and of the other 1,114 windows 134 (12%).

In the pairs with the largest differences the common alignment gives no shared base.
On the gene regions the largest is -0.9655, in ASP3, for the homologs of CIC#2 (1,010 bp) and CLL#2 (28 bp): ksw2 finds 28 matches and 0 mismatches.
On the windows it is -0.9992, in chrXI:510000-520000, for the homologs of AIG (15,576 bp) and CIC#2 (6,004 bp): ksw2 finds 6,000 matches, 3 mismatches and 2 gaps.
impg prints no value for these two pairs, and we count them as identity 0.
The largest differences of printed values are -0.9479 on the gene regions and -0.9914 on the windows.
impg is higher than ksw2 by more than 0.01 in 1,743 pairs, and in all 1,743 it has fewer mismatches and more gap bases (tables/b.chance.tsv).
The largest difference upwards is 0.2887, in chrVI:10000-20000, for the homologs of APG (6,328 bp) and BHH (5,154 bp), which hold different parts of the region.
ksw2 must align them end to end and lines up unrelated bases (identity 0.6300), and impg leaves these bases in gaps (0.9187).

### A rule for a reader who has only the output of impg

The classes above need ksw2, and in the regions of Fig. 2 the class without a feature is almost empty: 13 of the 2,352 pairs of CUP1 and ENA.
The column `jaccard.similarity` is in the same output, and where it is high `estimated.identity` is near ksw2 (27-vector.sh, tables/b.rule.tsv).

| `jaccard.similarity` at least | pairs of the windows | above 0.01 | pairs of the gene regions | above 0.01 | windows, vector build | above 0.01 | haplotypes with several homologs, windows | above 0.01 |
|---|---|---|---|---|---|---|---|---|
| 0.5 | 1,262,600 | 170,554 | 3,707 | 842 | 1,262,102 | 187,629 | 23,871 | 7,130 |
| 0.8 | 978,168 | 32,230 | 2,130 | 2 | 978,083 | 41,347 | 12,924 | 1,460 |
| 0.9 | 920,384 | 12,898 | 1,823 | 1 | 919,699 | 17,387 | 7,502 | 291 |
| 0.95 | 856,306 | 660 | 1,692 | 0 | 856,413 | 1,234 | 2,806 | 30 |
| 0.98 | 620,297 | 0 | 1,112 | 0 | 620,904 | 0 | 895 | 4 |

We chose 0.95 from these numbers, so we looked at the two halves of the windows apart: 457 of 370,141 pairs are above 0.01 on the odd chromosomes and 203 of 486,165 on the even ones.
The largest difference with the rule is 0.017 on the windows and 0.0027 on the gene regions.
The rule keeps 63% of the pairs of the windows and 29% of the pairs of the gene regions, and says nothing about the others.
Each gene region has pairs that follow it:

| region | pairs of homologs | without a feature | above 0.01 | `jaccard.similarity` at least 0.95 | above 0.01 |
|---|---|---|---|---|---|
| ACT1 | 1,128 | 820 | 0 | 860 | 0 |
| ASP3 | 1,176 | 0 | 0 | 306 | 0 |
| CUP1 | 1,176 | 0 | 0 | 263 | 0 |
| ENA | 1,176 | 13 | 0 | 176 | 0 |
| MAL1 | 1,128 | 1 | 0 | 87 | 0 |

### The Jaccard similarity against the best alignment of the pair

odgi reads the same alignment as impg, so with Test A we cannot see whether that alignment is good for a pair.
We computed the Jaccard similarity again from the matches of ksw2, M / (La + Lb - M).
On the windows the column of impg is lower by more than 0.1 in 15,581 of 1,357,983 pairs (1.1%), and higher by more than 0.1 in 0.
Part of this is chance, because ksw2 must align two sequences end to end and lines up bases that have nothing in common.
Between 49 unrelated windows of S288C (1,176 pairs) ksw2 reaches a gap-compressed identity of 0.619 to 0.661 and a Jaccard similarity of 0.408 to 0.450 (tables/unrelated.tsv), and 4,517 of the 15,581 pairs have a ksw2 identity below 0.7.
So we counted the shared sequence in two ways that chance hardly reaches, in both alignments.
The first count takes the matches in exact runs of 20 bp or more, and gives the unrelated windows a Jaccard similarity of 0 (median) and at most 0.016.
The second takes the matches in stretches of 64 columns of the alignment with at least 45 matches (70%), and gives the unrelated windows a median of 0.000 and at most 0.031.
With exact runs of 20 bp impg shares less than ksw2 by more than 0.1 in 5,216 of 1,357,983 pairs (0.38%) in 82 of 1,225 windows, and in 96 of 5,784 pairs of the gene regions.
With stretches of 70% it does so in 8,037 pairs (0.59%) in 121 windows, and in 118 pairs of the gene regions.
With 75% instead of 70% it is 7,434 pairs of the windows.
The exact runs miss the far species, because their sequence has few exact runs of 20 bp: 1,861 of the 8,037 pairs hold an outgroup, and 95 of the 5,216.
In 119,827 of the 266,995 pairs with an outgroup ksw2 itself shares less than 0.1 in exact runs, so there impg cannot lose 0.1.
impg shares more than ksw2 by more than 0.1 in 156 pairs with exact runs and in 352 with stretches of 70%.
The length of the exact runs changes little: 5,710 window pairs differ by more than 0.1 with runs of 15 bp, 5,372 with 20 bp and 4,852 with 30 bp.
Two examples are in chrIV:530000-540000: the homologs of AFI and BGP_1a (676 bp each) have 3 matches in the common alignment and 663 in ksw2, and those of AFI and CR85 (676 and 650 bp) have 2 and 542.
1,815 pairs have no row at all because the common alignment gives them no shared base, and for 41 of them ksw2 finds an identity of 0.9 or more over at least 100 bp.

The other sequences of the region cause this loss.
When SPOA aligns the two sequences alone, 0 of the 5,312 pairs that lose exact runs still share less than ksw2 by more than 0.1, and 1 of the 8,155 pairs that lose stretches of 70% does (25-alone-all.sh, tables/b.alone.all.jaccard.tsv and tables/b.alone.good.tsv).
impg gives the longest homolog to SPOA first, so the common alignment starts from it (src/graph.rs:495-496).
We tested its effect on every region with a pair that loses more than 0.1 in exact runs: we made the common alignment again without the longest homolog, and as a control without the shortest one (15-longest.sh, tables/b.longest.summary.tsv).
On the windows 2,092 of 4,969 pairs fall below 0.1 without the longest homolog, and 0 of 4,782 without the shortest.
On the gene regions the numbers are 8 of 94 and 0 of 83.
In chrXI:510000-520000 the homolog of AMM_1a has 35,873 bp, because its two parts of the region stand 24,869 bp apart on opposite strands.
Without it the Jaccard similarity of AIG and BHH rises from 0.0744 to 0.8198, and ksw2 gives 0.8350.
We do not know which of the other sequences cause the loss in the pairs that stay.

### The word identity in Fig. 2

In Fig. 2b and Fig. 2d we use the word for two measures.
In panel b we sum matches over alignment block length of `impg query -d 0 -o paf` (/home/guarracino/git/impg-paper/experiments/yeast235/region_summary.py), so every base of a gap inside an alignment counts and unaligned bases do not.
In panel d we draw `estimated.identity`.
The first columns are over all pairs of haplotypes, the last three over the haplotypes against S288C (tables/b.panel-d.summary.tsv and tables/b.fig2.summary.tsv).

| region | pairs of haplotypes | median as printed | every gap once | ksw2 | largest change by the fix | changed by more than 0.01 | above 0.01 from ksw2 as printed | with every gap once | panel b, median | panel d, median | largest difference b to d |
|---|---|---|---|---|---|---|---|---|---|---|---|
| ACT1 | 1,128 | 0.9921 | 0.9922 | 0.9923 | 0.0115 | 46 | 119 | 51 | 0.9925 | 0.9935 | 0.0129 |
| ASP3 | 1,081 | 0.9541 | 0.9818 | 0.9823 | 0.5157 | 649 | 653 | 171 | 0.9854 | 0.7948 | 0.9738 |
| CUP1 | 1,128 | 0.9596 | 0.9796 | 0.9930 | 0.0466 | 544 | 688 | 561 | 0.9941 | 0.9494 | 0.0662 |
| ENA | 1,128 | 0.9409 | 0.9424 | 0.9431 | 0.0035 | 0 | 175 | 141 | 0.9761 | 0.9781 | 0.0433 |
| MAL1 | 1,035 | 0.8435 | 0.9556 | 0.9615 | 0.6824 | 850 | 851 | 346 | 0.9789 | 0.9028 | 0.6838 |

`impg query -o paf` also writes a gap-compressed identity, in the tag `gi:f`.
With this tag in panel b and every gap counted once in panel d, the median difference between the two panels falls from 0.1894 to 0.0006 in ASP3, from 0.0438 to 0.0099 in CUP1, from 0.0732 to 0.0006 in MAL1, from 0.0008 to 0.0001 in ACT1 and from 0.0054 to 0.0051 in ENA.

## Test C: the components

The method in the source is classical multidimensional scaling: impg squares the distances 1 - Jaccard, centers them, and multiplies each eigenvector by the square root of its eigenvalue.
We computed the same from the matrix that impg prints, with numpy in double precision and with `cmdscale` in R, and compared 10 axes per region up to the sign of each axis (07-pca.py, tables/c.regions.tsv).
Axes 1 and 2, the ones of Fig. 2d, agree in all 1,230 regions.
The largest difference is 0.0000036 on axis 1 and 0.0000050 on axis 2, plus 0.00019 on axis 2 of window chrXII:460000-470000, which has 3 haplotypes and a true eigenvalue of 0.
Of all 12,195 axes, 70 differ by more than 0.00001, and we explain each of them (tables/c.axes.tsv).
37 axes, all of rank 5 to 10, hold the eigenvector of a negative eigenvalue and differ by 0.0046 to 0.148 (see Defects of impg).
16 axes have a true eigenvalue below 0.000001, so impg prints the noise of single precision, at most 0.00064.
17 axes hold up to 1.4% of another eigenvector, and differ by at most 0.0011.

The components describe shared sequence, which is not always the identity.

| region | axis 1, largest difference from numpy | axis 2 | variance on axis 1 | correlation of axis 1 with the total length of the homologs | correlation of 1 - Jaccard with a distance from length alone | with 1 - identity as printed | with 1 - identity of ksw2 | same map from Jaccard and from identity as printed | from identity of ksw2 |
|---|---|---|---|---|---|---|---|---|---|
| ACT1 | 0.0000002 | 0.0000001 | 58.3% | 0.818 | 0.671 | 0.981 | 0.973 | 0.931 | 0.888 |
| ASP3 | 0.0000005 | 0.0000005 | 39.0% | 0.808 | 0.981 | 0.735 | 0.361 | 0.488 | 0.525 |
| CUP1 | 0.0000005 | 0.0000002 | 62.7% | 0.918 | 0.910 | 0.454 | 0.219 | 0.499 | 0.419 |
| ENA | 0.0000006 | 0.0000002 | 69.9% | 0.965 | 0.884 | 0.393 | 0.369 | 0.447 | 0.447 |
| MAL1 | 0.0000003 | 0.0000003 | 35.9% | 0.798 | 0.826 | 0.644 | 0.438 | 0.495 | 0.377 |

The distance from length alone is 1 - (shorter / longer), what the Jaccard distance would be if the shorter homolog were a perfect part of the longer one.
The last two columns are Procrustes correlations: the correlation of the positions on the first two axes from both distances, after we rotate one map onto the other, where 1 means the same map (24-jaccard-identity.py, tables/c.jaccard-identity.tsv).
In CUP1 and ENA axis 1 follows the total length of the homologs (correlation 0.918 and 0.965), so it orders the haplotypes mostly by how much sequence they have in the region.
On the windows the median correlation of 1 - Jaccard is 0.946 with 1 - identity as printed, 0.937 with 1 - identity of ksw2, and 0.684 with the distance from length alone.
So in a typical window and in ACT1 the map from Jaccard is close to the map from the identity of ksw2 (Procrustes correlation 0.964 and 0.888), and in the other four gene regions it is not (0.377 to 0.525).

## Known answers

We made a random reference of 10 kb and 11 copies of it, 8 of them with a known change, and ran impg on the 12 sequences (05-known.sh, tables/known.tsv).
In the table we give impg with all 12 sequences, the same with every gap counted once, and impg on the two sequences alone.

| change against the reference | true identity | impg, 12 sequences | every gap once | impg, two sequences | ksw2 | edlib | true Jaccard | impg Jaccard |
|---|---|---|---|---|---|---|---|---|
| 100 single-base changes | 0.9900000 | 0.99 | 0.9900000 | 0.99 | 0.9900000 | 0.9900000 | 0.9801980 | 0.980198 |
| one deletion of 500 bp | 0.9998947 | 0.9959115 | 0.9998947 | 0.9998947 | 0.9998947 | 0.9859886 | 0.9500000 | 0.95 |
| one insertion of 500 bp | 0.9999000 | 0.9999 | 0.9999000 | 0.9999 | 0.9999000 | 0.9873618 | 0.9523810 | 0.952381 |
| a second copy of 2 kb | 0.9999000 | 0.9999 | 0.9999000 | 0.9999 | 0.9999000 | 0.9491268 | 0.8333333 | 0.8333333 |
| only the first half | 0.9998000 | 0.9848335 | 0.9998000 | 0.9998 | 0.9998000 | 0.9998000 | 0.5000000 | 0.5 |
| one insertion of 10 bp | 0.9999000 | 0.9999 | 0.9999000 | 0.9999 | 0.9999000 | 0.9998000 | 0.9990010 | 0.999001 |
| two copies each, one of the four copies with 1,000 changes | 0.9500000 | 1 | NA | NA | NA | NA | 0.9047619 | 1 |
| an inversion | NA | 0.9285426 | 0.9285426 | 0.9283198 | 0.9263791 | 0.9094403 | NA | 0.8540836 |

The three wrong values are the deletion and the half (cut gaps) and the haplotypes with two copies (hidden mismatches).

## Defects of impg

The line numbers are from commit e311b66, and they hold for 71b79f3 and 323d957 too, except in src/main.rs.
We ran one yeast example of each defect (19-defects.sh, tables/defects.tsv) and the examples with a known answer (05-known.sh).
The commands need `source /moosefs/guarracino/tmp/impg-paper/similarity-check/scripts/config.sh` on octopus02, which sets the paths.

### impg counts one gap several times (src/commands/similarity.rs:856-861 for two sequences, :1015-1020 for haplotypes)

impg counts a new gap when the state of the column changes, and a column where both sequences have a gap counts as a state (`prev_state = Some(state)`), although the comments at lines 822 and 876 say that impg ignores these columns.
So one gap becomes many when a third sequence has bases inside it, and the identity of two haplotypes depends on the other haplotypes of the region.
The identity of S288C and DBVPG6044 in CUP1 is 0.9485822 among 48 haplotypes, 0.9839 in the same alignment when we count every gap once, and 0.9942071 when we run impg on the two alone.
This lowers `estimated.identity` by more than 0.001 in 339,759 and by more than 0.01 in 161,156 of 1,357,983 pairs of the windows, and it changes no other column.
With every gap counted once 139,037 pairs of the windows are still more than 0.01 from ksw2, because the common alignment stays as it is.
Command: `$IMPG similarity -a $PAF -i $IDX --sequence-files $FA -d 25k --gfa-engine poa --delim '#' --delim-pos 2 -r 'S288C#0#chrVIII:208042-238213'`, then the same with `--subset-sequence-list` and a file that holds S288C#0#chrVIII and DBVPG6044#0#chrVIII.
Fixed in impg 26e3327: impg no longer updates `prev_state` on a column where both have a gap.
We ran the fixed impg on the 5 gene regions and the 1,225 windows, and its identity equals our count with every gap once in 1,363,767 of 1,363,767 pairs of sequences (32-gaps.py).
Pairs of the windows more than 0.01 from ksw2 go from 261,747 to 139,037, and no identity is lower than before.
For pairs of haplotypes on the 5 gene regions the identity equals our count in 5,499 of 5,500 pairs.
In the other pair (CQS_1a#0 and CRL#0 in ASP3) both haplotypes have two homologs, and impg counts one match more than we do, because of the error of the haplotypes with several homologs below.

### SPOA returns alignments below its own best score (dependency, called in src/graph.rs:473-486 and :498)

The error is in the traceback, the step that reads the alignment back from the matrices, when SPOA uses two gap costs, in the function `Convex` of src/sisd_alignment_engine.cpp:883-884, :895-896 and :906-907, and of src/simd_alignment_engine_implementation.hpp:2032-2035, :2069-2070 and :2078-2079 (commit 08957f6 of rvaser/spoa, which Cargo.lock:3038 pins through spoa-rs a036c88).
SPOA 4.1.6 of 2026-10-16 still has it, and it has the correction of the second error, the one of the vector build (commit 7bb70e7).
We found no issue or pull request of rvaser/spoa about the first error (we searched them for convex, backtrack, traceback, suboptimal, gap penalty, score and affine).
It lowers the score of 6,083 of 56,802 homologs in our binary and of 5,858 in a default build, and it changes every column, because all of them come from the common alignment.
The same function makes every other alignment of impg with SPOA (`query -o maf` and `-o fasta-aln`, the graphs of `--gfa-engine poa`, and in src/smooth.rs the smoothing of the pggb engine), and we tested only `similarity` and `-o maf`.
Command: `printf '>a\nGCAGTGG\n>b\nGGCT\n' > t.fa; printf 'b\t4\t0\t4\t+\ta\t7\t0\t7\t1\t7\t60\tcg:Z:1=3X3D\n' > t.paf; $IMPG similarity -a t.paf --sequence-files t.fa -r a:0-7 -d 0 --gfa-engine poa` gives the identity 0.4, and the best alignment (3 matches, 3 gaps) has 0.5.
Two builds of impg 46ffa18 also disagree with each other: for GCCGAACGATGGAACTAGGCTCT and GGGGGAACCCTCACTGAA the build without vector instructions prints 0.5882353, the build with them 0.5294118, and the best alignment has 0.6315789.
The Dockerfile of impg sets PORTABLE=1 (line 36) and the source install of its README does not, so the two ways to install impg can print different values.
Fix: update SPOA to 4.1.5 or later, so that the two builds print the same values, and follow only one of the two matrices inside a gap.
With this fix SPOA returns the best alignment of every added homolog, but the identity does not come closer to ksw2 on the windows (last lines of the section on SPOA in Test B).
spoa.patch does this for the engine without vector instructions (three conditions), and the vector engine needs the same change, which we did not write, on top of SPOA 4.1.5 or later.

### impg hides mismatches between haplotypes with several homologs (src/commands/similarity.rs:1007)

impg takes the smaller of two numbers as matches of a column, the pairs of equal bases and the number of sequences of the haplotype that has fewer.
When one haplotype has A and A in a column and the other has A and C, the first number is 2 and the second is 2, so impg counts 2 matches and no mismatch, although only one base of the second haplotype has a partner.
In the known answers two haplotypes with two copies each, one of the four copies with 1,000 changes, have identity 1 instead of 0.95 and Jaccard 1 instead of 0.9047619.
In yeast this hides mismatches in 528 of 30,973 pairs of haplotypes with several homologs, and it changes the shared bases, the four similarities and the components.
Command: `$IMPG similarity -a $PAF -i $IDX --sequence-files $FA -d 25k --gfa-engine poa --delim '#' --delim-pos 2 -r 'S288C#0#chrI:10000-20000'` gives 4,156 shared bases for DBVPG6044#0 and HLJ1#0, and odgi gives 3,670 on the same alignment.
Fixed in impg main 901a9cb (pull request 474, commit 4b0aafd): each base of a column pairs with at most one equal base of the other haplotype, as in odgi.
We ran the fixed impg on the 5 gene regions and the 1,225 windows (31-fixed.sh, tables/fixed.tsv).
The shared bases and the identity equal our count in 30,965 of 30,965 pairs of haplotypes with several homologs and at least one shared base, and 528 of them have another number of shared bases than before.
The other 1,355,589 pairs keep their lengths, shared bases and similarities.

### An axis can hold the vector of a negative eigenvalue (src/commands/similarity.rs:1376, nalgebra 0.33.3)

`SymmetricEigen` of nalgebra 0.33.3 (Cargo.toml:37) sometimes returns two eigenvalues in the wrong order for their vectors, so a vector with a negative eigenvalue gets a positive one and impg prints it as an axis.
We gave the same matrices to nalgebra alone (17-eigen.py): version 0.33.3 returns 42 wrong axes of 12,126 in single precision and 3 in double precision, and version 0.34.2 returns 0 in both.
impg prints 37 wrong axes on the same windows and not 42, because our matrices start from the printed distances and differ from those of impg in the last digits.
nalgebra fixed it in commit 7464d4259 (pull request 1210 of dimforge/nalgebra), and 0.34.2 is the first release with the fix.
Command: `$IMPG similarity -a $PAF -i $IDX --sequence-files $FA -d 25k --gfa-engine poa --delim '#' --delim-pos 2 -r 'S288C#0#chrV:100000-110000' --pca --pca-components 7`.
Axis 7 has the length that belongs to the eigenvalue 0.017116, but it points along the vector of the eigenvalue -0.013666.
Axes 1 and 2 are right in all 1,230 regions, so Fig. 2d is not affected.
Fixed in the same pull request with nalgebra 0.34.2: 0 wrong axes of 12,176 on the same regions, 37 before.

### The signs of the axes change between identical runs (src/commands/similarity.rs:1157-1161, only with `-b` and several windows)

impg keeps the sign of an axis along consecutive windows with the haplotype that was largest most often in the three windows before, and it breaks ties by the order of a `HashMap`, which changes from run to run.
We ran the same command 20 times on 20 simulated windows of 8 haplotypes and got 20 different outputs, which differ only in signs, and 1 output with `--polarize-n-prev 0` (10-signs.sh, tables/signs.tsv).
impg stores that haplotype as its position in the list of the window and not by name (:1076 and :1157-1184), so the rule reads another haplotype when one is missing in a window.
On yeast we ran the same command 6 times on 69 windows of S288C chrI, chrIII and chrVI and got 6 different outputs (10-signs-yeast.sh, tables/signs.yeast.tsv).
108 of 138 axes have another sign in at least one run, and no axis has another value.
The reviewer ran the same test, also got 6 different outputs, and counted 97 of 138 axes.
All 3 runs with `--polarize-n-prev 0` gave 1 output.
On 200 simulated windows the sign changed on 25 of 70 axes when one haplotype was missing in every second window, and on 0 of 98 when all were present.
For the paper we use `-r` with one region, where this rule does nothing.
Command: `bash /moosefs/guarracino/tmp/impg-paper/similarity-check/scripts/10-signs-yeast.sh 8`, or `10-signs.sh` in the same directory for the simulated windows.
Fixed in the same pull request: impg stores the name, and with equal votes the haplotype of the nearest window decides.
The 6 runs on yeast give 1 output and 0 of 138 axes with another sign, the 20 runs on simulated windows give 1 output, and with one haplotype missing in every second window 0 of 100 axes change sign (tables/fixed.signs.yeast.tsv, tables/fixed.signs.tsv).

### impg can take the strand with fewer bases for a homolog (src/main.rs:13677-13684, in 323d957 :13352-13359)

When impg merges pieces of both strands into one homolog, it compares the length of the next piece with the length of everything merged so far, with the unaligned bases between the pieces.
So the strand with more aligned bases does not always win.
Of 58,032 homologs, 253 have pieces on both strands and `impg similarity` compares 6 on the strand with fewer bases (12-strand.py, tables/b.strand.tsv and tables/b.strand.summary.tsv).
`impg query -o bed` also gives the strand with fewer bases to 6 homologs, but only 3 of them are the same.
So the BED file and the MAF file of the same query disagree on the strand of 6 homologs, for example of CR85#0#chrVII:124027-133030 in the window chrVII:110000-120000.
The BED output joins the pieces of each strand before it compares the two strands (`merge_adjusted_intervals_gap_2d`, src/main.rs:13174, when the pieces have no CIGAR), and the MAF output does not.
Command: `$IMPG query -a $PAF -i $IDX --sequence-files $FA -r 'S288C#0#chrVI:160000-170000' -d 25k -o maf --force-large-region` writes the homolog of CL216 on strand +, although the pieces of `-o bed --no-merge --consider-strandness` give strand - (pieces on +: 1,915 bp, on -: 6,044 bp).
Fix: add up the aligned bases of each strand and take the larger sum.

## What to change in the paper

The line numbers are from /home/guarracino/git/impg-paper/drafts/bioinformatics-2027-01/sections at commit 4aaca86, and they are the same as at dd9523b.

- 04.results.tex:43, "`impg similarity` computes the pairwise identity of the homologs and their principal components": the first half holds when we name the measure, and the second half must change.
  We propose "`impg similarity` aligns the homologs of the region together, computes the gap-compressed identity and the Jaccard similarity of every pair of haplotypes, and places the haplotypes on the principal coordinates of their Jaccard distances".
- 04.results.tex:43, the open text on the grouping of the haplotypes: we must say that the haplotypes group by the amount of shared sequence.
  On the 48 haplotypes axis 1 follows the total length of the homologs (correlation 0.918 in CUP1 and 0.965 in ENA).
- 04.results.tex:30, caption (d), "Pairwise identity of the homologs and its principal components": the components are not those of the identity.
  We propose "Gap-compressed identity between the haplotypes, and the first two principal coordinates of their Jaccard distances (`impg similarity`)".
- 04.results.tex:28 and :41, "copies and identity" and "range of lengths and identity": in panel b we use another identity than in panel d.
  We propose to draw panel b with the tag `gi:f` of the PAF, which is also gap-compressed, or to name both measures in the caption.
- Fig. 2d itself: we drew it again on 2026-12-28 with the PORTABLE=1 build of impg 26e3327, `-d 25k` and the 12 haplotypes.
  The figure of commit dd9523b comes from impg a39d01a, run on 2026-12-12 with `-d 10k`, 12 haplotypes and the older default scores of `--poa-scoring` (5,4,6,2,24,1, which commit 728afbe changed to 2,4,6,2,24,1 on 2026-12-16).
  We drew it again from /home/guarracino/git/impg-paper/experiments/hapseeds/figures-run/data/yeast12nd and got the same bytes.
  The figure of commit 01d167a (2026-12-28) comes from the PORTABLE=1 build of impg 71b79f3 with `-d 25k`, 12 haplotypes and the new scores, and we got the same bytes from /home/guarracino/git/impg-paper/experiments/figures/data/yeast12nd.
  That figure had the error of the gap count, because 71b79f3 has the same src/commands/similarity.rs.
  With 26e3327 only the identity changes: the lowest one of the 12 haplotypes goes from 0.7702 to 0.7957 in CUP1 and from 0.7713 to 0.7716 in ENA, and the principal coordinates stay the same.
  We did not check whether a39d01a was built with vector instructions.
  On the 48 haplotypes the fix changes 544 of 1,128 pairs of CUP1 by more than 0.01 and 0 of 1,128 pairs of ENA.
  After the fix 561 pairs of CUP1 and 141 pairs of ENA are still more than 0.01 from ksw2 (445 and 49 of the 903 pairs between S. cerevisiae haplotypes), so panel d would show the identity in the common alignment and not the identity of the two sequences alone.
  If we want the second in the figure, we must run impg once for every pair of haplotypes.
- 03.implementation.tex:42, "identity matrix and PCA": we propose "identity and Jaccard matrices, principal coordinates".
- 00.abstract.tex:9, "measures similarity and conservation": it holds.

## What we checked

- Numbers: 30-readme.py makes 160 sentences and table rows of this README from the tables and finds all 160 here, among them the results that the review changed.
  When we put two wrong numbers in a copy, the script reported both.
  The numbers that it does not cover are limits, versions, coordinates, line numbers, sizes and older results.
  A script that we did not keep filled the older results from the tables, and every row of those tables is the same after our reruns, except the counts of tables/threads.tsv, which we corrected.
  We compared the line numbers, versions and coordinates by hand with their source file, log or BED file.
- Causes: we measured on all the data that disagree the gap count, the common alignment and the two definitions of edlib (1,363,767 pairs), the other sequences of the region (140,523 pairs for the identity, 5,312 and 8,155 for the shared sequence in exact runs and in stretches of 70%), the error of SPOA (56,802 added homologs in four builds, and 2,403 of 2,403 pairs that still differ alone, with the corrected SPOA), the pairs with S288C that still differ when they are alone (146 above 0.01, and 347 above 0.001 with the corrected SPOA), the pairs where impg is higher (1,743 pairs), gfaffix (all pairs of Test A), the rule for several homologs (30,973 pairs), the alignment and the assignment for these haplotypes (6,459 pairs), the two strands (194 homologs, and the strand in the BED and the MAF output for 58,032) and the axes (70).
  We tested the longest homolog on 5,063 of the 5,312 pairs that lose shared sequence in exact runs, because in the other 249 it is one of the two homologs or the region itself, which impg always keeps, and for 2,963 pairs we do not know which of the other sequences cause the loss.
  We measured the signs on 69 of the 85 yeast windows of three chromosomes, those that need less than 7 GB, and on simulated windows.
- Methods against known answers: 2,000 random pairs with gaps and runs of N, where ksw2 reaches the score of a plain dynamic programming in 2,000 and the edlib distance equals its path in 2,000 (pairs.cpp --test), 3,000 random pairs where WFA2-lib reaches the score of another plain dynamic programming in 3,000 (tables/second-test.tsv), 8 known changes, 72 simulated regions with a known alignment, 1,176 pairs of unrelated windows, and two independent programs for the components (numpy and R).
  On the real data ksw2 never scores below the alignment of impg (0 of 1,363,767 pairs), and impg reaches the best score in 316,383 pairs.
  WFA2-lib and ksw2 compute the same best score in 1,363,767 of 1,363,767 pairs, and the two programs count the same matches, mismatches and gaps in the common alignment for all of them (tables/b.second.counts.tsv).
  SPOA and ksw2 compute the same best score in 140,523 of the 140,523 pairs that SPOA aligned alone.
- Choices: we varied the limits of the classes (coverage 90%, 95% and 99%, gap 50, 100 and 500 bp, diverged from 2%, from 5% or not used).
  With the limits of this README 178 of 764,001 pairs without a feature stay above 0.01, with the widest limits 22,698 of 888,053 (tables/b.choices.tsv).
  We varied the count of the shared sequence (exact runs of 15, 20 and 30 bp, stretches of 70% and 75%), the limit of the rule on `jaccard.similarity` (0.5 to 0.98), and in the simulated regions the length, the number of gaps and the distance of the far species.
  Three choices are not checked: we did not vary `-d 25k`, the window size or the scores of ksw2.
  We ran impg with one thread, and the two commands of the paper print 11,705 of 11,705 equal rows with `-t 8` in the five gene regions (23-threads.sh, tables/threads.tsv).

## What the review changed

An independent reviewer found 15 problems in the first version of this README, and all 15 were real.
We checked each on our own data and changed the following.

- The effect of the gap fix: we wrote that the fix makes the identity right for pairs with long gaps and partial homologs.
  It does not, and we now give the pairs that stay above 0.01 (117,248 of 385,394 partial pairs, 561 of 1,128 pairs of CUP1) and the way to get the identity of two sequences alone.
- The common alignment: we called its difference from ksw2 an error.
  We now call it another value, split it by species, and measure in simulated regions which of the two is nearer to the truth.
- The source of Fig. 2d: we named the wrong run.
  We drew both versions of the figure again and give impg version, merge distance and scores of each.
- The lost shared sequence: we counted only exact runs of 20 bp, which miss the far species.
  We now give three counts (15,581, 8,037 and 5,216 pairs of the windows).
- The trusted class: only 13 of the 2,352 pairs of CUP1 and ENA belong to it.
  We added the rule on `jaccard.similarity`, which a reader can apply to the output of impg.
- The 2,403 pairs that differ even when SPOA aligns them alone: we had no cause.
  We ran them with the corrected SPOA, and 2,342 come within 0.01.
- The 1,815 pairs without a row: we counted them as identity 0 without saying so.
  We now say it and give the shares without them (19.2% and 47.3%).
- The choice of the aligner: we used only ksw2 for the best alignment.
  We added WFA2-lib and give the range of the counts (19.3% to 19.6% of the pairs of the windows).
- The vector build of impg: we had tested it on five gene regions.
  We now have it on all 1,230 regions, and we limit the statement on SPOA 4.1.6 to the processor that we used.
- The signs of the axes: we had tested them only on simulated windows.
  We ran the same command six times on yeast windows and moved this point from the unknowns to the defects.
- The strand in the BED and in the MAF output: we had tested only the MAF.
  They disagree for 6 of 58,032 homologs.
- The headline: we gave only the share over all 48 haplotypes (19.3%).
  We added the share between S. cerevisiae haplotypes (12.9%).
- The table of gap lengths: it held only pairs without another feature.
  We added all pairs of the windows.
- The evidence for the lengths: our test took the ends of the homologs from impg.
  We added a projection without impg.
- The filled numbers: the script that filled them was not in this directory, and the table of `-t 8` counted header lines as rows.
  We added 30-readme.py, which checks 160 sentences and rows but not every number, and the count is now 11,705 rows and not 11,715.

## Unknown

- Which of the other sequences make the common alignment lose shared sequence in the 2,963 pairs that stay more than 0.1 below ksw2 without the longest homolog.
- Which alignment is right for the yeast pairs when the common alignment and ksw2 disagree.
  We know that ksw2 gives the best score under the scores of impg, and the simulated regions show that this is not always the true alignment.
- Why the corrected SPOA gives a few more pairs above 0.01 on the windows (143,309 against 139,037) and fewer on the gene regions (1,337 against 1,486).
- Whether SPOA 4.1.6 gives the same values on other types of processors.
- The effect of the error of SPOA on the other outputs of impg that use it: the graphs of `--gfa-engine poa`, `query -o fasta-aln`, the smoothing of the pggb engine and `impg graph`.
- `impg similarity` with other engines than `--gfa-engine poa`, with `--fast` (MinHash sketches instead of an alignment), with SYNG input, and with transitive queries.
- `--pca-measure cosine` and `--pca-measure dice`.
- The 176 haplotypes of the paper.
  We used the 48 of sub48.fa, and we drew today's Fig. 2 with 12.

## Scripts, tables and how to rerun

The scripts are in /home/guarracino/git/impg-paper/experiments/similarity-check, with a copy in octopus01:/moosefs/guarracino/tmp/impg-paper/similarity-check/scripts, and we ran them on octopus02.

| script | what it does | tables |
|---|---|---|
| config.sh | paths and programs | |
| 01-index.sh | index of the PAF, the windows, the homologs of every region as BED | |
| 02-impg.sh, 02-impg.py | 7,390 impg processes: on every region `similarity` with and without `--delim` and with 10 axes of `--pca`, and `query -o maf`, `-o gfa` and `-o fasta`, and on the gene regions also `--distances` and `--pca` with 2 axes | |
| 03-build.sh, pairs.cpp, 03-pairs.sh | edlib and ksw2 on every pair, and the counts of the pair in the common alignment | pairs-test.tsv |
| 04-odgi.sh, maf2gfa.py, 06-odgi-compare.py | Test A | a.summary.tsv, a.regions.tsv.gz, a.largest.tsv |
| 22-gfaffix.sh | the graph that impg gives to gfaffix, in the windows where our graph after gfaffix differs from the one of impg | a.gfaffix.tsv |
| 08-pairs-join.py, 09-identity.py | Test B | b.terms.tsv, b.causes.tsv, b.gaps.tsv, b.longer.tsv, b.chance.tsv, b.largest.tsv, b.examples.tsv, b.correlation.tsv, b.score.tsv, b.choices.tsv, b.curves.tsv, b.regions.tsv, b.regions.summary.tsv |
| 13-haplotypes.py, 14-fig2.py | haplotypes with several homologs, and the two identities of Fig. 2 | b.haplotypes.tsv.gz, b.haplotypes.summary.tsv, b.haplotypes.terms.tsv, b.panel-d.tsv, b.panel-d.summary.tsv, b.fig2.tsv, b.fig2.summary.tsv |
| 15-alone.sh, 15-alone.py | S288C and one other haplotype alone | b.alone.tsv, b.alone.summary.tsv, b.alone.scores.tsv |
| 15-longest.sh, 15-longest.py | the regions without their longest homolog | b.longest.tsv, b.longest.summary.tsv |
| 21-spoa.sh, spoa.cpp, spoa.patch, sched.py, 21-spoa.py | the common alignment with four builds of SPOA | b.spoa.tsv, b.spoa.sequences.tsv, b.spoa.classes.tsv, b.spoa.alone.tsv, b.spoa.alone.pairs.tsv.gz |
| 25-alone-all.sh, 25-alone-all.py | every pair that differs although every gap counts once, alone in SPOA | b.alone.all.tsv, b.alone.all.jaccard.tsv, b.alone.fixed.tsv, b.alone.good.tsv |
| 26-second.sh, second.cpp, 26-second.py | every pair again with WFA2-lib | b.second.tsv, b.second.counts.tsv, second-test.tsv |
| 27-vector.sh, 27-vector.py | the vector build of impg on every region, and the rule on the Jaccard similarity | b.vector.tsv, b.rule.tsv |
| 28-truth.sh, 28-truth.py | simulated regions with a known alignment | b.truth.tsv |
| 07-cmdscale.R, 07-pca.py | Test C | c.regions.tsv, c.summary.tsv, c.axes.tsv |
| 24-jaccard-identity.py | the map from the Jaccard similarity against the map from three identities | c.jaccard-identity.tsv |
| 17-eigen.sh, 17-eigen.py, eigen/ | the eigensolver alone | c.eigen.tsv, c.eigen.axes.tsv |
| 05-known.sh, known.py | known answers and unrelated sequences | known.tsv, unrelated.tsv |
| 10-signs.sh, 10-signs-yeast.sh, signs.py | signs of the axes, on simulated and on yeast windows | signs.tsv, signs.yeast.tsv |
| 11-checks.py, 12-strand.py | bases and strands of the homologs | b.checks.tsv, b.strand.tsv, b.strand.summary.tsv |
| 29-projection.sh, projection.cpp, 29-projection.py | the homologs without impg | b.projection.tsv |
| 19-defects.sh | one yeast example of each defect | defects.tsv |
| 18-runs.py | time and memory of the impg processes | runs.summary.tsv |
| 23-threads.sh | the two commands of the paper with `-t 8` | threads.tsv |
| 30-readme.py | compares the numbers of this README with the tables, on the laptop | |
| 16-figure.py | the figure, on the laptop | |
| 20-all.sh | every step after 02-impg.sh | |

To rerun from octopus01, with W=/moosefs/guarracino/tmp/impg-paper/similarity-check:

```bash
j=$(sbatch --parsable -p highmem -w octopus02 -c 24 --mem 100G --wrap "bash $W/scripts/01-index.sh")
bash $W/scripts/03-build.sh; bash $W/scripts/17-eigen.sh; bash $W/scripts/21-spoa.sh build; bash $W/scripts/26-second.sh build; bash $W/scripts/29-projection.sh build  # on octopus01, which has a compiler
j=$(sbatch --parsable -p highmem -w octopus02 -c 24 --mem 200G --dependency=afterok:$j --wrap "bash $W/scripts/02-impg.sh 24 200")
sbatch -p highmem -w octopus02 -c 24 --mem 200G --dependency=afterok:$j --wrap "bash $W/scripts/20-all.sh 24"
python3 -I 30-readme.py README.md tables
python3 -I 16-figure.py tables sub48.species.tsv fig-similarity-check.png  # on the laptop, with a copy of the species table ($SPECIES in config.sh)
```

An independent reviewer wrote second.cpp, projection.cpp and the first version of 28-truth.py, and ran `26-second.sh run` and the impg processes of 27-vector.sh.
We ran both again on 29 regions (the five gene regions and every 50th region) and got the same counts and the same bytes.
The intermediate files stay in octopus02:/scratch/guarracino/tmp/impg-paper/similarity-check (9.4 GB) and in octopus01:/moosefs/guarracino/tmp/impg-paper/similarity-check (0.9 GB), and we can delete them.
The impg processes of 02-impg.sh took 125.7 CPU hours, and none failed.
On one thread `impg similarity --delim '#' --delim-pos 2` takes a median of 62 s and 4.5 GB on a window of 10 kb, at most 525 s and 59.6 GB, and a median of 234 s and 25.5 GB on the gene regions.
