# Fig. 4a and 4b: genotyping of yeast, with Illumina reads that did not build the assembly

Problem (user, 2026-12-21): Fig. 4b genotyped the public Illumina reads of strain AIS (ENA ERR8603840), but ScRAP (O'Donnell 2023) phased the AIS haplotypes with variants called from these same reads and polished them with Hapo-G, so the test was circular.
Task: switch to a strain whose public Illumina reads were not used to build, phase or polish its assembly, next to COSIGT on the same regions.
Since 2026-12-27 we make Fig. 4a here too, on regions of `impg partition -d 25k`, the merge distance of every command of the paper (user, 20k before).

Example: for strain CIH (PB12), ScRAP used its own run ERR8603902 (PRJEB50706).
The 1,011 Genomes project (Peter 2018, PRJEB13017) sequenced the same strain years earlier as run ERR1309301 (2,772,934,953 bp, 2x101 bp), which no assembly step used.
With the independent run, both called haplotypes are correct on 0.8269 of the window bp, with ScRAP's own run on 0.8669.

## Which short reads built each assembly

`assembly_short_reads.tsv`: one row per assembly study, with the quoted Methods sentence and the runs used.
Every assembly study that we could read polished with Illumina reads: ScRAP (Pilon three rounds, then for the 21 heterozygous diploids Illumina variants for WhatsHap phasing and Hapo-G on the phased assemblies), Istace 2017 (Pilon with about 300X of 2x250 bp, the reads ScRAP reused for its 18 re-assembled strains, Supp. Fig. 9), Yue 2017 (Pilon, 151 bp reads of PRJNA340312), Bendixsen 2021 (FMLRC, Racon, POLCA, Table S5 runs), Jenjaroenpun 2018 (Pilon with SRR453578).
Shao 2018 (BY4742): the Methods are paywalled, the Reporting Summary names no short-read polisher, so unknown.
Sources read: ScRAP Supplementary Information (MOESM1, Supplementary Methods and Supp. Fig. 9), ScRAP main-text Methods (PMC10412453), ScRAP Supp. Table 1 (MOESM4); Istace 2017 Methods (PMC5466710); Peter 2018 Methods (PMC6784862); Yue 2017, Bendixsen 2021, Jenjaroenpun 2018 full text and supplements, Shao 2018 Reporting Summary (read by a subagent, quotes for Bendixsen and Yue checked against the saved full text).

## Candidates (`candidates.py`, `candidates.tsv`)

`candidates.py` lists every S. cerevisiae strain of scrap135-outgroups with its ScRAP Supp. Table 1 source, the Illumina runs of the study that built the assembly (ScRAP PRJEB50706 by sample title, Istace PRJEB14774 by library code) and the 1,011 Genomes runs (PRJEB13017, library `BCM_<code>OSW_rN`, or sample title for the public assemblies), with depth = base count / assembly size.
ENA run lists of the three projects: `ena/` (ENA portal API, 2026-12-21).
Read length from ENA base count / read count: ScRAP runs 150 bp, Istace runs about 2x260 bp, 1,011 Genomes runs about 2x100 bp (Peter 2018: "paired-end sequencing, producing reads of 102 bases").

Heterozygous diploids with two haplotypes in scrap135 (21 strains): 20 have a 1,011 Genomes run that no assembly step used, AIS has none.

| strain | assembly source | short reads used by the assembly | independent run (1,011 Genomes) | depth |
|---|---|---|---|---|
| CIH (PB12), in the Fig. 4 panel | ScRAP de novo | yes, ERR8603902 (Pilon, phasing, Hapo-G) | ERR1309301, 2.77 Gbp | 233X |
| AIS (MC9), the old Fig. 4b strain | ScRAP de novo | yes, ERR8603840 | none | - |
| AAC, AEL, AIF, ALI, ASB, BAF, BBF, BFH, BPK, CKB, CLL, CMF | ScRAP de novo | yes, own PRJEB50706 run | one run each, 2.46 to 4.05 Gbp | 207X to 338X |
| ADM, AKR, ASN, CBM, CFF, CIC, CNT | Istace 2017 data, ScRAP re-assembly | yes, Istace PRJEB14774 run (2x250 bp) | one run each, 3.43 to 4.61 Gbp | 287X to 390X |

Homozygous fallbacks (public assemblies, all polished with short reads): an independent run exists for HLJ1, Y55, S288C, SK1, Y12, YPS128, DBVPG6044, DBVPG6765, UWOPS03-461.4, BY4742, CEN.PK113-7D (`public_independent_runs.tsv`), none for BJ4, HN1, SX2, JXXY16.1, XXYS1.4, EM14S01-3B.

Choice: CIH, because it is a heterozygous diploid already in the Fig. 4 panel (CIH#1, CIH#2), so only the reads change, not the panel and the truth.
Caveat: the 1,011 Genomes culture and the ScRAP culture are separate isolates of PB12, years apart; ScRAP reports aneuploidy changes between the two surveys in other strains (Supplementary Note 3), and loss of heterozygosity cannot be excluded.

## Run (`fetch.sh`, `run.sh`, `sub.sh`, 2026-12-27)

We run on lambda01, cores 64-127 and 192-255, 32 threads, with impg 71b79f3 (binary md5 a0756619) on the SYNG panel of 7 haplotypes that `/home/guarracino/git/impg-paper/experiments/fig4-nodeweight/run.sh` made (`lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/analysis/yeast12/genotype-22ea631/syng/yeast12-cer.syng`).
`fetch.sh` gets the reads from ENA (16 byte ranges in parallel, ENA md5 checked for all 4 files), and `sub.sh` takes the first pairs of sra.CIH.
`run.sh` cuts the panel into regions with `impg partition -w 100000`, once with `-d 25k` (the figure) and once with `-d 20k` (the figure until 2026-12-27).
It maps each read set once, genotypes it on both sets of regions with the defaults of `impg genotype`, and scores the calls with `genotype_score.py` (impg d98a430) on the Fig. 4 truth (`lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/analysis/yeast12nd/genotype/eval`).
The tables that Fig. 4a and 4b read are in `/home/guarracino/git/impg-paper/experiments/figures/data/yeast12nd/genotype/`, all others in `data/` (`data/summary.20k.tsv` is the score with `-d 20k`).

| read set | run | reads, bp | read length | used by the assembly | both correct | one correct | none correct | no call | both correct with `-d 20k` |
|---|---|---|---|---|---|---|---|---|---|
| sim.2 (Fig. 4a) | simulated from BBF, not in the panel | 161,050, 24,157,500 | 150 | no | 0.5444 | 0.3943 | 0.0369 | 0.0244 | 0.5473 |
| sim.5 (Fig. 4a) | same | 402,628, 60,394,200 | 150 | no | 0.5751 | 0.3611 | 0.0401 | 0.0236 | 0.5730 |
| sim.10 (Fig. 4a) | same | 805,248, 120,787,200 | 150 | no | 0.5743 | 0.3750 | 0.0277 | 0.0230 | 0.5713 |
| sim.30 (Fig. 4a) | same | 2,415,764, 362,364,600 | 150 | no | 0.5861 | 0.3610 | 0.0314 | 0.0215 | 0.5830 |
| sra.CIH (Fig. 4a, 4b) | ERR1309301 | 27,903,202, 2,772,934,953 | 101 (87.5% of reads) | no | 0.8269 | 0.1382 | 0.0194 | 0.0155 | 0.8185 |
| sra.CIH.sub (depth control) | first 6,462,037 pairs of ERR1309301 | 12,924,074, 1,286,119,945 | 101 | no | 0.8237 | 0.1398 | 0.0197 | 0.0169 | 0.8154 |
| ctl.CIH-ScRAP (circular control) | ERR8603902 | 8,702,210, 1,305,331,500 | 150 | yes | 0.8669 | 0.0982 | 0.0307 | 0.0042 | 0.8630 |
| sra.AIS (Fig. 4b until 2026-12-21, circular) | ERR8603840 | 8,594,580, 1,289,187,000 | 150 | yes | 0.8276 | 0.1574 | 0.0114 | 0.0036 | 0.8175 |
| pos.AIS.10 (positive control) | simulated from AIS, in the panel | 782,194, 117,329,100 | 150 | no | 0.8623 | 0.1192 | 0.0028 | 0.0157 | 0.8553 |
| pos.AIS.30 (positive control) | same | 2,346,590, 351,988,500 | 150 | no | 0.8815 | 0.1013 | 0.0021 | 0.0152 | 0.8741 |
| pos.S288C.10 (positive control) | simulated from S288C, in the panel | 816,192, 122,428,800 | 150 | no | 0.9830 | 0.0004 | 0.0006 | 0.0160 | 0.9753 |
| pos.S288C.30 (positive control) | same | 2,448,592, 367,288,800 | 150 | no | 0.9832 | 0.0002 | 0.0006 | 0.0160 | 0.9756 |

Fractions are of the scored bp: BBF 11,985,722, CIH 12,037,209, AIS 11,745,022, S288C 12,323,441 (with `-d 20k` 12,081,325, 12,132,812, 11,817,197 and 12,419,044).
We do not score a window where a true haplotype has no interval.
At the same bp (1.29 and 1.31 Gbp), independent reads give 0.8237 and the reads that ScRAP used for the assembly give 0.8669, a difference of 0.0432 (520,435 bp of 12.0 Mb).
How much of it comes from the reuse of the reads is unknown, because the read length (101 and 150 bp) and the culture differ too.
Read depth changes less: 1.29 Gbp of the independent run give 0.8237, all 2.77 Gbp give 0.8269.

Check of the score: the evaluation alignment holds each pair of haplotypes in both directions.
`impg query` keeps one of two equal records, and both when their ends differ by some bases, so `genotype_score.py` counts some stretches once and others twice.
In chrX:549049-600159, for example, 11,442 bp with 9,329 equal bases count twice for BBF#1 and CIH#2, and their identity is 0.896 and not 0.913.
We scored all windows again with our own code, which reads the alignment file without impg, in three ways: with both directions of every record, and with only one direction, once for each.
For the three CIH read sets both haplotypes are correct on the same bp in all three ways, and for sra.AIS on 0.8276, 0.8276 and 0.8287.
For BBF the values are 0.5419 to 0.5462 (2X), 0.5726 to 0.5851 (5X), 0.5799 to 0.5888 (10X) and 0.5804 to 0.5928 (30X), against 0.5444, 0.5751, 0.5743 and 0.5861 in the table.
On the 538 regions impg stays above COSIGT for BBF in all three ways, by 0.078 to 0.110.

### What the merge distance changes

The impg version changes nothing: with `-d 20k`, impg 71b79f3 gives the calls and the mosaics of impg 9d150ec (the figure until 2026-12-27) in all 761 windows of the 8 read sets that we had (sim, sra and ctl), and the same packs and GAFs after sorting.
With `-d 25k` we get 121 partitions instead of 124, and `impg genotype` types 710 windows (12,446,529 bp) instead of 761 (12,544,289 bp).
690 windows are the same in both, and each has the same status in all 12 read sets, so the whole change comes from the others.
63 windows of S288C become 20 longer ones over the same 548,316 bp.
8 windows of AIS#2 (97,760 bp) are gone, because their sequence is now in partitions that start with S288C.
In these windows both haplotypes are correct on 439,597 of 548,316 bp for sra.CIH (416,573 of 643,919 bp with `-d 20k`) and on 292,781 of 526,272 bp for sim.30 (311,457 of 621,875 bp with `-d 20k`).

## COSIGT on the same regions (`cosigt.sh`, `who_is_right.py`, 2026-12-27)

We give the same 12 read sets to COSIGT 4b345e6, in one run on 538 regions (12,028,886 bp).
These are the windows of S288C that impg typed for sim.30, without the mitochondrial chromosome (the rule of `/home/guarracino/git/impg-paper/experiments/genotype-cosigt/00-regions.sh`).
Until 2026-12-27 we used 284 regions (10,702,937 bp), made with impg d98a430 and `-d 20k`.
With impg 71b79f3 the rule gives 570 regions with `-d 20k` and 538 with `-d 25k`.
It leaves out the 150 windows of S288C outside chrMT where impg gives no call for sim.30 (128,263 bp), and we did not run COSIGT there.
If we add their 101,397 scored bp for sra.CIH, impg goes from 0.8433 to 0.8371, and COSIGT, from 0.6109 in the table below, to at most 0.6142.
The reason is that since its commit 9d4551c impg types every row of the haplotype, and not only the rows on the contig of the first one: of the 570 regions, 281 are among the 284 and 289 lie on another contig.
We score both programs with `genotype_score.py` and the same truth, and a region without a call counts as not correct.
We do not compare times, because other programs ran on the same host.

Fraction of the bp where both haplotypes are correct, on all scored regions and on the scored regions where COSIGT gives a call (`data/cosigt.cosigt.summary.tsv`, `data/cosigt.impg.summary.tsv`, `data/cosigt.regions.tsv`):

| read set | scored regions, bp | COSIGT | impg | regions with a COSIGT call, bp | COSIGT | impg |
|---|---|---|---|---|---|---|
| sim.2 | 498, 11,716,639 | 0.4628 | 0.5569 | 347, 11,371,414 | 0.4769 | 0.5545 |
| sim.5 | 498, 11,716,639 | 0.4775 | 0.5883 | 347, 11,371,414 | 0.4920 | 0.5942 |
| sim.10 | 498, 11,716,639 | 0.4873 | 0.5875 | 347, 11,371,414 | 0.5021 | 0.5854 |
| sim.30 | 498, 11,716,639 | 0.5142 | 0.5996 | 347, 11,371,414 | 0.5298 | 0.5979 |
| sra.AIS | 460, 11,492,327 | 0.7317 | 0.8427 | 330, 11,153,606 | 0.7539 | 0.8494 |
| sra.CIH | 491, 11,782,115 | 0.6109 | 0.8433 | 345, 11,448,964 | 0.6286 | 0.8466 |
| sra.CIH.sub | 491, 11,782,115 | 0.6135 | 0.8405 | 345, 11,448,964 | 0.6313 | 0.8438 |
| ctl.CIH-ScRAP | 491, 11,782,115 | 0.6193 | 0.8842 | 345, 11,448,964 | 0.6373 | 0.8887 |
| pos.AIS.10 | 460, 11,492,327 | 0.7987 | 0.8806 | 330, 11,153,606 | 0.8230 | 0.8883 |
| pos.AIS.30 | 460, 11,492,327 | 0.8014 | 0.8997 | 330, 11,153,606 | 0.8257 | 0.9079 |
| pos.S288C.10 | 538, 12,028,886 | 0.9465 | 0.9987 | 359, 11,535,787 | 0.9870 | 0.9997 |
| pos.S288C.30 | 538, 12,028,886 | 0.9472 | 0.9989 | 359, 11,535,787 | 0.9877 | 0.9997 |

COSIGT gives no call on 179 of the 538 regions (493,099 bp), the same ones in every read set.
It keeps an assembly only when its alignments, joined within 200 kb, cover the first and the last 1,000 bp of the region.
151 of these regions are shorter than 1,000 bp, so no assembly can pass.
The other 28 (1,781 to 90,391 bp) lie at most 12,985 bp from a chromosome end.

Before, on the 284 regions, both haplotypes of sra.CIH were correct on 0.6546 of the bp with COSIGT and on 0.8639 with impg.
On the 257 regions that are in both sets nothing changes for sra.CIH (COSIGT 0.6566, impg 0.8680).
The lower values of today come from the 281 other regions, where COSIGT is right on 0.2881 and impg on 0.6693 of 1,462,025 scored bp.
The impg version that makes the regions causes most of this, and not the distance: impg is right on 0.8424 of the bp of the 570 regions of `-d 20k` and on 0.8433 of the 538 of `-d 25k`.
We did not run COSIGT on the 570 regions.

Control: 246 of the 257 regions have a COSIGT call in both runs.
There 2,691 of the 2,706 calls (11 read sets) are the same as in our older COSIGT runs (2026-12-11 and 2026-12-21).
The other 15 calls (8 regions) differ because PGGB does not give the same graph twice.
From the same sequences and the same wfmash alignments it made another graph in 234 of the 246 regions against the run of 2026-12-11, and in 232 against the run of 2026-12-21.
In the cases where the graph is the same, all 136 calls and their scores are the same.

### Who is right

Number of regions where both programs, only one of them or none gives both haplotypes right.
In brackets we count the regions where only impg is right and COSIGT gives no call.

| read set | both | only impg | only COSIGT | none |
|---|---|---|---|---|
| sim.2 | 146 | 114 (76) | 33 | 205 |
| sim.5 | 162 | 136 (98) | 24 | 176 |
| sim.10 | 165 | 139 (98) | 24 | 170 |
| sim.30 | 167 | 134 (98) | 27 | 170 |
| sra.AIS | 222 | 114 (83) | 12 | 112 |
| sra.CIH | 189 | 153 (82) | 6 | 143 |
| sra.CIH.sub | 190 | 151 (81) | 6 | 144 |
| ctl.CIH-ScRAP | 196 | 157 (81) | 5 | 133 |
| pos.AIS.10 | 253 | 109 (87) | 13 | 85 |
| pos.AIS.30 | 258 | 114 (90) | 9 | 79 |
| pos.S288C.10 | 350 | 174 (166) | 1 | 13 |
| pos.S288C.30 | 351 | 180 (173) | 1 | 6 |

`data/cosigt.regions.tsv` has one row per read set and region, with the status of both programs, and with calls, scores and cause where only COSIGT is right.

### Where and why impg loses to COSIGT

A case is one region of one read set.
Only COSIGT is right in 161 of the 5,921 scored cases, in 73 different regions.
Example: in chrVIII:200167-248365 of sra.CIH the right pair is CIH#1 and CIH#2, and impg calls CIH#1 and ABA#0.
impg gives the called pair a score of 0.691 and the right pair 0.666, and ABA#0 is 0.0036 less identical to the true haplotype than CIH#2.
With error-free reads impg calls the right pair, so here the real reads cause the wrong call.

impg scores candidates, the panel intervals that share syncmers with the region.
We give each case the first cause of this table that holds, and no case is left without a cause.
The last column counts the cases where impg fails also with error-free reads (150 bp every 10 bp of the true haplotypes).

| cause | what we measure | cases | regions | also with error-free reads |
|---|---|---|---|---|
| no call | no read covers the syncmers that impg uses in the region | 12 | 6 | 11 |
| no candidate | impg scores no right pair | 13 | 7 | 13 |
| equal score | a right pair has the same score as the called pair | 3 | 1 | 3 |
| other copy | impg calls a sequence from another place of the panel | 20 | 5 | 19 |
| short candidate | the candidate of a right haplotype covers 0.24 to 0.88 of its homologous bases | 18 | 6 | 13 |
| almost the same | a right pair has a lower score, and the called pair is 0.0010 to 0.0091 less identical (median 0.0022) | 95 | 56 | 52 |

- Read errors and uneven depth do not explain 111 of the 161 cases, because impg fails there with error-free reads too.
- Almost the same: 76 of the 95 cases are reads of BBF, which is not in the panel, and 51 of them fail also with error-free reads. The other 19 are reads of AIS and CIH, which are in the panel, and only 1 of them fails with error-free reads.
- No call: in 9 of the 12 cases a right haplotype is no candidate either, because the syncmers that impg can use span at most 0.044 of the region and impg asks for 0.3. With the 13 cases without a right pair among the candidates, these are 22 of the 161 cases.
- Ty elements: 19 regions with a COSIGT call are Ty elements or LTRs over at least half of their bases (copies of the SGD repeats, `/home/guarracino/git/impg-paper/experiments/sub48/ty/01-run.sh`). There only COSIGT is right in 28 of 213 cases (0.13) and only impg in 38. In the other regions with a COSIGT call only COSIGT is right in 133 of 3,918 cases (0.03) and only impg in 424. Example: S288C has a Ty element in chrXII:587094-593230 and CIH has 214 bp there. impg asks that the shared syncmers span 0.3 of the region, they span 0.015, and impg calls a copy on chrVI.
- Sequence of another species: AIS#2 carries *S. kudriavzevii* sequence in chrVII:100165-110673 and chrVII:385536-387233 (identity 0.990 to 1.000 to CR85#0 in windows of 1 kb, `/home/guarracino/git/impg-paper/experiments/figures/data/sub48/best.AIS-2.chrVII.tsv`). It shares no syncmer with S288C that impg can use, so it is no candidate. These are 6 of the 13 cases without a candidate, and the called pair is 0.14 to 0.16 less identical.
- Truth: 7 of the 161 cases are right calls of impg. In chrXVI:769856-775890 of the four BBF and the three CIH read sets impg calls the contig CIH#2#chrXVI_7, alone or with CIH#1. minimap2 places this contig on CIH#1#chrXVI:750268-755563 (5,287 of 5,303 bases equal) and on both haplotypes of BBF (5,285 of 5,305), but the truth has no alignment for it. The truth misses 10 contigs of CIH (57,377 bp). When we add their minimap2 alignments (mapping quality 60) and score again, only this window becomes correct (6,034 bp), in these 7 read sets. The window chrXII:448879-500169 (51,290 bp) goes from none to one correct haplotype in the three CIH read sets, and no status of COSIGT changes.

The 6 regions of sra.CIH (Fig. 4b) where only COSIGT is right, 97,530 of 11,782,115 bp:

| region | bp | impg calls | right pair | cause |
|---|---|---|---|---|
| chrVII:823628-828859 | 5,231 | CIH#1, S288C#0 | CIH#1, CIH#2 | almost the same (0.0027) |
| chrVIII:200167-248365 | 48,198 | CIH#1, ABA#0 | CIH#1, CIH#2 | almost the same (0.0036) |
| chrX:489990-500166 | 10,176 | CIH#1, ABA#0 | CIH#1, CIH#1 | almost the same (0.0036) |
| chrXII:587094-593230 | 6,136 | CIH#2 of chrVI, twice | CIH#2, CIH#2 | no candidate, Ty element |
| chrXV:91959-113714 | 21,755 | CIH#2, S288C#0 | CIH#1, CIH#2 | almost the same (0.0051) |
| chrXVI:769856-775890 | 6,034 | CIH#1, CIH#2#chrXVI_7 | CIH#1, CIH#1 | other copy, but impg is right (see Truth) |
