# Fig. 4a and 4b: genotyping of yeast, with Illumina reads that did not build the assembly

Problem (user, 2026-12-21): Fig. 4b genotyped the public Illumina reads of strain AIS (ENA ERR8603840), but ScRAP (O'Donnell 2023) phased the AIS haplotypes with variants called from these same reads and polished them with Hapo-G, so the test was circular.
Task: switch to a strain whose public Illumina reads were not used to build, phase or polish its assembly, next to COSIGT on the same regions.
Since 2026-12-27 we make Fig. 4a here too, on regions of `impg partition -d 25k`, the merge distance of every command of the paper (user, 20k before), and since 2026-12-28 with `impg genotype -d 25k` too (user, its default 0 before).

Example: for strain CIH (PB12), ScRAP used its own run ERR8603902 (PRJEB50706).
The 1,011 Genomes project (Peter 2018, PRJEB13017) sequenced the same strain years earlier as run ERR1309301 (2,772,934,953 bp, 2x101 bp), which no assembly step used.
With the independent run, both called haplotypes are correct on 0.8150 of the window bp, with ScRAP's own run on 0.8464.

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

## Run (`fetch.sh`, `run.sh`, `sub.sh`, 2026-12-28)

We run on lambda01, cores 64-127 and 192-255, 32 threads, with impg 71b79f3 (binary md5 a0756619) on the SYNG panel of 7 haplotypes that `/home/guarracino/git/impg-paper/experiments/fig4-nodeweight/run.sh` made (`lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/analysis/yeast12/genotype-22ea631/syng/yeast12-cer.syng`).
`fetch.sh` gets the reads from ENA (16 byte ranges in parallel, ENA md5 checked for all 4 files), and `sub.sh` takes the first pairs of sra.CIH.
`run.sh` cuts the panel into regions with `impg partition -w 100000 -d 25k`.
It maps each read set once, genotypes it with `impg genotype -d 25k` (the figure) and with its default `-d 0` (the figure until 2026-12-28), other options default, and scores the calls with `genotype_score.py` (impg d98a430) on the Fig. 4 truth (`lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/analysis/yeast12nd/genotype/eval`).
The tables that Fig. 4a and 4b read are in `/home/guarracino/git/impg-paper/experiments/figures/data/yeast12nd/genotype/`, all others in `data/` (`data/summary.d0.tsv` is the score with `-d 0`).

| read set | run | reads, bp | read length | used by the assembly | both correct | one correct | none correct | no call | both correct with `impg genotype -d 0` |
|---|---|---|---|---|---|---|---|---|---|
| sim.2 (Fig. 4a) | simulated from BBF, not in the panel | 161,050, 24,157,500 | 150 | no | 0.5766 | 0.3633 | 0.0345 | 0.0257 | 0.5444 |
| sim.5 (Fig. 4a) | same | 402,628, 60,394,200 | 150 | no | 0.5793 | 0.3637 | 0.0331 | 0.0238 | 0.5751 |
| sim.10 (Fig. 4a) | same | 805,248, 120,787,200 | 150 | no | 0.6084 | 0.3341 | 0.0343 | 0.0232 | 0.5743 |
| sim.30 (Fig. 4a) | same | 2,415,764, 362,364,600 | 150 | no | 0.5941 | 0.3487 | 0.0364 | 0.0207 | 0.5861 |
| sra.CIH (Fig. 4a, 4b) | ERR1309301 | 27,903,202, 2,772,934,953 | 101 (87.5% of reads) | no | 0.8150 | 0.1463 | 0.0237 | 0.0150 | 0.8269 |
| sra.CIH.sub (depth control) | first 6,462,037 pairs of ERR1309301 | 12,924,074, 1,286,119,945 | 101 | no | 0.8143 | 0.1454 | 0.0241 | 0.0162 | 0.8237 |
| ctl.CIH-ScRAP (circular control) | ERR8603902 | 8,702,210, 1,305,331,500 | 150 | yes | 0.8464 | 0.1156 | 0.0340 | 0.0040 | 0.8669 |
| sra.AIS (Fig. 4b until 2026-12-21, circular) | ERR8603840 | 8,594,580, 1,289,187,000 | 150 | yes | 0.8668 | 0.1201 | 0.0096 | 0.0035 | 0.8276 |
| pos.AIS.10 (positive control) | simulated from AIS, in the panel | 782,194, 117,329,100 | 150 | no | 0.8848 | 0.0978 | 0.0020 | 0.0154 | 0.8623 |
| pos.AIS.30 (positive control) | same | 2,346,590, 351,988,500 | 150 | no | 0.8989 | 0.0849 | 0.0012 | 0.0150 | 0.8815 |
| pos.S288C.10 (positive control) | simulated from S288C, in the panel | 816,192, 122,428,800 | 150 | no | 0.9838 | 0.0004 | 0.0006 | 0.0152 | 0.9830 |
| pos.S288C.30 (positive control) | same | 2,448,592, 367,288,800 | 150 | no | 0.9840 | 0.0002 | 0.0006 | 0.0152 | 0.9832 |

Fractions are of the scored bp: BBF 12,613,869, CIH 12,603,178, AIS 12,415,334, S288C 12,863,104 (with `-d 0` 11,985,722, 12,037,209, 11,745,022 and 12,323,441).
We do not score a window where a true haplotype has no interval.
At the same bp (1.29 and 1.31 Gbp), independent reads give 0.8143 and the reads that ScRAP used for the assembly give 0.8464, a difference of 0.0321 (404,398 bp of 12.6 Mb).
How much of it comes from the reuse of the reads is unknown, because the read length (101 and 150 bp) and the culture differ too.
Read depth changes less: 1.29 Gbp of the independent run give 0.8143, all 2.77 Gbp give 0.8150.

Check of the score: the evaluation alignment holds each pair of haplotypes in both directions.
`impg query` keeps one of two equal records, and both when their ends differ by some bases, so `genotype_score.py` counts some stretches once and others twice.
In chrX:549049-600159, for example, 11,442 bp with 9,329 equal bases count twice for BBF#1 and CIH#2, and their identity is 0.896 and not 0.913.
We scored all windows of `-d 0` again with our own code, which reads the alignment file without impg, in three ways: with both directions of every record, and with only one direction, once for each.
For the three CIH read sets both haplotypes are correct on the same bp in all three ways, and for sra.AIS on 0.8276, 0.8276 and 0.8287.
For BBF the values are 0.5419 to 0.5462 (2X), 0.5726 to 0.5851 (5X), 0.5799 to 0.5888 (10X) and 0.5804 to 0.5928 (30X), against 0.5444, 0.5751, 0.5743 and 0.5861 in the last column.
On the 538 regions of that run impg stayed above COSIGT for BBF in all three ways, by 0.078 to 0.110. We did not repeat this check with `-d 25k`.

### What the merge distance of `impg genotype` changes

`impg genotype -d` joins the pieces of a haplotype in a region that lie at most this far apart.
With `-d 25k` we type 555 windows (12,986,657 bp), with `-d 0` 710 (12,446,529 bp), because the pieces that `-d 0` types apart become one window and the sequence between them is typed too.
446 windows are the same in both, and each has the same status in sra.CIH and in sim.30, so the whole change comes from the others.
There both haplotypes are correct on 7,096,579 of 8,442,497 scored bp for sra.CIH (6,779,196 of 7,876,528 with `-d 0`) and on 4,882,943 of 8,505,150 for sim.30 (4,413,524 of 7,877,003).

## COSIGT on the same regions (`cosigt.sh`, `who_is_right.py`, `bylen.py`, 2026-12-28)

We give the same 12 read sets to COSIGT 4b345e6, in one run on 406 regions (12,572,437 bp).
These are the windows of S288C that impg typed for sim.30, without the mitochondrial chromosome (the rule of `/home/guarracino/git/impg-paper/experiments/genotype-cosigt/00-regions.sh`), so we have no COSIGT call where impg gives none for sim.30.
We score both programs with `genotype_score.py` and the same truth, and a region without a call counts as not correct.
We do not compare times, because other programs ran on the same host.

Fraction of the bp where both haplotypes are correct, on all scored regions, on those of 10 kb or more (the shortest region of the COSIGT paper has 10,000 bp) and on those where COSIGT gives a call (`data/cosigt.cosigt.summary.tsv`, `data/cosigt.impg.summary.tsv`, `data/cosigt.regions.tsv`, `bylen.py`):

| read set | scored regions, bp | COSIGT | impg | of 10 kb or more, bp | COSIGT | impg | with a COSIGT call, bp | COSIGT | impg |
|---|---|---|---|---|---|---|---|---|---|
| sim.2 | 373, 12,340,828 | 0.4572 | 0.5893 | 178, 12,053,751 | 0.4593 | 0.5934 | 223, 11,600,025 | 0.4864 | 0.5948 |
| sim.5 | 373, 12,340,828 | 0.4976 | 0.5921 | 178, 12,053,751 | 0.5002 | 0.5950 | 223, 11,600,025 | 0.5294 | 0.6050 |
| sim.10 | 373, 12,340,828 | 0.4892 | 0.6219 | 178, 12,053,751 | 0.4920 | 0.6242 | 223, 11,600,025 | 0.5205 | 0.6289 |
| sim.30 | 373, 12,340,828 | 0.4930 | 0.6073 | 178, 12,053,751 | 0.4955 | 0.6091 | 223, 11,600,025 | 0.5245 | 0.6133 |
| sra.AIS | 339, 12,158,233 | 0.7126 | 0.8822 | 173, 11,924,537 | 0.7163 | 0.8883 | 211, 11,450,399 | 0.7566 | 0.8966 |
| sra.CIH | 362, 12,343,097 | 0.4963 | 0.8307 | 179, 12,083,715 | 0.4996 | 0.8371 | 221, 11,646,324 | 0.5260 | 0.8349 |
| sra.CIH.sub | 362, 12,343,097 | 0.4985 | 0.8305 | 179, 12,083,715 | 0.5019 | 0.8369 | 221, 11,646,324 | 0.5283 | 0.8348 |
| ctl.CIH-ScRAP | 362, 12,343,097 | 0.4975 | 0.8628 | 179, 12,083,715 | 0.5007 | 0.8696 | 221, 11,646,324 | 0.5272 | 0.8689 |
| pos.AIS.10 | 339, 12,158,233 | 0.7760 | 0.9029 | 173, 11,924,537 | 0.7807 | 0.9086 | 211, 11,450,399 | 0.8240 | 0.9185 |
| pos.AIS.30 | 339, 12,158,233 | 0.7766 | 0.9168 | 173, 11,924,537 | 0.7807 | 0.9221 | 211, 11,450,399 | 0.8246 | 0.9332 |
| pos.S288C.10 | 406, 12,572,437 | 0.9212 | 0.9988 | 186, 12,196,637 | 0.9325 | 1.0000 | 232, 11,712,843 | 0.9888 | 0.9998 |
| pos.S288C.30 | 406, 12,572,437 | 0.9209 | 0.9990 | 186, 12,196,637 | 0.9315 | 1.0000 | 232, 11,712,843 | 0.9884 | 0.9998 |

COSIGT gives no call on 174 of the 406 regions (859,594 bp), the same ones in every read set.
It keeps an assembly only when its alignments, joined within 200 kb, cover the first and the last 1,000 bp of the region.
146 of these regions are shorter than 1,000 bp, so no assembly can pass.
The other 28 (1,781 to 170,913 bp, 13 of them of 10 kb or more) lie at most 10,984 bp from a chromosome end.

With `impg genotype -d 0` (2026-12-27) the rule gave 538 regions (12,028,886 bp), and both haplotypes of sra.CIH were correct on 0.6109 of the bp with COSIGT and on 0.8433 with impg.
303 regions are in both runs, and there COSIGT gives the same call in 3,630 of 3,636 cases.
So the longer regions lower COSIGT, and not the run: 39 of the 362 scored regions of sra.CIH are longer than 100 kb now (8 of 491 before), and COSIGT is right on 1,787,786 of their 4,592,468 bp.
The section "Why COSIGT is wrong in long regions" says why.

### Who is right

Number of regions where both programs, only one of them or none gives both haplotypes right.
In brackets we count the regions where only impg is right and COSIGT gives no call.

| read set | both | only impg | only COSIGT | none |
|---|---|---|---|---|
| sim.2 | 89 | 107 (74) | 23 | 154 |
| sim.5 | 96 | 125 (94) | 20 | 132 |
| sim.10 | 99 | 132 (95) | 16 | 126 |
| sim.30 | 102 | 129 (95) | 17 | 125 |
| sra.AIS | 138 | 110 (82) | 9 | 82 |
| sra.CIH | 99 | 140 (82) | 4 | 119 |
| sra.CIH.sub | 101 | 138 (81) | 3 | 120 |
| ctl.CIH-ScRAP | 101 | 144 (82) | 4 | 113 |
| pos.AIS.10 | 152 | 106 (86) | 10 | 71 |
| pos.AIS.30 | 155 | 111 (89) | 8 | 65 |
| pos.S288C.10 | 222 | 170 (161) | 1 | 13 |
| pos.S288C.30 | 222 | 177 (168) | 1 | 6 |

`data/cosigt.regions.tsv` has one row per read set and region, with the status of both programs, and with calls, scores and cause where only COSIGT is right.

### Why COSIGT is wrong in long regions (`why_cosigt.py`, `data/why_cosigt.tsv`)

COSIGT keeps a haplotype as a candidate only when one contig aligns from the first to the last base of the region (alignments joined within 200 kb, `bedpe_merge_filter.sh`).
The longer the region, the more often a haplotype is split over two contigs there, and COSIGT cannot call it.
Example: in chrVII:900165-1076761 the haplotype CIH#1 lies on two contigs, chrVII_7 up to 986,378 and chrVII_8 from 988,471. COSIGT scores only ABA#0, AIC#0, AIS#1 and S288C#0, and calls ABA#0 and S288C#0.

Regions where COSIGT is wrong, by cause (first that holds), regions and bp:

| cause | sra.CIH, all 362 | sra.CIH, 39 longer than 100 kb | 12 read sets, 4,407 cases |
|---|---|---|---|
| no call | 141, 696,773 | 3, 412,518 | 1,755, 8,896,221 |
| a right haplotype is no candidate, no contig reaches both ends of the region | 49, 3,868,303 | 16, 1,965,184 | 251, 15,904,679 |
| a right haplotype is no candidate, a contig reaches both ends within 1,000 bp but not the first and the last base | 12, 396,067 | 1, 113,753 | 77, 2,889,073 |
| a right haplotype is no candidate, though a contig covers both ends in our alignments (COSIGT makes its own with minimap2) | 6, 216,685 | 1, 100,174 | 75, 3,885,481 |
| the right pair is there with a lower score | 51, 1,039,644 | 2, 213,053 | 557, 23,413,435 |

- With `impg genotype -d 0` (538 shorter regions) a right haplotype of sra.CIH was no candidate on 2,574,704 bp, now on 4,481,055.
- For BBF, which is not in the panel, the main cause is the lower score: 66 of the 90 wrong cases longer than 100 kb.
- Where COSIGT has the right pair among its candidates, both haplotypes of sra.CIH are right on 0.8549 of 7,165,269 bp with COSIGT and on 0.8974 with impg, and in the 12 read sets on 0.7989 and 0.8409 of 116,436,722 bp.

### The score counts the whole region, also where impg calls a part of it

impg calls one contig per haplotype and asks that it spans at least 0.3 of the region, and `genotype_score.py` counts all bases of the region as right when the called sequence is right.
In the example above impg calls chrVII_7 for CIH#1, which covers 86 of the 177 kb, and gets all 177 kb.
When we count only the bases where the called sequences align (or where the haplotype has no alignment at all), COSIGT stays the same and impg loses:

| read set | impg, whole region | impg, covered bases | COSIGT, whole region | COSIGT, covered bases | impg with `-d 0`, covered bases |
|---|---|---|---|---|---|
| sim.2 | 0.5893 | 0.5654 | 0.4572 | 0.4572 | 0.5432 |
| sim.5 | 0.5921 | 0.5708 | 0.4976 | 0.4976 | 0.5760 |
| sim.10 | 0.6219 | 0.5972 | 0.4892 | 0.4892 | 0.5762 |
| sim.30 | 0.6073 | 0.5862 | 0.4930 | 0.4930 | 0.5872 |
| sra.CIH | 0.8307 | 0.7630 | 0.4963 | 0.4952 | 0.8137 |
| sra.AIS | 0.8822 | 0.8687 | 0.7126 | 0.7125 | 0.8286 |
| all 12 read sets | 0.8031 | 0.7742 | 0.6285 | 0.6282 | 0.7786 |

The regions of the last column are the 538 of the run with `-d 0`.
For sra.CIH the called sequences of impg cover less than 0.9 of the region in 79 regions that count as right (2,526,978 bp).

### Where and why impg loses to COSIGT

A case is one region of one read set.
Only COSIGT is right in 116 of the 4,407 scored cases, in 46 different regions (4,189,682 of 148,012,176 bp).
Example: in chrXV:91959-113714 of sra.CIH the right pair is CIH#1 and CIH#2, and impg calls S288C#0 and CIH#2.
impg gives the called pair a score of 0.708 and the right pair 0.665, and S288C#0 is 0.0051 less identical to the true haplotype than CIH#1.
With error-free reads impg calls the right pair, so here the real reads cause the wrong call.

impg scores candidates, the panel intervals that share syncmers with the region.
We give each case the first cause of this table that holds, and no case is left without a cause.
The last column counts the cases where impg fails also with error-free reads (150 bp every 10 bp of the true haplotypes).

| cause | what we measure | cases | regions | bp | also with error-free reads |
|---|---|---|---|---|---|
| no call | no read covers the syncmers that impg uses in the region | 12 | 6 | 89,836 | 11 |
| no candidate | impg scores no right pair | 10 | 6 | 56,465 | 10 |
| equal score | a right pair has the same score as the called pair | 3 | 1 | 5,898 | 3 |
| other copy | impg calls a sequence from another place of the panel | 13 | 4 | 61,115 | 12 |
| short candidate | the candidate of a right haplotype covers 0.24 to 0.88 of its homologous bases | 15 | 4 | 162,656 | 11 |
| almost the same | a right pair has a lower score, and the called pair is 0.0010 to 0.0091 less identical (median 0.0020) | 63 | 32 | 3,813,712 | 39 |

- Read errors and uneven depth do not explain 86 of the 116 cases, because impg fails there with error-free reads too.
- Almost the same: 51 of the 63 cases are reads of BBF, which is not in the panel, and 38 of them fail also with error-free reads. The other 12 are reads of AIS and CIH, which are in the panel, and only 1 of them fails with error-free reads.
- Ty elements: 21 regions with a COSIGT call are Ty elements or LTRs over at least half of their bases (copies of the SGD repeats, `/home/guarracino/git/impg-paper/experiments/sub48/ty/01-run.sh`). There only COSIGT is right in 25 of 237 cases (0.11) and only impg in 53. In the other regions with a COSIGT call only COSIGT is right in 91 of 2,415 cases (0.04) and only impg in 347. Example: S288C has a Ty element in chrXII:587094-593230 and CIH has 214 bp there. impg asks that the shared syncmers span 0.3 of the region, they span 0.015, and impg calls a copy on chrVI.
- Truth: it misses 10 contigs of CIH (57,377 bp) that minimap2 places. We measured on the regions of `-d 0` that adding them turns one window of sra.CIH to correct (6,034 bp) and changes no status of COSIGT, and we did not repeat it with `-d 25k`.

The 4 regions of sra.CIH (Fig. 4b) where only COSIGT is right, 43,298 of 12,343,097 bp:

| region | bp | impg calls | right pair | cause |
|---|---|---|---|---|
| chrVII:823628-828859 | 5,231 | CIH#1, S288C#0 | CIH#1, CIH#2 | almost the same (0.0027) |
| chrX:489990-500166 | 10,176 | CIH#1, ABA#0 | CIH#1, CIH#1 | almost the same (0.0036) |
| chrXII:587094-593230 | 6,136 | CIH#2 of chrVI, twice | CIH#2, CIH#2 | no candidate, Ty element |
| chrXV:91959-113714 | 21,755 | CIH#2, S288C#0 | CIH#1, CIH#2 | almost the same (0.0051) |

