# Fig. 4a and 4b: genotyping of yeast, with Illumina reads that did not build the assembly

Problem (user, 2026-12-21): Fig. 4b genotyped the public Illumina reads of strain AIS (ENA ERR8603840), but ScRAP (O'Donnell 2023) phased the AIS haplotypes with variants called from these same reads and polished them with Hapo-G, so the test was circular.
Task: switch to a strain whose public Illumina reads were not used to build, phase or polish its assembly, next to COSIGT on the same regions.
Since 2026-12-27 we make Fig. 4a here too, on regions of `impg partition -d 25k`, the merge distance of every command of the paper (user, 20k before), and since 2026-12-28 with `impg genotype -d 25k` too (user, its default 0 before).

Example: for strain CIH (PB12), ScRAP used its own run ERR8603902 (PRJEB50706).
The 1,011 Genomes project (Peter 2018, PRJEB13017) sequenced the same strain years earlier as run ERR1309301 (2,772,934,953 bp, 2x101 bp), which no assembly step used.
With the independent run, both called haplotypes are correct on 0.8607 of the window bp, with ScRAP's own run on 0.8918.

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

We run on lambda01, cores 64-127 and 192-255, 32 threads, with impg main 38c87e2 (`lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/main-38c87e2`) on the SYNG panel of 7 haplotypes that `/home/guarracino/git/impg-paper/experiments/fig4-nodeweight/run.sh` made (`lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/analysis/yeast12/genotype-22ea631/syng/yeast12-cer.syng`).
`fetch.sh` gets the reads from ENA (16 byte ranges in parallel, ENA md5 checked for all 4 files), and `sub.sh` takes the first pairs of sra.CIH.
`run.sh` cuts the panel into regions with `impg partition -w 100000 -d 25k`.
It maps each read set once, genotypes it with `impg genotype -d 25k` (the figure) and with its default `-d 0` (the figure until 2026-12-28), other options default, and scores the calls with `genotype_score.py` (impg d98a430) on the Fig. 4 truth (`lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/analysis/yeast12nd/genotype/eval`).
The tables that Fig. 4a and 4b read are in `/home/guarracino/git/impg-paper/experiments/figures/data/yeast12nd/genotype/`, all others in `data/` (`data/summary.d0.tsv` is the score with `-d 0`).
A base counts for a called haplotype only where the called sequence covers the window (user, 2026-12-28).
Example: in the window chrVII:900165-1076761 the haplotype CIH#1 lies on two contigs. impg 71b79f3 called one of them, which covers 86 of the 177 kb, so CIH#1 counted there and not on the rest. impg 38c87e2 (pull request 475) writes both contigs.
Where no sequence of the called haplotype aligns (a deletion, for example), the call counts too, because there is nothing more to cover.
Until then we counted the whole window: the column `both_correct_whole_window_bp` of `summary.tsv` keeps that count.

| read set | run | reads, bp | read length | used by the assembly | both correct | one correct | none correct | no call | both correct with `impg genotype -d 0` |
|---|---|---|---|---|---|---|---|---|---|
| sim.2 (Fig. 4a) | simulated from BBF, not in the panel | 161,050, 24,157,500 | 150 | no | 0.5663 | 0.3723 | 0.0344 | 0.0270 | 0.5186 |
| sim.5 (Fig. 4a) | same | 402,628, 60,394,200 | 150 | no | 0.5508 | 0.3912 | 0.0334 | 0.0245 | 0.5561 |
| sim.10 (Fig. 4a) | same | 805,248, 120,787,200 | 150 | no | 0.5925 | 0.3498 | 0.0334 | 0.0244 | 0.5509 |
| sim.30 (Fig. 4a) | same | 2,415,764, 362,364,600 | 150 | no | 0.5998 | 0.3441 | 0.0342 | 0.0219 | 0.5647 |
| sra.CIH (Fig. 4a, 4b) | ERR1309301 | 27,903,202, 2,772,934,953 | 101 (87.5% of reads) | no | 0.8607 | 0.1040 | 0.0210 | 0.0144 | 0.8283 |
| sra.CIH.sub (depth control) | first 6,462,037 pairs of ERR1309301 | 12,924,074, 1,286,119,945 | 101 | no | 0.8600 | 0.1037 | 0.0206 | 0.0157 | 0.8250 |
| ctl.CIH-ScRAP (circular control) | ERR8603902 | 8,702,210, 1,305,331,500 | 150 | yes | 0.8918 | 0.0737 | 0.0312 | 0.0034 | 0.8618 |
| sra.AIS (Fig. 4b until 2026-12-21, circular) | ERR8603840 | 8,594,580, 1,289,187,000 | 150 | yes | 0.8578 | 0.1233 | 0.0156 | 0.0034 | 0.8182 |
| pos.AIS.10 (positive control) | simulated from AIS, in the panel | 782,194, 117,329,100 | 150 | no | 0.8715 | 0.1062 | 0.0068 | 0.0155 | 0.8487 |
| pos.AIS.30 (positive control) | same | 2,346,590, 351,988,500 | 150 | no | 0.8854 | 0.0934 | 0.0062 | 0.0151 | 0.8677 |
| pos.S288C.10 (positive control) | simulated from S288C, in the panel | 816,192, 122,428,800 | 150 | no | 0.9832 | 0.0004 | 0.0013 | 0.0152 | 0.9821 |
| pos.S288C.30 (positive control) | same | 2,448,592, 367,288,800 | 150 | no | 0.9834 | 0.0002 | 0.0012 | 0.0152 | 0.9823 |

Fractions are of the scored bp: BBF 12,613,869, CIH 12,603,178, AIS 12,415,334, S288C 12,863,104 (with `-d 0` 11,985,722, 12,037,209, 11,745,022 and 12,323,441).
We do not score a window where a true haplotype has no interval.
At the same bp (1.29 and 1.31 Gbp), independent reads give 0.8600 and the reads that ScRAP used for the assembly give 0.8918, a difference of 0.0317 (399,765 bp of 12.6 Mb).
How much of it comes from the reuse of the reads is unknown, because the read length (101 and 150 bp) and the culture differ too.
Read depth changes less: 1.29 Gbp of the independent run give 0.8600, all 2.77 Gbp give 0.8607.

A called haplotype can lie on several contigs, and we ask that at least one of them has a homologous interval in the evaluation alignment. A contig without one adds no bases (user, 2026-12-28 20:20 CET).
Until then we asked it of every contig, so one contig without an alignment made the whole window wrong.
The evaluation alignment misses the 10 contigs of CIH shorter than 10 kb, because `impg align` drops every chain below `--scaffold-mass` (10 kb).
Example: in chrVII:900165-1076761 of sra.CIH impg calls CIH#1 and CIH#2, the true haplotypes. The contig CIH#2#chrVII_8:31-7933 has no alignment, so the window had 0 bp with both correct, and has 176,266 of 176,596 now.
The change raises 23 cases in 7 windows, lowers none, and changes no case of COSIGT, which always calls one contig: sra.CIH 0.8248 to 0.8607, ctl.CIH-ScRAP 0.8424 to 0.8918, sim.30 0.5858 to 0.5998, sra.AIS 0.8569 to 0.8578.
A contig from a wrong place adds no bases either, but it no longer makes the window wrong. minimap2 (asm20) places 6 of the 7 contigs over their whole length inside their window. The seventh, AIS#1#chrXIV:270-8708 in chrVIII:0-12806 (10,623 bp for three AIS read sets), is closer to chrIV (identity 0.931) than to the window (0.753).
Dropping the 10 kb limit of the alignment instead (`--scaffold-jump 0`) lets short repeat copies in: with the score of before, sra.CIH fell from 0.8249 to 0.8130, and on the 534 regions of the next section COSIGT fell from 0.4915 to 0.4666.

Check of the score: the evaluation alignment holds each pair of haplotypes in both directions.
`impg query` keeps one of two equal records, and both when their ends differ by some bases, so `genotype_score.py` counts some stretches once and others twice.
In chrX:549049-600159, for example, 11,442 bp with 9,329 equal bases count twice for BBF#1 and CIH#2, and their identity is 0.896 and not 0.913.
Counting whole windows, we scored all windows of `-d 0` again with our own code, which reads the alignment file without impg, in three ways: with both directions of every record, and with only one direction, once for each.
For the three CIH read sets both haplotypes are correct on the same bp in all three ways, and for sra.AIS on 0.8276, 0.8276 and 0.8287.
For BBF the values are 0.5419 to 0.5462 (2X), 0.5726 to 0.5851 (5X), 0.5799 to 0.5888 (10X) and 0.5804 to 0.5928 (30X), against 0.5444, 0.5751, 0.5743 and 0.5861 with `genotype_score.py`.
On the 538 regions of that run impg stayed above COSIGT for BBF in all three ways, by 0.078 to 0.110. We did not repeat this check with `-d 25k` or with impg 38c87e2.

### What the merge distance of `impg genotype` changes

`impg genotype -d` joins the pieces of a haplotype in a region that lie at most this far apart.
With `-d 25k` we type 555 windows (12,986,657 bp), with `-d 0` 710 (12,446,529 bp), because the pieces that `-d 0` types apart become one window and the sequence between them is typed too.
446 windows are the same in both, and at most 5 of them per read set have another status or other correct bp, so nearly the whole change comes from the others.
There both haplotypes are correct on 7,601,155 of 8,442,497 scored bp for sra.CIH (6,723,334 of 7,876,528 with `-d 0`) and on 5,124,804 of 8,505,150 for sim.30 (4,327,803 of 7,877,003).
So `-d 25k` is above `-d 0` for every read set but sim.5 (0.5508 and 0.5561).
With impg 71b79f3 and the score of before it was below for sra.CIH (0.7241 and 0.7970), because impg wrote one contig of a haplotype that lies on several contigs in a longer window.

## COSIGT on the same regions (`cosigt.sh`, `who_is_right.py`, `bylen.py`, 2026-12-28)

We give the same 12 read sets to COSIGT 4b345e6, in one run on 534 regions (12,696,812 bp).
These are all windows of S288C that `run.sh` types, with or without a call of impg, without the mitochondrial chromosome.
Until 2026-12-28 19:00 CET we used only the 406 of them where impg 71b79f3 gave a call for sim.30. That chose the regions by a result of impg, and favoured it.
We score both programs with `genotype_score.py` and the same truth, and a region without a call counts as not correct.
We do not compare times, because other programs ran on the same host.

Fraction of the bp where both haplotypes are correct, on all scored regions, on those of 10 kb or more (the shortest region of the COSIGT paper has 10,000 bp) and on those where COSIGT gives a call (`data/cosigt.cosigt.summary.tsv`, `data/cosigt.impg.summary.tsv`, `data/cosigt.regions.tsv`, `bylen.py`):

| read set | scored regions, bp | COSIGT | impg | of 10 kb or more, bp | COSIGT | impg | with a COSIGT call, bp | COSIGT | impg |
|---|---|---|---|---|---|---|---|---|---|
| sim.2 | 477, 12,440,390 | 0.4546 | 0.5742 | 179, 12,065,363 | 0.4589 | 0.5846 | 234, 11,659,911 | 0.4850 | 0.5754 |
| sim.5 | 477, 12,440,390 | 0.4952 | 0.5585 | 179, 12,065,363 | 0.4997 | 0.5660 | 234, 11,659,911 | 0.5283 | 0.5582 |
| sim.10 | 477, 12,440,390 | 0.4869 | 0.6008 | 179, 12,065,363 | 0.4915 | 0.6094 | 234, 11,659,911 | 0.5195 | 0.6032 |
| sim.30 | 477, 12,440,390 | 0.4907 | 0.6081 | 179, 12,065,363 | 0.4950 | 0.6169 | 234, 11,659,911 | 0.5235 | 0.6111 |
| sra.AIS | 434, 12,253,655 | 0.7098 | 0.8686 | 174, 11,936,149 | 0.7156 | 0.8799 | 222, 11,506,670 | 0.7558 | 0.8853 |
| sra.CIH | 463, 12,449,481 | 0.4915 | 0.8708 | 180, 12,095,327 | 0.4981 | 0.8857 | 232, 11,712,534 | 0.5224 | 0.8807 |
| sra.CIH.sub | 463, 12,449,481 | 0.4937 | 0.8701 | 180, 12,095,327 | 0.5003 | 0.8855 | 232, 11,712,534 | 0.5247 | 0.8805 |
| ctl.CIH-ScRAP | 463, 12,449,481 | 0.4927 | 0.9023 | 180, 12,095,327 | 0.4992 | 0.9176 | 232, 11,712,534 | 0.5237 | 0.9141 |
| pos.AIS.10 | 434, 12,253,655 | 0.7730 | 0.8830 | 174, 11,936,149 | 0.7799 | 0.8952 | 222, 11,506,670 | 0.8231 | 0.9012 |
| pos.AIS.30 | 434, 12,253,655 | 0.7730 | 0.8966 | 174, 11,936,149 | 0.7799 | 0.9086 | 222, 11,506,670 | 0.8232 | 0.9156 |
| pos.S288C.10 | 534, 12,696,812 | 0.9154 | 0.9960 | 187, 12,208,249 | 0.9316 | 0.9997 | 247, 11,784,375 | 0.9863 | 0.9986 |
| pos.S288C.30 | 534, 12,696,812 | 0.9151 | 0.9962 | 187, 12,208,249 | 0.9306 | 0.9997 | 247, 11,784,375 | 0.9859 | 0.9986 |
| together | 5667, 149,264,592 | 0.6248 | 0.8025 | 2152, 144,772,378 | 0.6319 | 0.8126 | 2792, 139,866,006 | 0.6668 | 0.8103 |

COSIGT gives no call on 287 of the 534 regions (912,437 bp), the same ones in every read set.
It keeps an assembly only when its alignments, joined within 200 kb, cover the first and the last 1,000 bp of the region.
254 of these regions are shorter than 1,000 bp, so no assembly can pass.
Of the other 33 (1,781 to 170,913 bp, 13 of them of 10 kb or more), 28 lie at most 10,984 bp from a chromosome end, and 5 are 6 kb regions inside a chromosome.
impg gives no call on 59 to 170 of the 534 regions, by read set. In the regions of 10 kb or more it gives none in 21 of 2,152 cases, COSIGT in 113.

In the regions shorter than 10 kb COSIGT is right on more bp than impg in the 7 read sets of BBF and AIS (COSIGT and impg: sim.2 0.3167 and 0.2390, sim.5 0.3508 and 0.3172, sim.10 0.3389 and 0.3237, sim.30 0.3497 and 0.3260, sra.AIS 0.4914 and 0.4443, pos.AIS.10 0.5113 and 0.4265, pos.AIS.30 0.5124 and 0.4462). They hold 4,492,214 of the 149,264,592 bp.

With `impg genotype -d 0` (2026-12-27) the rule gave 538 regions (12,028,886 bp), and both haplotypes of sra.CIH were correct on 0.6094 of the bp with COSIGT.
303 regions are in both runs, and there COSIGT gives the same call in 3,630 of 3,636 cases.
So the longer regions lower COSIGT, and not the run: 39 of the 463 scored regions of sra.CIH are longer than 100 kb now (8 of 491 before), and COSIGT is right on 0.3893 of their 4,592,468 bp (impg 0.9531).
The section "Why COSIGT is wrong in long regions" says why.

### Who is right

Number of regions where both programs, only one of them or none gives both haplotypes right.
In brackets we count the regions where only impg is right and COSIGT gives no call. The last column counts the regions where impg gives no call.

| read set | both | only impg | only COSIGT | none | impg no call |
|---|---|---|---|---|---|
| sim.2 | 85 | 106 (73) | 30 | 256 | 133 |
| sim.5 | 92 | 124 (95) | 28 | 233 | 116 |
| sim.10 | 94 | 132 (95) | 25 | 226 | 113 |
| sim.30 | 98 | 129 (94) | 25 | 225 | 107 |
| sra.AIS | 140 | 125 (96) | 14 | 155 | 75 |
| sra.CIH | 97 | 166 (98) | 7 | 193 | 83 |
| sra.CIH.sub | 99 | 162 (95) | 6 | 196 | 94 |
| ctl.CIH-ScRAP | 99 | 176 (102) | 7 | 181 | 68 |
| pos.AIS.10 | 153 | 116 (97) | 17 | 148 | 110 |
| pos.AIS.30 | 156 | 123 (101) | 14 | 141 | 110 |
| pos.S288C.10 | 230 | 234 (221) | 4 | 66 | 59 |
| pos.S288C.30 | 230 | 241 (228) | 4 | 59 | 59 |

`data/cosigt.regions.tsv` has one row per read set and region, with the status of both programs, and with calls, scores and cause where only COSIGT is right.

### Why COSIGT is wrong in long regions (`why_cosigt.py`, `data/why_cosigt.tsv`)

COSIGT keeps a haplotype as a candidate only when one contig aligns from the first to the last base of the region (alignments joined within 200 kb, `bedpe_merge_filter.sh`).
The longer the region, the more often a haplotype is split over two contigs there, and COSIGT cannot call it.
Example: in chrVII:900165-1076761 the haplotype CIH#1 lies on two contigs, chrVII_7 up to 986,378 and chrVII_8 from 988,471. COSIGT scores only ABA#0, AIC#0, AIS#1 and S288C#0, and calls ABA#0 and S288C#0.

Regions where COSIGT is wrong, by cause (first that holds), regions and bp:

| cause | sra.CIH, all 463 | sra.CIH, 39 longer than 100 kb | 12 read sets, 5,667 cases |
|---|---|---|---|
| no call | 231, 736,947 | 3, 412,518 | 2,875, 9,398,586 |
| a right haplotype is no candidate, no contig reaches both ends of the region | 51, 3,877,404 | 16, 1,965,184 | 265, 15,968,386 |
| a right haplotype is no candidate, a contig reaches both ends within 1,000 bp but not the first and the last base | 12, 396,067 | 1, 113,753 | 81, 2,893,509 |
| a right haplotype is no candidate, though a contig covers both ends in our alignments (COSIGT makes its own with minimap2) | 6, 216,685 | 1, 100,174 | 75, 3,885,481 |
| the right pair is there with a lower score | 59, 1,090,725 | 2, 213,053 | 617, 23,818,637 |

- With `impg genotype -d 0` (538 shorter regions) a right haplotype of sra.CIH was no candidate on 2,574,704 bp, now on 4,490,156.
- For BBF, which is not in the panel, the main cause is the lower score: 66 of the 90 wrong cases longer than 100 kb.
- Where COSIGT has the right pair among its candidates, both haplotypes of sra.CIH are right on 0.8472 of 7,222,378 bp with COSIGT and on 0.8858 with impg, and in the 12 read sets on 0.7963 and 0.8294 of 117,118,630 bp.

### Where and why impg loses to COSIGT

A case is one region of one read set.
Only COSIGT is right in 181 of the 5,667 scored cases, in 58 different regions (5,344,393 of 149,264,592 bp).
Example: in chrXV:91959-113714 of sra.CIH the right pair is CIH#1 and CIH#2, and impg calls S288C#0 and CIH#2.
impg gives the called pair a score of 0.708 and the right pair 0.665, and S288C#0 is 0.0051 less identical to the true haplotype than CIH#1.
With error-free reads impg calls the right pair, so here the real reads cause the wrong call.

impg scores candidates, the panel intervals that share syncmers with the region.
We give each case the first cause of this table that holds, and no case is left without a cause.
The last column counts the cases where impg fails also with error-free reads (150 bp every 10 bp of the true haplotypes).

| cause | what we measure | cases | regions | bp | also with error-free reads |
|---|---|---|---|---|---|
| no call | impg has no read on the syncmers that it uses: those that the panel also carries elsewhere are masked | 63 | 17 | 340,805 | 63 |
| no candidate | impg scores no right pair | 19 | 9 | 92,327 | 19 |
| equal score | a right pair has the same score as the called pair | 3 | 1 | 5,898 | 3 |
| other copy | impg calls a sequence from another place of the panel | 10 | 3 | 58,870 | 10 |
| short candidate | the candidate of a right haplotype covers 0.74 to 0.88 of its homologous bases | 14 | 3 | 156,618 | 11 |
| almost the same | a right pair has a lower score, and the called pair is 0.0010 to 0.0091 less identical (median 0.0020) | 72 | 36 | 4,689,875 | 47 |

- Read errors and uneven depth do not explain 153 of the 181 cases, because impg fails there with error-free reads too.
- Almost the same: 60 of the 72 cases are reads of BBF, which is not in the panel, and 46 of them fail also with error-free reads. The other 12 are reads of AIS and CIH, which are in the panel, and only 1 of them fails with error-free reads.
- Ty elements: 94 regions are Ty elements or LTRs over at least half of their bases (copies of the SGD repeats, `/home/guarracino/git/impg-paper/experiments/sub48/ty/01-run.sh`), and impg gives no call in 397 of their 1,027 cases. 30 of these regions have a COSIGT call. There only COSIGT is right in 71 of 335 cases (0.21) and only impg in 57. In the other regions with a COSIGT call only COSIGT is right in 110 of 2,457 cases (0.04) and only impg in 382. Example: S288C has a Ty element in chrXII:587094-593230 and CIH has 214 bp there. impg asks that the shared syncmers span 0.3 of the region, they span 0.015, and impg calls a copy on chrVI.

The 7 regions of sra.CIH (Fig. 4b) where only COSIGT is right, 61,516 of 12,449,481 bp:

| region | bp | impg calls | right pair | cause |
|---|---|---|---|---|
| chrIV:1214332-1220453 | 6,121 | CIH#2 of chrVI, twice | S288C#0, S288C#0 | other copy, Ty element |
| chrVII:823628-828859 | 5,231 | CIH#1, S288C#0 | CIH#1, CIH#2 | almost the same (0.0027) |
| chrX:489990-500166 | 10,176 | CIH#2, ABA#0 | CIH#1, CIH#1 | almost the same (0.0036) |
| chrXII:587094-593230 | 6,136 | CIH#2 of chrVI, twice | CIH#2, CIH#2 | no candidate, Ty element |
| chrXII:812528-818556 | 6,028 | CIH#2 of chrVI, twice | CIH#1, CIH#2 | no candidate, Ty element |
| chrXII:941096-947165 | 6,069 | no call | | no call, Ty element |
| chrXV:91959-113714 | 21,755 | CIH#2, S288C#0 | CIH#1, CIH#2 | almost the same (0.0051) |
