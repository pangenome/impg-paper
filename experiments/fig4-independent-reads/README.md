# Fig. 4b with Illumina reads that did not build the assembly

Problem (user, 2026-12-21): Fig. 4b genotyped the public Illumina reads of strain AIS (ENA ERR8603840), but ScRAP (O'Donnell 2023) phased the AIS haplotypes with variants called from these same reads and polished them with Hapo-G, so the test was circular.
Task: switch to a strain whose public Illumina reads were not used to build, phase or polish its assembly, rerun Fig. 4b as in `experiments/fig4-nodeweight` r464 (impg 9d150ec defaults), next to COSIGT.

Example: for strain CIH (PB12), ScRAP used its own run ERR8603902 (PRJEB50706); the 1,011 Genomes project (Peter 2018, PRJEB13017) sequenced the same strain years earlier as run ERR1309301 (2,772,934,953 bp, 2x101 bp), which no assembly step used.
With the independent run, both called haplotypes are correct on 0.8185 of the window bp; with ScRAP's own run 0.8630.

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

Choice: CIH, because it is a heterozygous diploid already in the Fig. 4 panel (CIH#1, CIH#2), so the panel, partitions and truth stay those of r464 and only the reads change.
Caveat: the 1,011 Genomes culture and the ScRAP culture are separate isolates of PB12, years apart; ScRAP reports aneuploidy changes between the two surveys in other strains (Supplementary Note 3), and loss of heterozygosity cannot be excluded.

## Run (`fetch.sh`, `run.sh`, `sub.sh`)

lambda01, cores 64-127, 32 threads, impg 9d150ec (binary md5 9581a200), panel and partitions of r464 (`analysis/yeast12/genotype-22ea631`), same `impg map` and `genotype-infer` commands, scored with `genotype_score.py` (impg d98a430) on the Fig. 4 truth (`analysis/yeast12nd/genotype/eval`).
Reads from ENA by `fetch.sh` (16 byte ranges in parallel, ENA md5 checked for all 4 files).
Checks: `impg map` 9d150ec of AIS gives the r464 pack and GAF (sorted md5 00c520ab and d960815e, equal), and the AIS calls equal r464 in 761 of 761 rows; the simulated BBF rows equal r464 (0.5473, 0.5730, 0.5713, 0.5830).

| read set | run | reads, bp | read length | used by the CIH/AIS assembly | both correct | one correct | none correct | no call |
|---|---|---|---|---|---|---|---|---|
| sra.AIS (old Fig. 4b) | ERR8603840 | 8,594,580, 1,289,187,000 | 150 | yes | 0.8175 | 0.1654 | 0.0128 | 0.0043 |
| sra.CIH (new Fig. 4b) | ERR1309301 | 27,903,202, 2,772,934,953 | 101 (87.5% of reads) | no | 0.8185 | 0.1363 | 0.0240 | 0.0212 |
| sra.CIH.sub (depth control) | first 6,462,037 pairs of ERR1309301 | 12,924,074, 1,286,119,945 | 101 | no | 0.8154 | 0.1378 | 0.0216 | 0.0252 |
| ctl.CIH-ScRAP (circular control) | ERR8603902 | 8,702,210, 1,305,331,500 | 150 | yes | 0.8630 | 0.0919 | 0.0379 | 0.0072 |

Fractions are of the scored bp (CIH 12,132,812, AIS 11,817,197; windows where a true haplotype has no interval are not scored).
At the same bp (1.29 vs 1.31 Gbp), the assembly's own reads give 0.8630 and independent reads 0.8154: reusing the reads that phased and polished the truth adds 0.0476 to the both-correct fraction (577,000 bp of 12.1 Mb).
Read depth matters little: 1.29 Gbp of the independent run gives 0.8154, all 2.77 Gbp 0.8185.

## Fig. 4 (`fig4.py`, `fig/fig4-genotype.pdf`, `fig/fig4-genotype.png`)

`fig4.py` runs the Fig. 4 block of `experiments/figures/plot_figures.py` unchanged except `GENOTYPE_SAMPLE = 'sra.CIH'`, on a copy of `experiments/hapseeds/figures-run/data/yeast12nd` whose `genotype/` holds `data/` (r464 simulated mosaics and sra.CIH).
Panel a labels 0.55, 0.57, 0.57, 0.58, 0.82 (CIH 228X); panel b 598 windows drawn on S288C#0, 9 on other contigs. Text sizes 7.3, 7.5 and 10.5 pt (PyMuPDF), no overlapping labels in the 200 dpi PNG (opened). Not copied to the draft.

## COSIGT on the same reads (`cosigt.sh`, `data/cosigt284.*.summary.tsv`, 2026-12-21)

COSIGT 4b345e6 and impg 9d150ec on the 284 regions of `experiments/genotype-cosigt`, same reads, same truth, same 10,682,267 scored bp for CIH (AIS 10,435,139).
Both haplotypes correct, windows of 281 for CIH (270 for AIS) and fraction of the scored bp; a region without a call counts as not correct.

| read set | COSIGT windows | impg windows | COSIGT bp | impg bp |
|---|---|---|---|---|
| sra.CIH (independent) | 174 | 230 | 0.6546 | 0.8639 |
| ctl.CIH-ScRAP (circular control) | 179 | 244 | 0.6621 | 0.9156 |
| sra.AIS (old Fig. 4b, circular) | 185 | 213 | 0.7343 | 0.8549 |

COSIGT gives no call on 13 of 284 regions, the same 13 as in the earlier run: no assembly spans both 1 kb flanks, `bedtools_getfasta` fails there and Snakemake exits 2 (`--keep-going`); all 542 other genotypes were written.
Scored windows without a call for CIH: COSIGT 12, impg 1. Without them impg is still ahead: 230 of 280 against 174 of 269 windows.
