# genotype-genes

Question: do impg and COSIGT agree when both genotype the same gene-based regions, as COSIGT does for its CMRG genes, instead of impg's partition windows (284 windows from 63 bp to 130 kb, 44 under 10 kb, experiments/genotype-cosigt)?
User approval: 2026-12-11 ("che brutto modo di genotipizzare. nn possiamo prendere geni?").

Work directory: `lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-genes/` (scripts copied to `scripts/`).
Read only: `ci-tmp/genotype-check` (COSIGT clone and containers, scorers of experiments/genotype-cosigt), `ci-tmp/syncmer-k/k63` (k=63 SYNG index, packs and GAFs of the 9 samples), `analysis/yeast12/genotype` (truth alignment of genotype_score.py).
impg: main 0e25462 (`ci-tmp/syncmer-k/impg-0e25462`), new genotype defaults (span 0.3, anchor ratio 0.02) and old ones (`--min-span-fraction 0.8 --min-anchor-ratio 0`). impg code was not changed.
COSIGT: master 4b345e6 with the kfilt patch of experiments/genotype-cosigt, same inputs (hard links), same settings.

## Scripts

| Script | What it does |
|---|---|
| `config.sh` | Paths shared by every script |
| `01-place-genes.sh`, `place_all_genes.py` | Task 1: every nuclear SGD gene on S288C#0, exact match first, minimap2 -x asm20 for the rest |
| `02-regions.sh`, `complex_genes.py`, `regions.py`, `flanks.sh` | Tasks 2 and 3: the curated complex genes, gene windows of at least 10 kb, `impg refine` with COSIGT's settings, length distributions, COSIGT's flank test before and after refinement |
| `03-cosigt-inputs.sh` | Hard links of the genotype-cosigt COSIGT inputs (genotyping and truth) |
| `04-cosigt-run.sh`, `07-launch-cosigt.sh` | COSIGT on shards of a region set, one Snakemake instance per shard, genotyping (`TARGET=cosigt`) and truth graphs (`TARGET=graph`, panel plus BBF#1 and BBF#2) |
| `05-impg.sh`, `08-impg-all.sh` | impg genotype-infer, one `--target-bed` call per sample (checked: same calls as one `-r` call per region on 4 regions in sim.30 and pos.AIS.30) |
| `09-build-main.sh` | Builds impg main at a commit (58263f5, e05ef8f) in the work directory |
| `10-refine-syng.sh` | Refine on the SYNG index with impg 58263f5 (#410), compared with the PAF refine |
| `13-refine-compare.sh`, `refine_cause.py` | Refine on the PAF and on SYNG with impg e05ef8f (#412), and the cause of every region where they differ |
| `14-gap-ty.sh` | The R64 features (Ty elements, solo LTRs) inside the region-axis gaps that SYNG chains bridge |
| `graph_region.sh`, `gfa_paths.py`, `11-graph-all.sh`, `graph_to_mosaic.py` | Third path: impg query -o gfa on the FastGA PAF, COSIGT's read recruitment and bwa-mem2 plus gfainject, impg project and impg genotype cos |
| `12-input-check.sh` | The region graph from PAF or TPA, FASTA or AGC (ragc), byte for byte |
| `lists.py`, `lists/` | The three published gene sets and the subsets of the all-gene regions they select |
| `06-score.sh`, `tables.py` | Score A (genotype_score.py), per-region agreement, score B (COSIGT-defined QV, cosigt_qv.py), report tables |
| `19-graph-main.sh` | Third path, genotype steps only, with impg main 51866e0: project with `--weight-queries` and length-normalized coverage, genotype cos with `--target-path`, on the d98a430 graphs and GAFs |
| `20-cosigt-case.sh`, `cosigt_case.py` | One COSIGT call rebuilt with COSIGT's own inputs and containers, keeping the files Snakemake deletes, and the vectors behind the cosine |
| `cosigt_isolated.py` | Per COSIGT region graph and path, the fraction of the path's bp on nodes shared with another path |

## Refine on SYNG and on the PAF, impg e05ef8f (#412)

Problem: `impg refine` (COSIGT settings, `-d 200000`) gives a different window or a different support on the SYNG index than on the FastGA PAF in some regions, and we want the cause of each.
Support is the number of haplotypes other than S288C#0 (at most 6) with a homolog that covers 1 kb inside each edge of the window.
We ran `13-refine-compare.sh` with impg main e05ef8f (#412: refine merges two pieces only when they are within `-d` on the homolog axis) on the pre-refine regions of both sets.
The PAF windows of e05ef8f equal those of 0e25462 in 1,053 of 1,053 and 111 of 111 regions (1 support value changes, HXT16 2 to 1).
On SYNG, e05ef8f changes the window of 4 complex and 5 all regions relative to 58263f5.

| set | regions | differ (window or support) | window differs | support after refine differs | mean support after refine PAF / SYNG / SYNG `--no-merge` |
|---|---|---|---|---|---|
| complex | 111 | 55 | 19 | 44 | 3.47 / 3.89 / 3.49 |
| all | 1,053 | 268 | 184 | 126 | 5.39 / 5.41 / 5.36 |

For each region that differs, we ran refine without extension on its pre-refine window and on both refined windows, whole and as the first and last 2 kb, on both inputs, and classified each haplotype that spans on one input only (`tables/refine-e05ef8f.<set>.compare.tsv`).
A haplotype that spans on SYNG and not on the PAF falls in one of three classes. `syng_chain_bridge`: it stops spanning with `--syng-max-chain-gap 1000`, so a SYNG chain joins syncmer blocks across a gap of 1 to 30 kb where the PAF has separate records or none. `refine_merge`: it still spans with chain gap 1000 but not with `--no-merge`, so refine joins two SYNG pieces that lie within 200 kb on the homolog. `syng_edge_only`: it spans in all three runs.
A haplotype that spans on the PAF and not on SYNG is `syng_misses_edge` (no SYNG homolog covers 1 kb of an edge) or `syng_split`.

| set | regions that differ | syng_chain_bridge | refine_merge | syng_edge_only | syng_misses_edge | syng_split |
|---|---|---|---|---|---|---|
| complex | 55 | 6 | 24 | 16 | 22 | 4 |
| all | 268 | 13 | 34 | 63 | 180 | 23 |

A region can be in more than one class.
SYNG chains bridging a gap explain 6 of 55 complex regions (BCL1, COS7+HXT15, PAU10, PAU21, SEN34+BUD14+PAU7, YGR161W-C) and 13 of 268 all regions.
The most frequent cause in the all set is SYNG missing an edge the PAF covers (180 of 268).
The bridged gaps are mostly on the region axis, not on the homolog axis as at MAL1.core with ABA#0 (experiments/refine-syng): S288C#0 carries a sequence the other haplotypes lack, the FastGA records stop at it and restart after it, and the SYNG chain spans it.
Of the 11 region-axis gaps of at least 1 kb, 9 overlap an R64 Ty element and its LTRs (Ty1 in 4, Ty2 in 4 of which 2 gaps on the same chrII element, Ty4 in 1; gaps of 5,900 to 18,576 bp, identity 0.9976 to 1.0000 to R64, `tables/refine-e05ef8f.gaps.tsv`), and 2 contain none (S288C#0#chrIV:3823-11592, 7,770 bp, subtelomeric, and chrXI:376412-381839, 5,428 bp).
Example: at YOR342C (S288C#0#chrXV:962232-972232), SYNG extends the window to 977232 and support goes from 1 to 6, because 4 haplotypes span a window whose right 2 kb edge lies mostly in the Ty2 element YORWTy2-2 (S288C#0#chrXV:970325-976283), which they lack; the FastGA records of AIS#1 stop at 970324 and restart at 976283 with no gap on AIS#1.
Two bridges are on the homolog axis as at MAL1.core: BCL1 (ABA#0 and AIC#0, 24,143 and 24,141 bp between the PAF pieces) and COS7+HXT15 (AIS#2, 13,668 bp).
`refine_merge` remains after #412 because `-d 200000` (COSIGT's value) still joins pieces within 200 kb on the homolog: at ACB1+ORM1 (S288C#0#chrVII:555722-566100), the right edge lies in the Ty1 element YGRCTy1-2, SYNG returns Ty copies on every contig, and refine joins one within 200 kb with the ortholog, so the support BED reports ABA#0#chrVII:556108-777705 (221,597 bp) and AIS#1#chrVII:412582-727027 (314,445 bp); PAF and SYNG `--no-merge` give support 0, SYNG 3.
Time (8 threads, lambda01): refine on the PAF 1.75 s (complex) and 0.22 s (all), on SYNG 18.84 s and 28.95 s, peak RSS 107,276 KiB.

## Refine with impg 6ac82b0 (#415, joint search of both edges)

The coordinator asked on 2026-12-11 for the refine step of the gene regions with impg main >= 6ac82b0, on SYNG and on the PAF.
We reran `13-refine-compare.sh` with 6ac82b0 (`refine-6ac82b0/` on lambda01).
On the PAF, the complex windows are identical to those of 0e25462 (111 of 111, byte-identical table), and 2 of 1,053 all windows change: YCL021W-A from chrIII:84102-94102 (support 0) to chrIII:79102-99102 (support 6), and ARO8 from chrVII:112226-122226 (support 5) to chrVII:107226-127226 (support 6).
`15-regions-6ac82b0.sh` makes the 6ac82b0 PAF windows the all set we genotype (the previous BED is kept as `all.refined.0e25462.bed`), and genotypes the 2 changed windows with COSIGT (shards `all.geno.5`, `all.truth.5`), the graph path, and impg (whole set rerun). COSIGT can build both (6 of 6 contigs pass its flank test).
On SYNG, 6ac82b0 changes 2 complex and 22 all windows relative to e05ef8f.
SYNG and PAF differ in 55 of 111 complex regions (window 20, support 43) and 267 of 1,053 all regions (window 184, support 127).
By cause, complex: syng_chain_bridge 6, refine_merge 24, syng_edge_only 16, syng_misses_edge 22, syng_split 4; all: 13, 33, 62, 181, 24.
Refine time with 6ac82b0 (8 threads; wall s, peak RSS KiB): PAF complex 2.21 s, 36,076; PAF all 0.25 s, 18,496; SYNG complex 16.86 s, 110,024; SYNG all 22.17 s, 106,312. With e05ef8f: PAF 1.75 s and 0.22 s, SYNG 18.84 s and 28.95 s.
The joint search tries every pair of left and right extensions; with `--extension-step 10000` and `--max-extension 0.5` a 10 kb region has 2 candidate extensions per edge, so at most 4 pairs.

## Published gene sets (rule fixed 2026-12-12, before scoring the all-gene regions)

The user decided on 2026-12-12 that the paper uses only gene lists published by other groups.
No published yeast list exists that was built as a benchmark of difficult genes, as CMRG or the GIAB difficult regions are for human (literature search of 2026-12-12: YGOB, Kellis 2004, Peter 2018, Yue 2017, ScRAP, Steenwyk and Rokas 2017, Brown 2010, Strope 2015, Dietrich 2023).
The user approved three published sets, each used exactly as published (files in `lists/raw`, sources, URLs and md5 in `lists/sources.tsv`; the Peter 2018 xls, 2 MB, stays out of git and is downloaded from the URL in `lists/sources.tsv`):

| set | source | definition by the authors | listed | placed on S288C#0 | all-gene regions selected (bp) |
|---|---|---|---|---|---|
| `ygob_v1` | Byrne and Wolfe 2005, Genome Res, 10.1101/gr.3672305, YGOB v1 Pillars.tab (2005-09-20) | ohnolog pairs of the whole-genome duplication: YGOB pillars with both S. cerevisiae slots filled | 551 pairs, 1,102 genes | 1,100 | 720 (7,507,279) |
| `peter2018` | Peter et al. 2018, Nature, 10.1038/s41586-018-0030-5, Table S3 | variable ORFs of the 1,011-isolate pangenome (absent from at least 1 isolate) that S288C carries | 1,144 ORFs | 1,102 | 452 (4,750,000) |
| `yue2017` | Yue et al. 2017, Nat Genet, 10.1038/ng.3847, SGDref.subtelomere.gff (R64-1-1) | subtelomeres: from the most distal syntenic block shared by 12 strains to the first X or Y' element | 32 regions, 198 SGD genes inside | 190 | 48 (500,000) |

Rule: a region of the 1,053 all-gene regions (`regions/all.refined.bed`, impg 6ac82b0 PAF refine) belongs to a set when at least one listed gene, placed on S288C#0 by `place_all_genes.py`, overlaps it by at least 1 bp. No region is added or changed, and the sets are fixed before any all-gene score is computed.
For `peter2018`, a row that stands for a collapsed family (`_NumOfGenes_N`) contributes its representative ORF only, as published; for `yue2017`, the listed genes are the SGD nuclear genes whose R64 interval lies inside a subtelomere.
We report every tool on all 9 samples on the 1,053 regions and on each set.
The complex set above (111 regions, 165 genes) was built by us: it is the tuning set of the rule agent only and stays out of the main tables.

## Results on the 1,053 all-gene regions (scored 2026-12-12, after the sets above were fixed)

This section reports the first scoring, with impg 0e25462 for genotype-infer and d98a430 for the graph path; in the tables, `impg_new` of this section is now `impg_new_0e25462`. The next section has the rerun with impg main 51866e0.

Tools: `impg_new` and `impg_old` are impg genotype-infer 0e25462 on the SYNG k=63 packs (new and old defaults); `impg_graph` and `impg_graph_ln` are the third path (impg d98a430: query -o gfa on the FastGA PAF, COSIGT's read recruitment, bwa-mem2 and gfainject, impg project, impg genotype cos on the whole region graph with raw or `--graph-contribution-model length-normalized` coverage); `cosigt` is COSIGT 4b345e6.
Score A (genotype_score.py) counts a region `both_correct` when both called haplotypes are the true ones within tolerance; scorable regions exclude `true_haplotype_absent`.
v1 is the both_correct bp fraction of the called scorable regions; v2 is the same over all scorable regions, with a no-call counted as wrong.
Cells: both_correct regions / called scorable regions, v1 | v2. Tables: `tables/all.scoreA.tsv` (also `cosigt_built`, `cosigt_not_built` and `<set>&cosigt_built`), `tables/all.scoreB.tsv`, `tables/all.agreement.tsv`, per region and sample `tables/all.regions.tsv` (1.7 MB, kept on lambda01 and out of git).

All 1,053 regions (1,026 scorable in the 4 simulated samples, 958 in the AIS samples, 1,053 in the S288C samples):

| sample | impg_new | impg_old | impg_graph | impg_graph_ln | cosigt |
|---|---|---|---|---|---|
| sim.2 | 551/1024 0.530 \| 0.529 | 570/1016 0.560 \| 0.555 | 446/1026 0.432 \| 0.432 | 602/1026 0.580 \| 0.580 | 614/1010 0.606 \| 0.597 |
| sim.5 | 581/1024 0.559 \| 0.558 | 599/1017 0.587 \| 0.582 | 450/1026 0.433 \| 0.433 | 592/1026 0.571 \| 0.571 | 619/1010 0.609 \| 0.600 |
| sim.10 | 579/1024 0.556 \| 0.555 | 597/1017 0.585 \| 0.580 | 455/1026 0.441 \| 0.441 | 611/1026 0.589 \| 0.589 | 623/1010 0.615 \| 0.605 |
| sim.30 | 592/1024 0.569 \| 0.568 | 613/1017 0.602 \| 0.597 | 474/1026 0.457 \| 0.457 | 624/1026 0.602 \| 0.602 | 631/1010 0.621 \| 0.612 |
| sra.AIS | 723/958 0.745 \| 0.745 | 731/954 0.765 \| 0.762 | 511/958 0.531 \| 0.531 | 670/958 0.693 \| 0.693 | 714/949 0.747 \| 0.740 |
| pos.AIS.10 | 823/956 0.850 \| 0.848 | 831/938 0.884 \| 0.866 | 666/958 0.690 \| 0.690 | 751/958 0.775 \| 0.775 | 820/949 0.858 \| 0.850 |
| pos.AIS.30 | 834/956 0.861 \| 0.859 | 839/939 0.891 \| 0.874 | 669/958 0.692 \| 0.692 | 757/958 0.781 \| 0.781 | 821/949 0.859 \| 0.851 |
| pos.S288C.10 | 982/1053 0.917 \| 0.917 | 1040/1053 0.988 \| 0.988 | 332/1053 0.316 \| 0.316 | 757/1053 0.711 \| 0.711 | 962/1031 0.921 \| 0.903 |
| pos.S288C.30 | 987/1053 0.922 \| 0.922 | 1041/1053 0.989 \| 0.989 | 326/1053 0.311 \| 0.311 | 769/1053 0.723 \| 0.723 | 959/1031 0.917 \| 0.899 |

Score A v2 per published set (sim.30, pos.AIS.30, pos.S288C.30; all 9 samples in `tables/all.scoreA.tsv`):

| set | regions (COSIGT builds) | sample | impg_new | impg_old | impg_graph | impg_graph_ln | cosigt |
|---|---|---|---|---|---|---|---|
| ygob_v1 | 720 (718) | sim.30 | 0.597 | 0.626 | 0.472 | 0.623 | 0.638 |
| ygob_v1 | | pos.AIS.30 | 0.872 | 0.887 | 0.706 | 0.793 | 0.862 |
| ygob_v1 | | pos.S288C.30 | 0.935 | 0.996 | 0.303 | 0.717 | 0.920 |
| peter2018 | 452 (432) | sim.30 | 0.548 | 0.569 | 0.429 | 0.569 | 0.575 |
| peter2018 | | pos.AIS.30 | 0.845 | 0.850 | 0.661 | 0.721 | 0.807 |
| peter2018 | | pos.S288C.30 | 0.916 | 0.985 | 0.337 | 0.731 | 0.867 |
| yue2017 | 48 (32) | sim.30 | 0.155 | 0.131 | 0.024 | 0.083 | 0.083 |
| yue2017 | | pos.AIS.30 | 0.702 | 0.509 | 0.158 | 0.158 | 0.210 |
| yue2017 | | pos.S288C.30 | 0.710 | 0.840 | 0.320 | 0.690 | 0.580 |

COSIGT cannot build 22 regions (220,000 bp, 0 contigs pass its flank test, `bedtools_getfasta` fails on exactly these 22 in the 20 shards; 16 of them are in yue2017, 20 in peter2018, 2 in ygob_v1).
impg on these 22 regions, v2 (both_correct / scorable): sim.30 impg_new 1/16, impg_old 1/16, impg_graph 1/16, impg_graph_ln 1/16; pos.AIS.30 4/9, 2/9, 3/9, 2/9; pos.S288C.30 12/22, 13/22, 9/22, 15/22.
On the 1,031 regions COSIGT builds, v2 for sim.30 is impg_new 0.576, impg_old 0.605, impg_graph 0.463, impg_graph_ln 0.610, cosigt 0.621.

Score B (COSIGT-defined QV; fraction of bp in regions with QV / max QV >= 0.8, regions common to all tools): sim.30 (967 regions) impg_new 0.908, impg_old 0.934, impg_graph 0.900, impg_graph_ln 0.900, cosigt 0.939; pos.AIS.30 (838) 0.923, 0.962, 0.810, 0.876, 0.951; pos.S288C.30 (1,031) 0.921, 0.995, 0.492, 0.775, 0.913.

Agreement with COSIGT on the scorable regions (both both_correct / impg only / COSIGT only / neither), sim.30: impg_new 536/56/95/339, impg_old 546/67/85/328, impg_graph 423/51/208/344, impg_graph_ln 514/110/117/285; pos.S288C.30: impg_new 936/51/23/43, impg_old 957/84/2/10, impg_graph 290/36/669/58, impg_graph_ln 714/55/245/39.

Time and memory (lambda01, all 1,053 regions, 9 samples):

| run | wall | CPU (user + system) | max RSS KiB |
|---|---|---|---|
| impg genotype-infer new defaults, 8 threads | 1,039.4 s | | 504,912 |
| impg genotype-infer old defaults, 8 threads | 241.2 s | | 368,644 |
| impg graph path, sum of single-thread steps | | 117,166 s (read recruitment 78,088, bwa-mem2 and gfainject 17,273, kfilt index 11,703, query 6,436, bwa index 1,510, project 759 + 706, cos 277 + 210 + 204) | 2,414,592 (kfilt index) |
| COSIGT genotyping, 21 shards of 4 cores (5, 6-25) | 3:01:50 to 3:50:24 per shard of about 53 regions | 625,872 s | 2,408,448 |
| COSIGT truth graphs, 5 shards | 1:59 to 4:47:57 per shard | 177,495 s | 989,668 |

COSIGT system time exceeds user time (all.geno.6: 22,308 s system, 11,693 s user), and we measured the Snakemake process alone at 230 to 250% CPU during the run.
The first 4 genotyping shards ran about 12:10 h each at about 146 steps per hour and we stopped them (`cosigt-runs/stopped`), then reran their regions as 20 shards; their time is not in the table.

Complex set (111 regions, built by us: tuning set of the rule agent only, not a main result), v2: sim.30 impg_new 0.276, impg_old 0.349, impg_graph 0.237, impg_graph_ln 0.304, cosigt 0.355; pos.AIS.30 0.586, 0.723, 0.364, 0.544, 0.630; pos.S288C.30 0.549, 0.971, 0.319, 0.605, 0.450 (`tables/complex.*.tsv`, per gene `tables/complex.genes.tsv`).

## Rerun with impg main 51866e0 (2026-12-12)

The coordinator asked on 2026-12-12 to rescore with impg main after #420, #421, #422, #423 and #426.
`impg_new` is now genotype-infer with the defaults of main 51866e0 (#426 candidate rule; `impg/<set>.new.51866e0`), and `impg_graph_wq` is the third path with the same d98a430 region graphs and GAFs, and only `impg project --graph-contribution-model length-normalized --weight-queries` and `impg genotype cos --graph --graph-contribution-model length-normalized --target-path <S288C#0 P-line>` rerun with 51866e0 (`19-graph-main.sh`), the settings closest to COSIGT's `gafpack --len-scale --weight-queries`.
`impg_old` (span 0.8, anchor ratio 0) was then rerun with 51866e0 too (`impg/<set>.old.51866e0`), so impg_new and impg_old come from one commit; `impg_new_0e25462` and the d98a430 graph columns are unchanged.

Score A v2 on all 1,053 regions (both_correct / called scorable, then v2):

| sample | impg_new 51866e0 | impg_new 0e25462 | impg_old 51866e0 | impg_graph_ln | impg_graph_wq 51866e0 | cosigt |
|---|---|---|---|---|---|---|
| sim.2 | 571/1025 0.555 | 551/1024 0.529 | 571/1010 0.556 | 602/1026 0.580 | 582/1026 0.562 | 614/1010 0.597 |
| sim.5 | 601/1025 0.584 | 581/1024 0.558 | 601/1012 0.584 | 592/1026 0.571 | 604/1026 0.582 | 619/1010 0.600 |
| sim.10 | 599/1025 0.581 | 579/1024 0.555 | 597/1012 0.580 | 611/1026 0.589 | 604/1026 0.583 | 623/1010 0.605 |
| sim.30 | 610/1025 0.593 | 592/1024 0.568 | 613/1012 0.597 | 624/1026 0.602 | 631/1026 0.609 | 631/1010 0.612 |
| sra.AIS | 750/958 0.782 | 723/958 0.745 | 727/948 0.758 | 670/958 0.693 | 715/958 0.739 | 714/949 0.740 |
| pos.AIS.10 | 857/957 0.894 | 823/956 0.848 | 826/933 0.860 | 751/958 0.775 | 852/958 0.880 | 820/949 0.850 |
| pos.AIS.30 | 865/957 0.902 | 834/956 0.859 | 834/935 0.869 | 757/958 0.781 | 869/958 0.899 | 821/949 0.851 |
| pos.S288C.10 | 1049/1052 0.996 | 982/1053 0.917 | 1037/1040 0.985 | 757/1053 0.711 | 1041/1053 0.988 | 962/1031 0.903 |
| pos.S288C.30 | 1049/1052 0.996 | 987/1053 0.922 | 1038/1040 0.986 | 769/1053 0.723 | 1046/1053 0.993 | 959/1031 0.899 |

Score A v2 per published set, impg_new 51866e0 / impg_graph_wq 51866e0 / cosigt: ygob_v1 sim.30 0.616 / 0.625 / 0.638, pos.AIS.30 0.909 / 0.911 / 0.862, pos.S288C.30 0.999 / 0.994 / 0.920; peter2018 sim.30 0.567 / 0.571 / 0.575, pos.AIS.30 0.886 / 0.845 / 0.807, pos.S288C.30 0.994 / 0.992 / 0.867; yue2017 sim.30 0.131 / 0.071 / 0.083, pos.AIS.30 0.667 / 0.175 / 0.210, pos.S288C.30 0.980 / 1.000 / 0.580.
On the 22 regions COSIGT cannot build, both_correct / scorable for impg_new 51866e0 and impg_graph_wq: sim.30 1/16 and 1/16, pos.AIS.30 5/9 and 2/9, pos.S288C.30 19/22 and 22/22.
Score B (bp fraction with QVfrac >= 0.8, regions common to all tools), impg_new 51866e0 / impg_graph_wq / cosigt: sim.30 (967 regions) 0.927 / 0.918 / 0.939, pos.AIS.30 (838) 0.965 / 0.924 / 0.951, pos.S288C.30 (1,031) 0.999 / 0.988 / 0.913.
Agreement of impg_graph_wq with COSIGT on sim.30 (both / impg only / COSIGT only / neither): 595 / 36 / 36 / 359, against 423 / 51 / 208 / 344 for the d98a430 raw graph path.
We report COSIGT on all regions as it is, with no region removed after seeing the results (user, 2026-12-12): S288C#0 is unaligned in 34 of the 1,031 all-set graphs COSIGT built, where COSIGT gets both haplotypes right in pos.S288C.30 in 3 of 34 regions against 956 of 997 elsewhere, because PGGB with wfmash `-p 90` leaves a path carrying an extra Ty element of about 5.9 kb as its own nodes; other haplotypes are unaligned too (AIS#2 33, ABA#0 13, CIH#2 14, CIH#1 7, AIC#0 6, AIS#1 2 graphs; next section).
Complex set (tuning set of the rule agent only), v2 impg_new 51866e0 / impg_graph_wq / cosigt: sim.30 0.400 / 0.317 / 0.355, pos.AIS.30 0.890 / 0.607 / 0.630, pos.S288C.30 0.993 / 0.975 / 0.450.
With impg_old on 51866e0, v2 is 0.556, 0.584, 0.580, 0.597 (sim.2 to sim.30), 0.758 (sra.AIS), 0.860 and 0.869 (pos.AIS), 0.985 and 0.986 (pos.S288C), against 0.555, 0.584, 0.581, 0.593, 0.782, 0.894, 0.902, 0.996, 0.996 for impg_new; per set, impg_old v2 on pos.AIS.30 is ygob_v1 0.889, peter2018 0.841, yue2017 0.333, and on the 22 regions COSIGT cannot build it gets 1 of 9 (pos.AIS.30) and 16 of 22 (pos.S288C.30); score B for impg_old: sim.30 0.937, pos.AIS.30 0.962, pos.S288C.30 0.999; complex v2: sim.30 0.314, pos.AIS.30 0.679, pos.S288C.30 0.900. genotype-infer old defaults 51866e0: 165.1 s wall on 16 threads, peak RSS 353,992 KiB.
Time, all 1,053 regions and 9 samples: genotype-infer 51866e0 171.5 s wall on 16 threads (cores 64-79), peak RSS 362,692 KiB (0e25462: 1,039.4 s on 8 threads); graph genotype steps 51866e0 796.8 s (project) + 218.9 s (cos) summed over single-thread steps, 46 s wall on 32 lanes, peak RSS 75,584 KiB.

## COSIGT at YBL100W-C in pos.S288C.30 (investigated 2026-12-12, user approval)

Problem: COSIGT scores the true genotype S288C#0/S288C#0 at cosine 0.0722 and calls ABA#0/AIS#1 at 0.8107 (complex region S288C#0#chrII:24141-39141, pos.S288C.30, reads simulated from S288C).
We rebuilt the call with COSIGT's own inputs and containers (`20-cosigt-case.sh`; 3,060 reads in the region, 0 unmapped reads, 9,900 GAF records) and got the same call and cosine to 16 digits.
Cause: PGGB built the S288C#0 path as one node of 15,000 bp that no other path visits, because wfmash (`-s 5000 -p 90`) wrote 0 alignment records involving S288C#0 (15 records among the other 6 contigs).
S288C#0 carries 5,964 bp that the other 6 contigs lack, at offsets 5893-11857 of the window, which align to R64 chrII:29638-35602, the Ty2 element YBLWTy2-1 (plus 376 bp at the tau LTR YBLCtau1); minimap2 -x asm5 aligns ABA#0 (8,570 bp) and AIS#1 (8,649 bp) to all 15,000 bp of S288C#0 with 8,539 and 8,613 matching bases, so the identity over the block is about 0.57, below wfmash's 90%.
With one node, the S288C#0 path vector has one non-zero entry, so its cosine with the sample is the sample coverage on that node over the norm of the whole sample vector: 18.21 / 252.12 = 0.0722 (`cmd/cosigt/main.go` lines 35-73, `GetMagnitudeWeighted`, `GetDotProductWeighted`, `GetCosineSimilarityWeighted`; the reads that bwa-mem2 aligns equally well to S288C#0 and to the other contigs are split by `gafpack --weight-queries` and land on the 238 nodes the other paths share).
The node mask removes 0 of 239 nodes, and 6 of 6 contigs pass the flank test, so neither the mask nor the flank filter is involved (`tables/cosigt-case.YBL100W-C.pos.S288C.30.txt`).
The same cause in other regions (`cosigt_isolated.py`, `tables/cosigt-path-shared.<set>.tsv`): S288C#0 shares 0 bp with any other path in 31 of 95 complex and 34 of 1,031 all graphs COSIGT built, and in all 65 wfmash wrote 0 records involving S288C#0; the S288C#0 path is longer than the median other path by a median of 5,914 bp (complex) and 5,918 bp (all), the length of a Ty element.
In pos.S288C.30, COSIGT gets both haplotypes right in 3 of 34 such all-set regions against 956 of 997 regions where S288C#0 shares nodes, and in 2 of 31 complex such regions against 53 of 64.
Paths of other haplotypes are isolated too (all set: AIS#2 33, S288C#0 34, CIH#2 14, ABA#0 13, CIH#1 7, AIC#0 6, AIS#1 2 paths); in pos.AIS.30, COSIGT gets both right in 17 of 29 all-set regions with an isolated AIS path against 804 of 920 without.

## impg defects found on the graph path (reported, not worked around)

1. `impg query` on a TPA with a FASTA that holds only part of the sequences panics at src/impg.rs:1246.
2. impg's ragc (ebfa5eb) cannot open archives written by agc 2.1 ("collection-samples stream not found"); archives written by ragc work, and the region graph is byte-identical from PAF or TPA, FASTA or AGC in 9 of 9 regions (`12-input-check.sh`).
3. `impg genotype cos --graph` refuses a target path whose name contains `:start-end`; with an explicit interval it cuts every candidate path to the target's offsets (AIS#1 path of 23,100 bp scored on 0-15000). We therefore score the whole graph without `--target-path`.
4. `impg genotype cos` has no counterpart of gafpack `--weight-queries`.
5. `impg genotype cos` stops with "sample graph pack has zero coverage" when no read aligns to the region graph; we record a no-call (7 region-sample pairs in the all set).

Status on main 51866e0: 1 fixed by #420, 2 by #423, 3 by #421, 4 by #422; 5 is open. COSIGT in the same case writes a call with cosine 0 (`cmd/cosigt/main.go` lines 66-73 return 0 for a zero magnitude, lines 483-495 order ties by name, line 278 writes the first row): sim.2, sim.5, sim.10 and sim.30 at NFT1 (chrXI:649919-659919) get ABA#0#chrXI:649604-659605 twice at cosine 0, the only 4 cosine-0 calls among COSIGT's 9,279 (not scorable, the true haplotype is absent).
