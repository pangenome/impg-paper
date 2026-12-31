# genotype-human

Question: on the COSIGT human benchmark, repeated with COSIGT's own regions, samples, assemblies, alignments, reads, recruitment and scoring, how often do impg's two genotypers (the graph path and the SYNG path) call a high-quality haplotype pair, next to COSIGT run with the same threads on the same host?
User decisions: 2026-12-12 (repeat the COSIGT benchmark exactly, impg as genotyper, published per-sample COSIGT results as comparator, stage 1 = pilot: 5 HPRCy1 samples, all 326 CMRG regions, 30X, leave-zero-out), 2026-12-17 (impg integrates COSIGT's steps), 2026-12-18 (fair run: every tool with the same threads and cores).

Work directory: `lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human/` (W, scripts copied to `W/scripts/`).
Read only: `ci-tmp/genotype-check` (Snakemake 9.23.1 environment and the COSIGT 4b345e6 containers).

## Source, checked against the paper

Bolognini et al., "COSIGT: population-scalable genotyping of complex loci from low-coverage sequencing data using pangenome graphs", Genome Biology 2026, doi 10.1186/s13059-026-04242-4 (PMC13551797), Methods read in full, paper repository davidebolo1993/cosigt_paper 3d84bf8 (files copied to `resources/`), pipeline davidebolo1993/cosigt master 4b345e6.

| item | paper / repository | what we use |
|---|---|---|
| regions | 326 CMRG loci from the Locityper set, refined with the COSIGT refine module and Flagger, which "adjusted coordinates for 4 of these 326 loci" | `resources/cmrgs_refined.hprcy1.bed` (326 rows, it differs from `cmrgs.hprcy1.bed` in 3 rows: HYDIN, HLA-DRB5, HLA-DQA1) |
| assemblies | 38 HPRCy1 samples, hifiasm assemblies of the HPRC year 2 release (r2 v1.0.1, freeze 2), HG03492 excluded, partitioned by chromosome with the consortium annotation, plus CHM13 v2.0 per chromosome, plus GRCh38 | the 76 URLs of `resources/assemblies/hprcy1.txt`, the published per-chromosome contig lists `hprcy1.bychrom/chr1-22.ids.txt` (4,808 contigs, CHM13 included), GRCh38 added by COSIGT itself |
| Flagger mask | HPRC Flagger blocks excluded | `resources/flagger.exclude.hprcy2.bed` as COSIGT's `flagger_blacklist` |
| reads | 1000 Genomes high-coverage CRAMs (`resources/1000G.hprcy1.txt`, 38), realigned with bwa mem -Y -K 100000000 to the GENCODE 46 GRCh38 primary assembly | the same CRAMs (md5 checked against the 1000 Genomes sequence index), realigned the same way, see "Deviations" |
| alignments | minimap2 -x asm20 of each chromosome partition to the GRCh38 chromosome | COSIGT 4b345e6 rules (minimap2 2.31 container) |
| recruitment | reads overlapping the region (samtools view -L) plus unmapped reads with one exact unique 31-mer of the region's alleles (meryl + kfilt filter -n 1 -m 0) | COSIGT 4b345e6 rules, outputs kept with --notemp |
| metric | QV_pred = -10 log10(max(0.5, edit distance) / alignment length), edlib, both assignments, higher sum kept, only samples with exactly 2 haplotypes | COSIGT `compute_qv` (edlib 1.2.7 container), `07-score.py` |
| headline | 30X leave-zero-out CMRG: 93.9% high-quality (QV > 33) COSIGT calls, Locityper 98.2% | recomputed from `cosigt_locityper_cmrgs_hprcy1_30X.tsv.gz`: 23,142 of 24,648 haplotype QVs > 33 (93.89%), Locityper 24,208 (98.21%), in 12,324 sample-region rows (38 x 326 = 12,388 minus 64 without exactly 2 haplotypes). The unit is one haplotype QV (`plot/src/fig2_main/panel_b.r` pivots QV_1 and QV_2) |
| leave-all-out | 36 HPRCy1 samples genotyped on graphs of 65 HGSVCv3 assemblies + CHM13 + GRCh38 (CMRG), 62 HGSVCv3 samples on 38 HPRCy1 assemblies (SV) | stage 2 |
| SV regions | 265 regions, leave-zero-out = 64 HGSVCv3 samples on HGSVCv3 graphs at 30X | stage 2 |

Pilot samples, fixed before any run: the first 5 of `resources/1000G.hprcy1.txt` (HG00438, HG00621, HG00673, HG00733, HG00735).

## Scoring

Scoring (`07-score.py`) uses COSIGT's `compute_qv` on every call.
A graph-path call is a path of the impg graph, which `impg query` names `contig:start-end`.
We score the COSIGT region sequence of the same contig that overlaps the call most, so that both methods are scored on the same truth set and the same sequences, and we flag calls without an overlapping COSIGT sequence as `own_sequence` and score their own interval.
A SYNG call is a contig interval and we score it the same way.
A missing call is reported as `NO_CALL` with its reason and scored as wrong.

## Deviations from the paper

- Read realignment of a subset only (`03-reads.sh`). COSIGT itself does not realign reads: its rules read the sample BAM given in `samples.tsv` and take the reads in the region (`workflow/rules/samtools.smk` lines 32-38 in 4b345e6, `samtools view -T REF -L region.bed -M -b`) and every unmapped read (lines 77-82, `samtools view -u -f 4`), the latter filtered by kfilt. The realignment of the whole CRAM to the GENCODE 46 primary assembly with `bwa mem -Y -K 100000000` is the paper's preprocessing (Methods), with no script in davidebolo1993/cosigt_paper 3d84bf8 (`resources/alignments/README.md` points to the Methods). We realign only the read pairs with at least one record in a region ±20 kb, unmapped, or on an ALT, decoy, HLA or EBV sequence of the 1000 Genomes header (sequence ids 194 and above, after the 194 primary sequences), with the same bwa command.
  What is the same: every pair that the whole-CRAM realignment can place in a region through a change of reference. The chr1-22 sequences of the 1000 Genomes reference and of the GENCODE primary assembly have the same lengths and differ at 11,144,528 bases, 11,144,439 of them N-masked false duplications on chr5, chr14, chr19, chr21 and chr22 in the 1000 Genomes reference only, and 1 base inside a region ±20 kb (ZNF469, chr16) (`03b-ref-diff.py`, `tables/ref_diff.tsv`). Reads leave the region for the unmasked copies, and those reads are in our subset. Reads on the ALT, decoy, HLA and EBV sequences that the primary assembly lacks are in our subset.
  What differs: a pair placed elsewhere on chr1-22 in the 1000 Genomes CRAM, with no record in a region ±20 kb, that bwa mem places in a region after realignment through an equal-score tie broken differently or through different insert-size statistics of its batch. bwa mem breaks ties between equal hits with a hash of the read's index in the input (bwa `bwamem.c` line 553 `hash_64(id+i)` with `id = n_processed + i`, line 1224, and `bwamem_pair.c` line 248) and estimates insert sizes per batch of -K bases, so the paper's own placement of such reads depends on the order in which they fed the reads to bwa, which the Methods do not give.
  This set of reads cannot be reproduced exactly from the paper, with the whole CRAM or with a subset. We measured it on HG00438 with a whole-CRAM realignment (`03c-whole.sh`, see "Whole-CRAM check").
- minimap2 threads per batch job 3 instead of 6 (a chr22 batch used 469 s CPU in 243 s wall with 6 threads), and minimap2 output does not depend on -t.
- kfilt threads per job 2 instead of 8: 8-thread jobs used 1.2 to 2.8 cores. On chr7_100946817_101058923 of HG00438, -t 2 and -t 8 keep the same 95 reads, and two -t 8 runs write them in different orders, so the read order is not fixed in COSIGT either.
- odgi_viz and pangene_viz off (figures only).
- `impg query --sequence-files` refuses a `.fa.gz` file next to a `.fasta.gz` file, so `05-graph-region.sh` links COSIGT's GRCh38 chromosome FASTA under a `.fa.gz` name (same bytes).

## Whole-CRAM check (HG00438)

User approval 2026-12-12: we realigned the whole HG00438 CRAM (374,982,351 read pairs, `03c-whole.sh`, the paper's bwa mem -Y -K 100000000 command) and ran COSIGT's recruitment on it.
Recruited reads (`10-whole-reads.py`, `tables/whole_reads.tsv`), summed over the 326 regions: region reads 4,648,580 with the subset, 4,704,850 with the whole CRAM, 4,618,913 shared, 29,667 only in the subset, 85,937 only in the whole CRAM. kfilt-recruited unmapped reads 4,007 and 4,010, 4,004 shared.
301 of 326 regions differ in at least one read, with a median difference of 0.08% of the region's reads (90th percentile 0.81%).
Six regions differ by more than 35%: KCNE1, H19, DNMT3L, CBS, TRAPPC10, FCGR2B. In KCNE1 (chr21_34372623_34512210), 5,514 read names are only in the whole-CRAM set. 3,681 of them are also in the subset realignment, 3,626 of these on chr21 with MAPQ < 20 outside the region, and in the whole-CRAM BAM all their 10,952 records in the region ±20 kb have MAPQ < 20. These are the equal-score placements that the bwa mem tie-break by read index decides (see "Deviations").
The impg region graphs of that check (impg 8590983) were byte-identical in both runs, 326 of 326 `g.gfa`. `05-graph-region.sh` built them with `impg query -t 1`, and with 1 thread impg's graph sort is deterministic (see "impg graphs are not reproducible at -t 8").
We deleted the whole-CRAM BAM (33.7 GB) after the check.

## COSIGT steps and their impg equivalents

COSIGT = davidebolo1993/cosigt 4b345e6. impg = pangenome/impg main at the build named in each row. "Fair run" = the comparison below (`32-fair.sh`, impg fa5e9760).

| COSIGT step | impg equivalent | check against COSIGT | used in the fair run |
|---|---|---|---|
| region projection, Flagger blacklist (`bedtools intersect -v`, any overlap), 200 kb pair merge and 1 kb flank filter (`bedpe_merge_filter.sh`) | `impg query --no-merge --exclude-bed --pair-merge 200000 --span-flanks 1000` (#447) | COSIGT's filtered rows in 326 of 326 regions, 25,043 of 25,043 rows (`30-region-filter-impg.py`) | yes, impg fa5e9760 |
| region graph: PGGB `-c 2 -k 101 -x auto`, `-s` from the shortest sequence, `odgi sort -Y -H` | `impg query -o gfa`: FastGA (default) or wfmash alignments, seqwish port (`--min-match-len` 23 by default), POA smoothing (`--poa-scoring` 2,4,6,2,24,1 by default), gfaffix, unchop (#446), gfasort | different graph builder. On COSIGT's genotyper, impg 7eb8885 graphs (with unchop) give 3,084 haplotype QVs > 33 against 3,106 on COSIGT's PGGB graphs (impg 4c9ab4f1 graphs without unchop: 2,190) | yes, the difference under test |
| `odgi paths -H`, panplexity `-t auto -k 16 -w 100 -d 100 --complexity linguistic`, `coverage_outliers.r`, cosigt 0.2 genotyper (every multiset of paths, ties within 1e-10 by name) | `impg genotype cos` defaults (#443) | on COSIGT's graphs and gafpack coverage: calls equal in 1,630 of 1,630 sample-regions, masks equal in 326 of 326 regions (`22-cosigt-mode-all.sh`) | yes |
| panplexity as a program | panplexity as a library inside `impg genotype cos` (#451, panplexity #5) | mask, BED and weights byte-identical on 357 GFAs, calls and mask identical in 1,630 of 1,630 sample-regions (section below) | no: #451 merged after fa5e9760, which has impg's own implementation of the panplexity mask (#443) |
| `gafpack --len-scale --weight-queries` | `impg project --graph-contribution-model length-normalized --weight-queries`, and `impg project -o gafpack` (#444) | output bytes identical in 1,630 of 1,630 files for each of 8 gafpack modes (`24-gafpack-check.sh`) | yes |
| read recruitment: `samtools view -L` region reads plus unmapped reads kept by `kfilt filter -n 1 -m 0` | `impg recruit` (#448) | mapped reads equal in content and order, unmapped reads equal as sets, 1,630 of 1,630 sample-regions (section below) | no: every method reads COSIGT's recruited reads (shared step) |
| read alignment: `bwa-mem2 mem -p -h 10000 -c 500` (retry with `-c` halved), `gfainject --alt-hits 10000` | none in impg | same commands and containers outside impg | yes, outside impg for both tools |
| clustering (DBSCAN on `odgi similarity`), labels only | none | does not change the call | COSIGT only |

## Fair run (user 2026-12-18)

Question: with every COSIGT step that impg now has (region filter, mask, genotyper, coverage), the same reads, the same threads and the same cores, how often does each tool call a high-quality haplotype pair, and what does each step cost in time and memory?

- Samples and regions: the 5 pilot samples (HG00438, HG00621, HG00673, HG00733, HG00735), 30X, the 326 CMRG regions of `resources/cmrgs_refined.hprcy1.bed`.
- Shared steps, run once by COSIGT 4b345e6 in the pilot (`cosigt-run`) and read by every method: minimap2 asm20 alignments of the partitions to GRCh38 and COSIGT's read recruitment. We report their cost separately, labelled shared.
- impg: pangenome/impg main fa5e9760 (2026-12-18, #447 merge), binary `W/fair/impg-target/release/impg`.
- `32-fair.sh` runs every job with 8 threads (`T=8`), 4 jobs at a time per runner, under GNU time (`%e %U %S %M`) into `W/fair/steps/TOOL.KEY.tsv`. COSIGT steps are the resolved commands of COSIGT's rules with the thread options set to 8, in COSIGT's containers.

Methods (names as in the tables):

- `cosigt published`: the published QVs of COSIGT's calls (`cosigt_locityper_cmrgs_hprcy1_30X.tsv.gz`). `cosigt`: the same published calls rescored by us.
- `cosigt.ours`: COSIGT 4b345e6 run to the end by Snakemake on our inputs (2026-12-16).
- `cosigt.fair`: COSIGT's steps in `32-fair.sh` (region filter, PGGB, odgi, panplexity, coverage mask, clustering, bwa-mem2, gfainject, gafpack, cosigt). Its filtered BEDPE and region FASTA equal those of `cosigt-run` in 326 of 326 regions (`tables/fair.cosigt_check.tsv`, both columns 0 in 326 rows).
- `graph.fair`: the impg graph path. `impg index`, `impg query -o gfa` with the #447 region filter (FastGA, the default aligner), bwa-mem2 + gfainject outside impg on the graph's path sequences, `impg project --graph-contribution-model length-normalized --weight-queries -o pack-tsv`, `impg genotype cos --ploidy 2 --top-n 1` with the default COSIGT rules.
- `graph.det`: `graph.fair` with `impg query --deterministic` (user 2026-12-18).
- `graph.wfmash`: `graph.fair` with wfmash and PGGB's wfmash settings where impg has a flag (`--wfmash --map-pct-identity 90 --num-mappings 2:2 --min-aln-length 25000 --sparsify wfmash:auto --no-filter`), lambda01. `graph.wfmash.tux`: the same on tux09.
- `graph.wfmash.k101`, `graph.wfmash.poa`, `graph.wfmash.both` (user 2026-12-18): `graph.wfmash` plus `--min-match-len 101` (PGGB's `-k 101` in COSIGT), plus `--poa-scoring 1,4,6,2,26,1` (PGGB's asm20 POA scores), plus both. Tux06, tux07, tux08.
- `syng.fair`: the impg SYNG path. One SYNG index per chromosome of the 77 haplotype sequences plus GRCh38, COSIGT's reads of the chromosome's regions (each read once), `impg map -o pack` and `-o gaf`, `impg genotype-infer --ploidy 2 --stitch none` with the default candidate rule.

### Layout and contention

lambda01 has 256 logical CPUs. Each runner gets 16 physical cores of NUMA node 1 plus their SMT siblings: impg and SYNG on 96-111,224-239, COSIGT on 112-127,240-255 (first runners, from 10:27 CET), a second impg runner on 64-79,192-207 and a second COSIGT runner on 80-95,208-223 (`34-fair-extra.sh`, from 10:53 CET). Several runners of one tool share the job list, and a job runs on the cores of the runner that claimed it.
Jobs per core set (`tables/fair.layout.tsv`, from the job logs): COSIGT 175 regions on 112-127 and 151 on 80-95, impg 180 on 96-111 and 146 on 64-79, impgw 169 on 96-111 and 157 on 64-79, SYNG 10 chromosomes on 96-111 and 12 on 64-79, impgd 326 on 96-111 (13:33 to 15:04 CET). The layout table shows 131, 25 and 12 jobs for the second runners because the reruns below rewrote those logs.
erikg's jobs used lambda01 cores 0-63 and their SMT siblings 128-191 during all runs, so we placed no fair-run job there.
Contention: another agent's build ran on cores 32-95 from 11:06 to 11:56 CET. `37-fair-rerun.sh` listed every fair-run job on 64-79 or 80-95 that overlapped that window (`tables/fair.contended.tsv`: COSIGT 25 regions, impg 131 regions, SYNG 12 chromosomes), moved their outputs aside and reran them on the same cores with the same 4 jobs x 8 threads (12:58 to 13:58 CET). The tables use the reruns.
tux runs: tux06 to tux09, Debian 11, lambda01's impg fa5e9760 binary (md5 06473b08), bwa-mem2 2.2.1 (avx2) and gfainject 0.2.1 in an Ubuntu 24.04 Singularity sandbox, cores 24-39,72-87, 4 jobs x 8 threads, outputs on local `/scratch`, started 13:21 CET, copied to `lambda01:/moosefs/guarracino/impg-paper/genotype-human-fair-tux/fair/`.
We compare times only within one host: lambda01 for the tools, tux for the wfmash variants.

### Results

Unit: one haplotype QV, as in the paper. High quality = QV > 33. 1,623 sample-regions have exactly 2 truth haplotypes, 3,246 haplotype QVs per method (7 sample-regions with 0, 1 or 3 truth haplotypes are not scored, as in COSIGT). Halves: regions at even (1,618 QVs) and odd (1,628 QVs) positions of the sorted region list (`cosigt-mode/regions.txt`). We tuned nothing on either half. Every method returned a call for all 1,623 scored sample-regions (0 NO_CALL).
Tables: `tables/fair.score.tsv` (every call), `tables/fair.accuracy.tsv` (per method, half and sample), `tables/fair.pairs.tsv`.

| method | host | QV > 33 of 3,246 | even half of 1,618 | odd half of 1,628 | same pair as `cosigt.fair` of 1,623 |
|---|---|---|---|---|---|
| cosigt published | | 3,113 (95.90%) | 1,551 | 1,562 | 1,608 |
| cosigt (published calls, our scoring) | | 3,113 (95.90%) | 1,551 | 1,562 | 1,608 |
| cosigt.ours | lambda01 | 3,106 (95.69%) | 1,547 | 1,559 | 1,612 |
| cosigt.fair | lambda01 | 3,112 (95.87%) | 1,550 | 1,562 | |
| graph.fair (FastGA) | lambda01 | 3,083 (94.98%) | 1,532 | 1,551 | 1,534 |
| graph.det (FastGA, `--deterministic`) | lambda01 | 3,084 (95.01%) | 1,536 | 1,548 | 1,532 |
| graph.wfmash | lambda01 | 3,108 (95.75%) | 1,547 | 1,561 | 1,581 |
| graph.wfmash.tux | tux09 | 3,109 (95.78%) | 1,545 | 1,564 | 1,584 |
| graph.wfmash.k101 | tux06 | 3,112 (95.87%) | 1,551 | 1,561 | 1,591 |
| graph.wfmash.poa | tux07 | 3,112 (95.87%) | 1,548 | 1,564 | 1,588 |
| graph.wfmash.both | tux08 | 3,112 (95.87%) | 1,550 | 1,562 | 1,589 |
| syng.fair | lambda01 | 2,664 (82.07%) | 1,322 | 1,342 | 827 |

Sample-regions right (both QVs > 33) against `cosigt.fair` (both right, only the method, only `cosigt.fair`, neither): graph.fair 1,468, 8, 33, 114. graph.det 1,469, 9, 32, 113. graph.wfmash 1,492, 9, 9, 113. graph.wfmash.k101 1,495, 5, 6, 117. graph.wfmash.poa 1,496, 6, 5, 116. graph.wfmash.both 1,494, 6, 7, 116. syng.fair 1,107, 50, 394, 72. cosigt.ours 1,495, 1, 6, 121.
graph.wfmash on lambda01 and on tux09 (same command, Hogwild sort at -t 8) give the same pair in 1,608 of 1,623 sample-regions. graph.det and graph.fair give the same pair in 1,565 of 1,623.

Time and memory on lambda01, same layout for every tool (4 jobs x 8 threads per runner, 16 physical cores plus SMT siblings), GNU time summed over jobs (`tables/fair.time_totals.tsv`, steps in `tables/fair.time.tsv`):

| tool | per region or chromosome: wall-sum h, CPU h | per sample, 5 samples: wall-sum h, CPU h | all: wall-sum h, CPU h, peak RSS MB |
|---|---|---|---|
| cosigt.fair | 13.105, 57.111 | 4.452, 8.465 | 17.557, 65.576, 2,676.7 |
| graph.fair | 3.045, 17.321 | 3.468, 5.739 | 6.513, 23.060, 2,612.4 |
| graph.det | 2.863, 16.678 | 3.141, 5.101 | 6.004, 21.779, 2,609.7 |
| graph.wfmash | 4.993, 35.718 | 3.880, 6.728 | 8.872, 42.445, 4,403.8 |
| syng.fair | 2.629, 2.836 | 0.775, 3.149 | 3.404, 5.985, 3,081.4 |

The per-region columns include the index step (22 chromosomes, under 0.01 h for every tool). The largest single steps: COSIGT's `pggb` 42,799 s wall-sum and 198,857 CPU s for 326 regions, impg's `query` 10,193 s and 61,882 CPU s (FastGA) or 17,110 s and 128,013 CPU s (wfmash), SYNG's index 8,982 s and 9,713 CPU s for 22 chromosomes.
graph.det took 6.004 h against 6.513 h for graph.fair over the whole run. The two runs had different neighbours on the host (graph.fair ran next to COSIGT and its impg rerun next to the COSIGT and SYNG reruns, graph.det next to the COSIGT and SYNG reruns until 13:58 CET, then without other fair-run jobs), so this difference is not the cost of `--deterministic`. We measured that cost on 4 regions (next section).

Shared steps, run once by COSIGT in the pilot (Snakemake benchmark files, last attempt of each job, `tables/fair.shared_time.tsv`), and needed by every method:

| shared step | jobs | wall-sum h | CPU h | peak RSS MB |
|---|---|---|---|---|
| alignment: minimap2 asm20 batches, PAF merge per region, `pansnspec_target` | 902 | 102.66 | 178.38 (CPU missing in 64 jobs) | 28,800.9 |
| read recruitment: alignment BED, samtools, meryl, kfilt, 5 samples | 4,571 | 55.89 | 19.65 (CPU missing in 3,841 jobs) | 17,721.9 |

wfmash variants on tux (same layout on each node, `*.tux` rows of `tables/fair.time_totals.tsv`):

| variant | host | all: wall-sum h | CPU h | peak RSS MB | `query` wall-sum s |
|---|---|---|---|---|---|
| graph.wfmash.tux | tux09 | 4.525 | 19.737 | 5,120.9 | 8,400.6 |
| graph.wfmash.k101 | tux06 | 4.593 | 20.422 | 4,437.5 | 8,760.9 |
| graph.wfmash.poa | tux07 | 4.467 | 20.033 | 4,705.3 | 8,469.2 |
| graph.wfmash.both | tux08 | 4.452 | 19.768 | 4,500.6 | 8,430.1 |

### Reruns: how many calls changed

We compared the haplotype pair of every rerun job with its first run (pair as an unordered set: COSIGT `cosigt_genotype.tsv` columns 2 and 3, impg `cos.tsv` column 9 of the first call row, SYNG the call files). The `calls_check` tables (`tables/fair.rerun.*.calls_check.tsv`) compare whole call rows, so they also count changed cosines with the same pair: COSIGT 77 of 125 files, impg 479 of 655, SYNG 0 of 60.

| tool | sample-regions rerun | same pair | changed pair | haplotype QVs > 33, first run / rerun |
|---|---|---|---|---|
| COSIGT (`cosigt.fair`) | 125 | 124 | 1 | 3,113 / 3,112 |
| impg graph path (`graph.fair`) | 655 | 646 | 9 | 3,085 / 3,083 |
| impg SYNG path (`syng.fair`) | 60 (12 chromosomes x 5) | 60, files identical | 0 | 2,664 / 2,664 |

COSIGT: chr2_1374066_1544598, HG00735, QVs 55.53 and 55.27 in the first run, 55.27 and 3.80 in the rerun.
impg: chr20_64080064_64100643 in 4 samples (one haplotype becomes GRCh38, for example HG00673 46.96 and 46.63, then 46.96 and 8.77, 4 fewer QVs > 33), chr19_43504943_43527249 in 2 samples (GRCh38 replaced by HG00621#2, for example HG00621 46.69 and 12.96, then 46.69 and 46.69, 2 more), chr3_128619528_128681102 in 3 samples (the first haplotype changes, for example HG00438 35.77 and 13.50, then 51.09 and 13.57, no change in the count).
We scored the first-run calls with `07-score.py` pointed at the moved outputs (`W/fair/contended/`).

### impg graphs are not reproducible at -t 8

Problem: two runs of the same `impg query -o gfa` with 8 threads give different graphs, so the graph path can change its call between runs.
Example: NDUFAF1 (chr15_41380371_41402519), 3 runs with `-t 8` give graphs of 838, 878 and 837 nodes with 3 different topologies (`38-det-test.sh`, fingerprint of `det-gfa_fp.py`, independent of node ids, order and orientation). 3 runs with `-t 8 --deterministic` and 2 runs with `-t 1` give the same graph, 714 nodes, the same fingerprint in all 5.
Cause: impg's graph sort (gfasort pipeline `Ygs`, path-guided SGD then grooming then topological sort) runs the path SGD Hogwild-style when it has more than 1 thread: threads update node positions without locks, so the node order depends on thread timing (impg fa5e9760 `src/graph.rs` 978-1045, `sort_gfa_pipeline`). The smoothing (POA) works on blocks of the sorted graph, so a different order gives different blocks and a different smoothed graph. `--deterministic` runs the SGD in fixed-order batches on the thread pool, and `-t 1` takes the same path.
With `--gfa-engine seqwish` (no smoothing), 2 runs with `-t 8` also differed (629 nodes both, 2 fingerprints). We did not look for the cause there.
On 3 more regions (`39-det-cost.sh`), 2 runs each: `-t 8` gave 2 different graphs in each region, `-t 8 --deterministic` gave identical graphs in each region (`tables/det_test.fingerprint.tsv`).
The pilot graphs (`05-graph-region.sh`, impg 8590983) were built with `-t 1`, so the whole-CRAM check found them identical.

Cost of `--deterministic` at `-t 8` (lambda01 cores 128-135, the SMT siblings of erikg's busy cores 0-7, so absolute times carry that load, runs interleaved, `tables/det_test.time.tsv`):

| region | graph nodes, `-t 8` / `--deterministic` | wall s, `-t 8` | wall s, `--deterministic` | CPU s (user + sys), `-t 8` | CPU s, `--deterministic` | peak RSS MB, `-t 8` / `--deterministic` |
|---|---|---|---|---|---|---|
| chr15_41380371_41402519 (NDUFAF1) | 837 to 878 / 714 | 9.53, 9.71, 9.82 | 9.96, 10.06, 10.10 | 54.66 to 55.39 | 57.28 to 58.38 | 616 to 661 / 587 to 626 |
| chr12_6786858_6820799 | 1,454 / 1,436 | 14.10, 14.25 | 15.02, 15.14 | 84.11, 84.38 | 90.90, 91.08 | 597 to 673 / 619 |
| chr3_195739705_195812134 | 3,077 and 3,110 / 3,252 | 54.76, 55.28 | 70.18, 71.04 | 323.60, 327.96 | 446.49, 449.93 | 972 to 1,142 / 1,057 to 1,090 |
| chr2_950849_1367613 | 14,322 and 14,130 / 13,977 | 185.73, 186.54 | 204.53, 205.33 | 1,212.01, 1,211.43 | 1,353.19, 1,360.69 | 2,434 to 2,439 / 2,427 to 2,429 |

`-t 1` on NDUFAF1: 44.51 and 44.13 s wall, the same graph as `--deterministic`.
On the whole pilot, `--deterministic` moved the QV > 33 count from 3,083 (graph.fair) to 3,084 (graph.det), and 58 of 1,623 pairs changed, the size of the run-to-run change of graph.fair itself (9 of 655 in the reruns above).

## Read recruitment in impg (impg #448)

`impg recruit -a realigned.bam -r GRCh38 -b regions.bed -s sequences.tsv -O DIR` on COSIGT's input BAMs (`cosigt-mode/recruit/`, check `31-recruit-check.py`).
Mapped reads equal COSIGT's `samtools_fasta_mapped` output in content and order in 1,630 of 1,630 sample-regions (22,856,101 reads), unmapped reads equal COSIGT's `kfilt_filter_unmapped` output as sets in 1,630 of 1,630 (20,848 reads, kfilt writes them in thread order).
Time: impg 845 s wall-sum for 5 samples (6 threads each, max RSS 2.4 GB), COSIGT 169,220 s wall-sum (samtools 48,940 s, meryl 32,709 s, kfilt 87,571 s, max RSS 17.7 GB).
On the 1000 Genomes CRAM with GENCODE GRCh38, impg stops on a slice whose reference MD5 differs (chr16:88365633-88399301), and so does samtools 1.23.1 (`samtools view -T GENCODE HG00438.final.cram chr16:88382960-88440797`: "MD5 checksum reference mismatch", exit 1). An MD5 bypass added in 53d836bd was removed in 0c458c4. COSIGT itself reads the realigned BAMs, not the CRAMs.

## panplexity as a library (panplexity #5, impg #451)

panplexity CLI before/after the library split: mask, BED and weights byte-identical on 357 GFAs (326 COSIGT CMRG graphs + 31 fair-run graphs, linguistic and entropy). `impg genotype cos` with the library on COSIGT's graphs and gafpack coverage: calls and mask identical in 1,630 of 1,630 sample-regions, wall-sum 277.5 s before and 771.1 s after, mean peak RSS 30,166 KiB before and 154,477 KiB after (-t 1, tux09, scripts in tux09:/scratch/guarracino/tmp/impg-paper/panplexity-lib/).

## Scripts of the fair run

- `32-fair.sh`: one job or one runner per tool (`cosigt`, `impg`, `impgd`, `impgw`, `impgwk`, `impgwp`, `impgwb`, `syng`), `FAIR_TUX` for the tux nodes. `34-fair-extra.sh`: the second runners. `35-fair-wfmash.sh`: `impgw` after the SYNG runs. `36-fair-variants.sh`: the wfmash variants on lambda01 (it ran no job, the tux runs replaced it). `37-fair-rerun.sh`: list and rerun the contended jobs.
- `07-score.py` (`FULL=1 FAIR=1 FULL_SAMPLES="HG00438 HG00621 HG00673 HG00733 HG00735"`) and `33-fair-tables.py`:

```
cd W
FULL=1 FAIR=1 FULL_SAMPLES="HG00438 HG00621 HG00673 HG00733 HG00735" taskset -c 96-111 nice python3 -I scripts/07-score.py fair/score/fair.score.tsv 16
python3 -I scripts/33-fair-tables.py fair/score/fair.score.tsv fair/steps,/moosefs/guarracino/impg-paper/genotype-human-fair-tux/fair/steps=.tux fair/score/fair
```

- `38-det-test.sh`, `39-det-cost.sh`: graph reproducibility and the cost of `--deterministic`, with the fingerprint `det-gfa_fp.py`.

## Why the FastGA graph path loses haplotypes, and the cost of `--deterministic` (user 2026-12-18)

### FastGA against wfmash

Problem: the impg graph path with FastGA (`graph.fair`) gets 3,083 haplotype QVs > 33, and with wfmash (`graph.wfmash`) it gets 3,108. We wanted to know why FastGA loses 25 QVs.
Example: in SPI1 (chr11_47354860_47378547), the FastGA path calls GRCh38 as one haplotype in all 5 samples (for example HG00438: GRCh38 QV 10.90, HG02080#1 QV 39.32). The wfmash path calls 2 HPRC haplotypes (QVs 39.32 and 33.68).
Settings (impg fa5e9760, `query.log`): with FastGA, impg runs `FastGA -H -f2`, which uses seeds that occur fewer than 2 times per haplotype. sweepga then filters the alignments: `--num-mappings` auto = 1:1 with FastGA, plane sweep overlap 0.95, scaffolds with jump 50 kb and mass 10 kb, minimum length 0. In SPI1 the filter kept 6,468 of 12,521 records. The wfmash run used `--num-mappings 2:2 --min-aln-length 25000 --sparsify wfmash:auto --no-filter`.

Where the 25 QVs go: FastGA has fewer QVs > 33 than wfmash in 33 sample-regions (34 QVs) and more in 9 (9 QVs). 16 of these 34 QVs come from 3 regions where FastGA calls GRCh38 in all 5 samples: SPI1, GDF3 (chr12_7685571_7705950) and RPN1 (chr3_128619528_128681102). Over all 1,623 sample-regions, `graph.fair` calls GRCh38 in 53 and `graph.wfmash` in 29 (`47-variants-compare.py`).

What differs in the alignments: we rebuilt the PAF of the 3 regions with `impg align --format paf` on the `impg query -o fasta` sequences (tux06 cores 0-7, counts by `49-paf-records.py`). The default run gives the same record count as the fair run (SPI1 6,468).

| region | setting | records | reverse-strand records (all < 1 kb) | off-diagonal records (start offset > 2 kb) |
|---|---|---|---|---|
| SPI1 | FastGA default | 6,468 | 308 | 212 |
| SPI1 | FastGA `--no-filter` | 12,521 | 2,251 | 3,932 |
| SPI1 | FastGA `--min-map-length 1k` | 6,160 | 0 | 4 |
| SPI1 | wfmash (fair-run flags) | 3,318 (1 per pair) | 0 | 0 |
| GDF3 | FastGA default | 8,462 | 2,302 | 1,294 |
| GDF3 | FastGA `--min-map-length 1k` | 6,160 | 0 | 0 |
| GDF3 | wfmash | 3,335 (1 per pair) | 0 | 0 |
| RPN1 | FastGA default | 18,509 | 8,861 | 7,586 |
| RPN1 | FastGA `--min-map-length 1k` | 9,648 | 0 | 250 |
| RPN1 | wfmash | 3,381 (1 per pair) | 0 | 0 |

The short reverse-strand and off-diagonal FastGA hits align repeat copies to each other. The 1:1 filter keeps them because they do not overlap the main alignment on the query. The scaffold filter keeps them because the whole region (21 to 62 kb) is within one 50 kb jump.
seqwish then merges those repeat copies into loops. In the FastGA graphs (`51-graph-loops.py`), nodes that some path traverses more than once cover 490 bp (SPI1), 226 bp (GDF3) and 1,320 bp (RPN1). In the wfmash graphs they cover 0, 0 and 7 bp.
HG00438's true haplotypes traverse the loop nodes about 2.2 times per bp (SPI1 1,075 bp x traversals on 490 bp) and GRCh38 about 1.45 times (709). HG00438's read coverage on these nodes is only 0.52 (SPI1), 0.58 (GDF3) and 0.60 (RPN1) of its coverage on nodes that every path traverses once. So the GRCh38 path, which skips part of the loops, matches the read coverage better than the true haplotypes.
GRCh38 lacks 2,043 bp (SPI1), 681 bp (GDF3) and 2,341 bp (RPN1) of sequence that all haplotypes share, and the reads also cover those nodes poorly, in both graphs (`52-graph-coverage.py` on the `43-case-cos.sh` packs).
Rank of HG00438's true pair among 3,081 pairs (`43-case-cos.sh`, COSIGT mask): FastGA graph 139 (SPI1), 25 (GDF3), 178 (RPN1). wfmash graph 18, 1, 1. Without a node mask (`--node-mask none`): FastGA 85, 24, 866. wfmash 3, 1, 2. So COSIGT's mask does not cause the GRCh38 calls.

Variants (one factor each, 32-fair.sh `impgf*`, all 326 regions x 5 samples): impg fa5e9760, tux06 to tux09, cores 24-39,72-87, 4 jobs x 8 threads (`40-fastga-variants.sh`, `42-fastga-wave2.sh`). We scored them with `07-score.py` on tux06 (`48-score-tux.sh`, 16 cores). Its QVs equal lambda01's in 17,930 of 17,930 rows of `tables/fair.score.tsv`. Tables: `tables/fastga.score.tsv`, `tables/fastga_variants.compare.tsv`, `tables/fastga_variants.time.tsv`.

| method | flags added to the FastGA default | QV > 33 of 3,246 | even of 1,618 | odd of 1,628 | same pair as `cosigt.fair` of 1,623 | calls with GRCh38 | QVs > 33 against `graph.wfmash`: sample-regions more, fewer, net |
|---|---|---|---|---|---|---|---|
| graph.fair (lambda01) | none | 3,083 | 1,532 | 1,551 | 1,534 | 53 | 9, 33, -25 |
| graph.fair.tux (tux09) | none | 3,085 | 1,530 | 1,555 | 1,536 | 49 | 10, 32, -23 |
| graph.fastga.nofilter | `--no-filter` | 3,052 | 1,509 | 1,543 | 1,450 | 52 | 11, 59, -56 |
| graph.fastga.n22 | `--num-mappings 2:2` | 3,082 | 1,530 | 1,552 | 1,539 | 47 | 10, 35, -26 |
| graph.fastga.f4 | `--fastga-frequency 4` | 3,072 | 1,528 | 1,544 | 1,517 | 48 | 11, 45, -36 |
| graph.fastga.k101 | `--min-match-len 101` | 3,099 | 1,544 | 1,555 | 1,575 | 36 | 14, 22, -9 |
| graph.fastga.mml5k | `--min-map-length 5k` | 3,077 | 1,533 | 1,544 | 1,541 | 28 | 12, 41, -31 |
| graph.fastga.mml1k | `--min-map-length 1k` | 3,102 | 1,547 | 1,555 | 1,564 | 35 | 10, 15, -6 |
| graph.fastga.mml1k.k101 | `--min-map-length 1k --min-match-len 101` | 3,105 | 1,550 | 1,555 | 1,582 | 31 | 13, 15, -3 |
| graph.wfmash (lambda01) | wfmash, fair-run flags | 3,108 | 1,547 | 1,561 | 1,581 | 29 | |
| cosigt.fair (lambda01) | | 3,112 | 1,550 | 1,562 | 1,623 | 26 | 13, 9, 4 |

`--min-map-length 1k` drops every alignment record shorter than 1 kb before the plane sweep and the scaffolds. That removes the short repeat hits. It fixes SPI1 (5 to 10 QVs > 33) and RPN1 (5 to 10), and it raises the total from 3,083 to 3,102 (3,105 with `--min-match-len 101`). The loop nodes shrink from 490 to 27 bp (SPI1) and from 1,320 to 7 bp (RPN1).
GDF3 stays at 4 QVs > 33 of 10 with every FastGA variant (wfmash 10). Its loops shrink only from 226 to 92 bp. The cause is in the next paragraph.
`--no-filter` and a higher seed frequency add more repeat hits and lose more QVs. `--min-map-length 5k` also drops real alignment pieces between 1 and 5 kb (RPN1 aligned bp 384.3 Mb at 1k against 370.1 Mb at 5k).
The halves move together for `--min-map-length 1k --min-match-len 101` (even 1,532 to 1,550, odd 1,551 to 1,555). We chose the 1 kb value on the 3 case regions only, so this is a lead to check on other data, not a tuned result.
The `-t 8` graphs are not reproducible, so the run-to-run noise of these counts is about 2 QVs: `graph.fair` gives 3,083 on lambda01 and 3,085 on tux09, and `graph.det` gives 3,084.
Time on tux, all steps (`tables/fastga_variants.time.tsv`): FastGA default 3.758 h wall-sum and 12.220 CPU h, `--min-map-length 1k` 3.728 and 12.112, with `--min-match-len 101` 3.492 and 11.375, wfmash 4.525 and 19.737 (peak RSS 2,633 to 2,655 MB for FastGA and 5,121 MB for wfmash). In each variant, 4 jobs reran after a break (below), so they ran next to different neighbours than the rest of that variant's jobs.

FastGA breaks alignments at indels (user question). Inside the FastGA records of the 3 regions (`50-paf-pieces.py`), CIGAR indels are 1 to 39 bp (88,674, 85,656 and 202,340), 40 to 63 bp only in RPN1 (371), and never 64 bp or longer. So an indel of about 64 bp or more ends a FastGA record. This fits FastGA's diagonal band of 2 buckets of 64 and the wave aligner's lag limits (fork bc0d566, `FastGA.c` 52-54, `align.c` 176 and 1763, read by the coordinator).
Between consecutive forward records of one sequence pair we measured |gap on query - gap on target|. The bins 0-40, 40-64 and 64-128 bp hold no breaks. SPI1 has 154 breaks of 1,900 bp, GDF3 154 breaks of 600 bp, RPN1 608 breaks of 100-199 bp, 2,880 of 300-399 bp and 154 of 2,300 bp. In SPI1 and GDF3, all 154 breaks are in the pairs of GRCh38 with the 77 other sequences, in both directions, so they come from the indel between GRCh38 and the haplotypes.
In every break, the 2 pieces overlap. The overlap is 296 bp (SPI1) and 306 bp (GDF3) in every break, and 8 to 188 bp (median 21) in RPN1. The overlapping sequence is aligned twice, so seqwish collapses it into a loop. `--min-map-length` cannot remove these pieces because they are longer than 1 kb, and this is where GDF3's remaining 92 bp of loops come from.
Merging or trimming overlapping pieces could help in such regions. impg fa5e9760 and sweepga expose no option for it: `impg query --help` has no FastGA chaining option, and the scaffold step (`ch:Z:chain_*`, `st:Z:scaffold` tags) groups records but keeps them as separate records. So we ran no variant for it. We did not measure the breaks on all 326 regions.

### pafchainer on FastGA's overlapping pieces (user 2026-12-18)

Question: can waveygang/pafchainer merge the overlapping FastGA pieces, and does that help the graph and the genotypes?
What pafchainer does (main aca02fc, 2026-12-10, MIT license, 1,573 lines of Rust, 0 tests, 1 open issue: #11, build failure with gcc 4.8): it reads a PAF whose records carry wfmash's `ch:Z:ID.LEN.POS` tag, groups records by (chain ID, query, target, strand), and merges each group in POS order. Between 2 consecutive records it erodes 200 bp (or the overlap, if larger) from the record ends, aligns the sequence between the eroded ends end to end with WFA2 (gap-affine 2-piece 5,8,2,24,1, exact, no heuristic), and concatenates the 3 CIGARs into one record. It handles both strands. It does not choose which records to chain: it trusts the tag.
Dependencies: lib_wfa2 05aff63 (the same pin as impg), which builds WFA2-lib 2723004 = smarco/WFA2-lib main f2f535b (2026-12-10, the current head) plus 1 Makefile commit, so the WFA2 code is current. rust-htslib 0.46 (pinned), noodles bgzf, rayon, bincode.

Tests (`60-paf-chain-tags.py`, `61-paf-validate.py`, `62-pafchainer-case.sh`, `64-gfa-loops.py`, `65-breaks-all.sh`; tux06; tables `pafchainer.case.*.tsv`, `pafchainer.breaks.tsv`):
- sweepga writes `ch:Z:chain_N`, one ID for all records of a sequence pair and strand. pafchainer cannot parse it and drops every record without a message: SPI1 6,468 records in, 0 out, exit 0.
- So `60-paf-chain-tags.py` writes the tag: one chain per run of colinear pieces of a (query, target, strand), each piece starting and ending after the previous one on both sequences, overlapping it by at most 1 kb and at most 10 kb away. All other records become chains of 1.
- `61-paf-validate.py` checks every record (CIGAR query and target lengths against the coordinates, every `=` base equal and every `X` base different in the sequences) and counts overlapping breaks (consecutive colinear pieces of one pair that overlap on the query or the target) and the query bp aligned twice.

| region | FastGA records | overlapping breaks | query bp aligned twice | records after pafchainer | breaks after | bad CIGARs after | pafchainer wall s / RSS MB |
|---|---|---|---|---|---|---|---|
| SPI1 | 6,468 | 154 | 22,792 | 6,237 | 0 | 0 | 0.29 / 84 |
| GDF3 | 8,462 | 154 | 23,562 | 8,298 | 0 | 0 | 0.14 / 59 |
| RPN1 | 18,509 | 3,799 | 84,278 | 14,397 | 60 | 0 | 1.35 / 465 |

Example (SPI1, GRCh38 vs HG00438#1): FastGA gives 0-16,525 / 0-16,509 and 16,229-23,687 / 18,208-25,663 (296 bp overlap on the query). pafchainer gives one record 0-23,687 / 0-25,663 with a 1,996 bp deletion, the same deletion as the wfmash record of this pair.

Graphs and genotypes: we built every graph with the same command, `impg graph -a PAF --no-filter` (impg fa5e9760, no `--deterministic`), and genotyped the 5 pilot samples as graph.fair (bwa-mem2, gfainject, `impg project`, `impg genotype cos --top-n 1`), scored by `07-score.py`. `best` keeps only the longest record per ordered sequence pair after pafchainer (one record per pair, as wfmash). `bestraw` does the same on the FastGA PAF without pafchainer.

| PAF | SPI1 QV > 33 of 10 | GDF3 | RPN1 | calls with GRCh38 of 15 | loop bp SPI1 / GDF3 / RPN1 | graph bp SPI1 / GDF3 / RPN1 |
|---|---|---|---|---|---|---|
| FastGA (default) | 5 | 2 | 5 | 15 | 490 / 412 / 1,340 | 25,288 / 20,781 / 62,334 |
| FastGA + pafchainer | 5 | 4 | 5 | 15 | 473 / 112 / 1,372 | 25,150 / 21,189 / 62,511 |
| FastGA + pafchainer + best | 10 | 10 | 10 | 0 | 0 / 141 / 6 | 25,875 / 21,153 / 64,963 |
| FastGA + bestraw | 10 | 10 | 10 | 0 | 0 / 0 / 0 | 33,040 / 24,559 / 106,308 |
| wfmash (`impg align` with the fair-run wfmash flags) | 10 | 10 | 10 | 0 | 0 / 0 / 0 | 25,875 / 21,319 / 64,945 |
| graph.fair, cosigt.fair (fair run) | 5 / 10 | 4 / 10 | 5 / 10 | 15 / 0 | | |

Merging the overlapping pieces alone changes no call: the loops and the GRCh38 calls come from the other FastGA records of a pair (repeat copies aligned off the diagonal, or contained in another record), which pafchainer leaves as separate records. Keeping one record per pair removes them and gives the wfmash result in all 3 regions. Without pafchainer, one record per pair leaves the second piece of each broken alignment unaligned, so the graph has 1.15 to 1.64 times the wfmash graph's bp. With pafchainer the graph bp is within 0.8% of wfmash. One record per pair also drops real second alignments (inversions, duplications), so it is a test here, not a proposal.
In the GDF3 row of this table, the fair-run variant `graph.fastga.mml5k` (`tables/fastga.score.tsv`) has 10 QVs > 33 of 10, not 4.

All 326 regions (`65-breaks-all.sh`, graph.fair sequences, FastGA PAF from `impg align`): 251 of 326 regions have overlapping breaks (232 have 154 or more, 187 have 1,000 or more; median 3,024 per affected region, maximum 55,497). In all: 1,295,223 overlapping breaks and 352,250,788 query bp aligned twice in 4,499,878 records. After pafchainer: 13,836 breaks in 46 regions, 3,499,658 bp aligned twice, 3,029,385 records, 0 bad CIGARs of 3,029,385. The 3 case regions give the same counts as above.

Graph construction in general, yeast12nd chrV (the Fig. 3d input, 21 sequences; impg main 4c9ab4f, the Fig. 3d build; `63-yeast-pafchainer.sh`, octopus01, strict comparison on octopus02; tables `pafchainer.yeast.*.tsv`): `impg align` gives 7,054 FastGA records with 680 overlapping breaks and 29,567 query bp aligned twice. After pafchainer: 975 records, 17 breaks, 106 bp, 0 bad CIGARs (16.6 s wall, 238.6 CPU s, 12.5 GB peak at 16 threads). `impg graph -a` on the FastGA PAF gives a graph byte-identical to Fig. 3d's `impg graph` (md5 443bf87f1866), so the comparison isolates pafchainer. All 21 paths of both graphs spell their sequences (`yeast235/gfa_check.py`).

| graph | nodes | bp | loop nodes | loop bp | extra path bp from loops | gfa2vcf records | strict, shared of PGGB (all) | impg vs minimap2 calls, recall (ti all) | impg vs PGGB, recall (pi all) |
|---|---|---|---|---|---|---|---|---|---|
| FastGA (= Fig. 3d) | 315,887 | 1,329,231 | 5,767 | 24,681 | 75,928 | 64,749 | 0.9474 | 0.9894 (2,324 FN) | 0.9940 (1,394 FN) |
| FastGA + pafchainer | 320,732 | 1,323,728 | 6,533 | 24,615 | 73,824 | 64,699 | 0.9040 | 0.9456 (11,903 FN) | 0.9394 (13,988 FN) |

In yeast, merging the pieces leaves the loops almost unchanged (24,681 to 24,615 bp) and loses variants: recall against the minimap2 calls drops from 0.9894 to 0.9456 at the same precision (0.9968 both), and the strict sites shared with PGGB drop from 108,086 to 103,127. Cause, one example (octopus02 strict outputs, `hap/eval/ti.CR85#0`): the CR85#0 SNV at S288C#0#chrV:485,004 (G to A) is a true positive in Fig. 3d and a false negative with pafchainer.
The PAF does not explain it: all PAFs pass pafcheck (below), and in S288C 475,274-490,300 the S288C-to-CR85 forward records map 14,759 (FastGA) and 14,559 (pafchainer) S288C bases, 14,542 of them to the same CR85 base.
The merged record does: pafchainer joins the CR85 reverse-strand pieces (an inversion relative to S288C) into one record, S288C 387,455-438,078 to CR85 376,119-427,103, and the top-level (LV=0) site of `impg gfa2vcf` that holds 485,004 then starts at 386,589 instead of 410,422 (REF 118,677 bp instead of 94,844 bp).
vcfwave splits the CR85 allele of the 94,844 bp site into 5,673 records where CR85 is not REF, but leaves the CR85 allele of the 118,677 bp site (101,350 bp) as 1 record, so CR85 has 0 small calls in 440,000-500,000 (5,375 in Fig. 3d) and 3,096 of CR85's 3,159 new false negatives lie in this site.
Why vcfwave keeps that allele whole: not checked. The other haplotypes that lose recall (IFO1802#0 0.9945 to 0.8972, ZP591#0 0.9952 to 0.8962): not checked. pafchainer's output order changes between runs (bug 8): the graph comes from the first of 2 runs, whose PAF had the same counts as the second.

Bugs in pafchainer aca02fc (the first 5 seen in these runs, the others from reading the code):
1. `chain_index.rs:211`, `:247`, `:321`, `:361`: `if let Ok(entry) = parse_from_line(...)` drops any record it cannot parse, without a message (sweepga `ch:Z:chain_N` records: 6,468 of 6,468 dropped, exit 0). Fix: return the parse error.
2. `main.rs:441-442`: `query_gap_end - query_gap_start` on u64 without a check; with a contained or out-of-order record in a chain the gap wraps and the merged CIGAR is wrong. With sweepga's grouping (all records of a pair in one chain, ordered by query start) pafchainer exits 0 and writes 77 of 6,159 (SPI1), 10 of 8,288 (GDF3) and 1,549 of 9,192 (RPN1) records whose CIGAR target length differs from the coordinates. Fix: check that the next record ends after the current one on both sequences and that both gaps are not negative, else return an error.
3. `main.rs:652-655`: every rayon task opens its own faidx reader, so with no `.fai` all tasks build it at once; a fetch then fails ("sequence not found"), and rust-htslib 0.46 `faidx/mod.rs:73-80` calls `CStr::from_ptr` on the NULL result: segmentation fault, exit 139. Seen in 128 of 326 regions and in 4 of 4 yeast chrV runs; with the `.fai` built first, 0 of 326 and the yeast run exit 0. Fix: open both FASTA files once before the parallel loop; for any missing name, use a reader that returns an error (rust-htslib 0.47 or noodles-fasta).
4. `main.rs:599`: an existing `PAF.cidx` is reused even when the PAF is newer, so a rewritten PAF is read at stale offsets. Fix: rebuild when the PAF is newer than the index.
5. `main.rs:546-548`: tags other than cg, ch, gi, bi and md are copied from the first piece, so the merged record keeps the first piece's sweepga `dv:f` and `df:i` (SPI1 GRCh38 vs HG00438#1: `df:i:80` on the merged 0-23,687 record). Fix: drop or recompute them.
6. `cigar.rs:137` and `:155` (`erode_cigar_end`), `:234` and `:252` (`erode_cigar_start`): when one of the 2 erosion limits is reached first, an I or D operation inside the eroded part is kept and ends up at the new boundary, where it describes other bases. The CIGAR stays valid but carries a spurious indel. Fix: erode every operation until both limits are reached. Not reproduced.
7. `main.rs:142-147`: exact WFA2 in high-memory mode on gaps up to any size; yeast chrV (7,054 records, gaps up to 10 kb by our tags) used 12.5 GB at 16 threads. Fix: a gap size limit and a memory mode or heuristic for large gaps.
8. `main.rs:647-686`: output order follows thread timing, and every error is an `expect` panic inside the parallel loop. Fix: collect results in chain order and return errors.
9. README lines 43 and 46: erosion default 100 (code 200), `-t` for threads (`-t` is the target FASTA, threads are `--threads` only).

lib_wfa2 05aff63 (`src/affine_wavefront.rs`, read only): `impl Clone` at 226-232 copies the raw aligner pointer, so dropping both copies frees it twice (`Drop` at 243-249). `align(&self)` at 357 lets a caller keep the slice from `cigar()` (374) and align again through a shared reference, which overwrites that slice's memory. Fix: remove `Clone` (or deep-copy), make `align` take `&mut self`. In impg main 32933b8, `git grep` finds no clone of an `AffineWavefronts`: impg keeps thread-local aligners and uses them through `&mut`.

Fixes of bugs 1 to 6 and 9: pafchainer branch `fix/chain-checks` (worktree `~/git/pafchainer-wt-fix`, commits 993d5dd, 0eedae5 and 1a3e682, 1 unit test; waveygang/pafchainer#13, opened by the user on 2026-12-19). With 1a3e682, 77 of 14,397 RPN1 records change their CIGAR (an indel inside the eroded part removed) and SPI1 and GDF3 do not change; all 3 outputs and yeast chrV (975 records) pass pafcheck with 0 errors. With 993d5dd and 0eedae5, on the 3 tagged PAFs its records equal those of aca02fc in columns 1-12 and CIGAR (6,237, 8,298 and 14,397); on sweepga tags it exits 1 with the record named; on sweepga's grouping it exits 101 with "entries not colinear"; `65-breaks-all.sh` used it after the segmentation faults above.

How impg would use it as a library: impg's graph path filters the alignments with sweepga `filter_and_write` (sweepga `align_pipeline.rs:484`, called from impg `src/commands/graph.rs:764`) and then gives the PAF to seqwish. The merge belongs after the filter and before the PAF is written, in sweepga, so that `impg align`, `impg graph` and `impg query -o gfa` all get it: `merge_colinear(records, sequences, params) -> Result<Vec<Record>>`, with the grouping of `60-paf-chain-tags.py` (about 60 lines) inside, sequences from the FASTA readers sweepga already has, no `ch:Z` tag, no file index. From pafchainer this takes `process_chain` (`main.rs:255-562`, about 300 lines) and `cigar.rs` (336 lines), with bugs 2, 5 to 8 fixed. It drops `chain_index.rs` (398 lines), the htslib reader and the SAM writer. lib_wfa2 is already an impg dependency at the same commit.

### Does pafchainer make the graph less problematic? Bridge nodes on yeast chrV (user 2026-12-19)

Setup (`66-yeast-bridges.sh`, octopus07, impg main 32933b8, `--deterministic`, 32 threads for every graph, table `tables/pafchainer.bridges.tsv`): `impg align` on yeast12nd chrV gives the FastGA PAF that `impg graph` filters internally (7,054 records), and `impg graph -a` of it with `--no-filter` gives the fig3-32933b8 graph byte for byte (md5 a17835e2d9e9).
A bridge node is a node whose path steps get S288C positions more than 5 kb apart (`indel-concordance/bridges.py`).
All 21 paths spell their input sequences in all 5 graphs.

| graph | nodes | bp | bridges | bridges spanning > 50 kb | largest bridge span | bridges touching 80,768-251,170 | largest LV=0 site (start) |
|---|---|---|---|---|---|---|---|
| FastGA (= fig3-32933b8) | 242,406 | 1,329,231 | 2,124 | 1,687 | 582,604 | 105 | 170,402 (80,768) |
| FastGA + pafchainer | 242,212 | 1,324,731 | 2,490 | 1,762 | 582,845 | 160 | 169,694 (80,822) |
| FastGA, longest record per pair | 121,279 | 3,003,483 | 119 | 50 | 127,330 | 51 | 159,617 (351,961) |
| FastGA + pafchainer, longest record per pair | 228,282 | 1,436,475 | 211 | 0 | 48,115 | 0 | 88,764 (386,530) |
| wfmash (`impg graph --aligner wfmash`) | 195,763 | 1,547,595 | 106 | 0 | 20,933 | 0 | 21,579 (434,846) |

pafchainer alone does not make the graph less problematic (2,124 to 2,490 bridges, the 170 kb site stays).
The bridges come from the records pafchainer leaves alone (repeat hits), not from the overlapping pieces.
Keeping one record per pair after pafchainer removes the bridges over 50 kb (1,687 to 0) and shrinks the largest site from 170,402 to 88,764 bp, but it also drops every real second alignment.
impg 32933b8 wrote the FastGA + pafchainer + longest graph with a path step `>33761 >33761` (IFO1802#0) and no L line for it, so `impg gfa2vcf` stops with "no 0M link"; `68-gfa-missing-links.py` adds the missing link before gfa2vcf (1 link in this graph, 0 in the others).
wfmash on octopus07 needs libgsl.so.23, libgslcblas.so.0, libhts.so.3 and libjemalloc.so.2, copied from octopus01 to `octopus07:/tmp/impg-paper/wfmash-libs`.
Strict comparisons with PGGB for these graphs: not done. The user stopped the run on 2026-12-19 after 4.5 h in vcfwave (215 GB). The FastGA graph has the fig3-32933b8 one, whose vcfwave step took 11.6 h.

### pafchainer followed by wfmash-like length and identity filters (user 2026-12-19)

Question: after pafchainer the main alignment of a pair is long and repeat hits stay short, so does a length or identity filter remove the repeats without losing homology or inversions?
Setup (`70-chained-filters.sh`, octopus07, 32 threads, `--deterministic`, tables `tables/pafchainer.filters*.tsv`): filters on the pafchainer PAF of the section above, by query aligned length (5 kb, 15 kb), by identity (PAF column 10 over column 11, 0.85, 0.90) and the 4 combinations.
Each PAF becomes 2 graphs with `impg graph -a PAF --no-filter`: impg main 32933b8, and the inversion-keeping prototype impg-invfull-b983f53 (its sweepga flank rescue does not run with `-a`).
"Chromosome-end bridges" join S288C positions within 30 kb of both ends (min <= 30,000, max >= 553,092).
"Inversions kept" counts SyRI INV calls (70) whose shared bp are mostly in opposite orientation in the prototype graph (`indel-concordance/invgraph.py`); impg main keeps 0 of 70 in every setting.
"bp aligned to S288C" is the CR85#0 bp covered by a record with S288C (`71-paf-vs-ref.py`); CR85#0, IFO1802#0 and ZP591#0 are the divergent clade (about 80% identity to S288C).

| PAF | records | bridges (main) | in 80,768-251,170 | chromosome ends | largest LV=0 site (main) | inversions kept of 70 (prototype) | CR85#0 bp aligned to S288C |
|---|---|---|---|---|---|---|---|
| FastGA | 7,054 | 2,124 | 105 | 469 | 170,402 | 66 | 459,731 |
| pafchainer | 975 | 2,490 | 160 | 411 | 169,694 | 68 | 523,657 |
| length >= 5 kb | 624 | 1,990 | 103 | 0 | 566,052 | 60 | 519,839 |
| length >= 15 kb | 433 | 316 | 0 | 0 | 559,472 | 27 | 519,839 |
| identity >= 0.85 | 401 | 1,969 | 1 | 66 | 61,553 | 29 | 0 |
| identity >= 0.90 | 254 | 5,835 | 1 | 33 | 582,885 | 25 | 0 |
| length >= 5 kb, identity >= 0.85 | 205 | 1,563 | 0 | 0 | 148,168 | 23 | 0 |
| length >= 5 kb, identity >= 0.90 | 161 | 1,113 | 0 | 0 | 148,280 | 19 | 0 |
| length >= 15 kb, identity >= 0.85 | 165 | 1 | 0 | 0 | 21,579 | 0 | 0 |
| length >= 15 kb, identity >= 0.90 | 130 | 1 | 0 | 0 | 20,943 | 0 | 0 |

An identity filter of 0.85 removes every alignment of CBS432#0, YPS138#0, CR85#0, IFO1802#0 and ZP591#0 to S288C (CR85#0 459,731 bp with FastGA, 0 bp), so the low bridge counts of the identity settings come from cutting the divergent sequences out of the S288C graph, as the measured identities predicted (bridge records median 0.918, chain pieces 0.806).
A length filter keeps the homology (CR85#0 519,839 bp aligned to S288C at 5 kb and 15 kb, 523,657 bp without filter) and removes the chromosome-end bridges (411 to 0 at 5 kb), but at 15 kb it loses inversions (27 of 70 kept, 68 without filter) and both length settings give an LV=0 site of about 560 kb (566,052 bp at 5 kb), which we did not investigate.
No setting removes the bridges and keeps both homology and inversions. The 2 settings that look like wfmash (15 kb plus identity, 1 bridge, largest site 21,579 bp) keep 0 inversions and no S288C alignment of the divergent clade.
Per-sequence bp covered by no record: `tables/pafchainer.filters.unaligned.tsv`. With length >= 15 kb and identity >= 0.85, CIH#1 has 12,991 bp unaligned and pafchainer alone leaves 2 bp.

### Is pafchainer buggy, and does merging only overlaps and short indels help? (user 2026-12-19)

Question: the user expected that merging pieces that overlap or are split by a short indel would help, so is the loss a pafchainer bug or a consequence of which pieces we asked it to merge?

What the merge rule of `66-yeast-bridges.sh` asked pafchainer to do (`60-paf-chain-tags.py` 1000 10000: same strand, colinear, overlap at most 1 kb, gap at most 10 kb on each sequence, no limit on the difference of the 2 gaps), in the CR85#0 inversion example:
- The rule put 10 S288C-to-CR85 reverse-strand FastGA pieces into one chain, S288C 387,455-438,078. All 10 are on the reverse strand, so the merged record does not cross into forward-strand flanks. It extends past the SyRI inversion (S288C 397,453-432,920) because FastGA's own reverse pieces do (387,455-396,568 at identity 0.705-0.768, and 432,309-438,078 at 0.824-0.835).
- The S288C gaps it closed are 317, 604, 2,860, 373, 215, 709 and 2,664 bp, plus 2 overlaps.
- Inside the pieces, the merged CIGAR equals the FastGA CIGAR. For example, S288C 387,655-395,178 has 5,970 =, 1,320 X, 233 I and 236 D in both.
- Inside the closed gaps (with the 200 bp eroded on each side), the identity is 0.422, 0.601, 0.447, 0.156 and 0.062, against 0.769-0.800 in the pieces. The S288C window 434,657-437,721 holds 378 = and 5,700 bp of I plus D.

All 5,643 closed gaps of the yeast chrV chain run (`73-gap-identity.py`, table `tables/pafchainer.gaps.tsv`):
- Median identity of the WFA2 alignment inside the gap is 0.039 when the 2 gaps differ by at most 250 bp (3,807 gaps), 0.019 at 251-2,000 bp (1,506) and 0.003 above 2,000 bp (330).
- WFA2 with 5,8,2,24,1 costs 1.25 per column at 75% identity and about 2 per base for an insertion plus a deletion. So an alignment made almost only of I and D means the 2 gap sequences are below about 60% identity.
- `74-gap-kmers.py`: 5,219 of 5,312 gaps (both sides at least 11 bp) share less than 20% of their 11-mers in either orientation. The median share is 0.001, while 80% identity would give about 0.086 (0.8^11). Only 68 gaps reach 0.086.
- So FastGA breaks where the sequence between 2 pieces does not align, not at a short indel inside an alignable region. pafchainer can only fill these gaps with I plus D pairs and short off-diagonal matches.
- Example, ABA#0 to S288C at ABA 440,651-440,921 (270 bp gap against 269 bp): 1 shared 8-mer forward, 19 of 260 11-mers shared in reverse complement (a short inverted segment). pafchainer wrote `337D 93= 337I`, that is a 93 bp exact match at a 337 bp shift.
- Matches of this kind inside large gaps sit where new bridges appear. One merged S288C-to-CBS432#0 record closes S288C 449,709-455,496 (6,187 bp against 9,127 bp: 526 =, 13,065 bp of I plus D) and S288C 498,450-504,693 (114 =, 6,225 bp of I plus D). 88 new bridge nodes join S288C 451,517 and 499,274, one position in each of these 2 gaps.
- 272 of the 2,490 bridge nodes of the chained graph are at positions with no bridge in the FastGA graph (2 kb bins). The largest clusters are 102 nodes joining about 10-20 kb and 570-580 kb (subtelomeric), 88 joining 450-460 and 490-500 kb, and 22 inside 490-500 kb.

The user's rule, merging only overlaps and short indels (`72-merge-short.sh`, octopus07, 32 threads, `--deterministic`, table `tables/pafchainer.merge-short.tsv`): G is the maximum gap on each sequence (0 means overlapping or adjacent only), I is the maximum difference of the 2 gaps, same strand only, then pafchainer 1a3e682. "none" is the FastGA PAF, G10k is the rule above. Bridges, loop bp and the largest site are from impg main 32933b8. Inversions are from the prototype impg-invfull-b983f53, which keeps 0 of 70 in impg main.

| setting | records | overlapping breaks | loop bp | bridges | in 80,768-251,170 | chromosome ends | largest LV=0 site | inversions kept of 70 |
|---|---|---|---|---|---|---|---|---|
| none (FastGA) | 7,054 | 680 | 24,681 | 2,124 | 105 | 469 | 170,402 | 66 |
| G10k (no I limit) | 975 | 17 | 24,018 | 2,490 | 160 | 411 | 169,694 | 68 |
| G0, I 100 | 6,888 | 514 | 25,071 | 2,295 | 98 | 400 | 169,748 | 66 |
| G0, I 250 | 6,878 | 504 | 24,712 | 2,258 | 138 | 381 | 170,345 | 66 |
| G500, I 100 | 4,528 | 416 | 24,946 | 2,377 | 132 | 458 | 169,748 | 66 |
| G500, I 250 | 4,211 | 394 | 24,663 | 2,239 | 132 | 133 | 169,748 | 66 |
| G2k, I 100 | 3,848 | 407 | 24,780 | 2,480 | 130 | 289 | 169,763 | 66 |
| G2k, I 250 | 3,200 | 382 | 24,927 | 2,200 | 132 | 349 | 169,748 | 66 |

All 21 paths spell their sequences in every graph, and every PAF passes pafcheck.
No setting gives fewer bridges than FastGA (2,124 against 2,200 to 2,480). The largest LV=0 site stays at 169,694 to 170,402 bp, and loop bp stay at 24,018 to 25,071.
Genotyping with G500, I 250 on the 3 case regions (`62-pafchainer-case.sh` with `TAGARGS='1000 500 250'`, tux06, scored by `07-score.py`, `tables/pafchainer.case.score.short.tsv`): haplotypes with QV > 33 are SPI1 5 of 10, GDF3 4 of 10 and RPN1 5 of 10, and GRCh38 is called 15 times. That equals the 10 kb chain rule (5, 4, 5, 15), against FastGA 5, 2, 5, 15 and wfmash 10, 10, 10, 0.

Verdict. pafchainer has code bugs, all in input checking and error handling, and all fixed in waveygang/pafchainer#13:
- `chain_index.rs:211`, `:247`, `:321`, `:361` drop unparsable records silently.
- `main.rs:441-442` subtracts u64 gaps without a check, which gives wrong CIGARs on non-colinear chains.
- `main.rs:652-655` races on the `.fai` build, which ends in a segmentation fault.
- `main.rs:599` reuses a stale `.cidx` index.
- `main.rs:546-548` copies stale `dv`/`df` tags.
- `cigar.rs:137`, `:155`, `:234`, `:252` keep an indel inside the eroded part.

None of these bugs changes the yeast results. On the tagged PAFs the fixed build writes the same records, except 77 of 14,397 RPN1 CIGARs (the erosion fix).
The merging itself does what it should: the FastGA pieces are kept base for base, and the gaps are aligned end to end with WFA2.
The losses come from what we asked it to merge. FastGA's gaps are not alignable (median identity 0.039 even when both gaps are at most 500 bp and differ by at most 250 bp), so a merge adds no homology. It only adds I plus D pairs, a few spurious short matches that make bridges, and, for the CR85#0 inversion, one record that changes the variant site structure.
Merging overlaps alone (G0) does not help either. It removes 166 or 176 of 680 overlapping breaks, and the graph moves from 2,124 to 2,295 or 2,258 bridges and from 24,681 to 25,071 or 24,712 loop bp.

### Every PAF checked with pafcheck (user 2026-12-19)

pafcheck (guix pafcheck-github-0.1.0-6aad6af) against the sequences, `67-pafcheck-human.sh` and the checks inside `66-yeast-bridges.sh` and `70-chained-filters.sh`, table `tables/pafchainer.pafcheck.tsv`: 699 PAFs, 0 rejected.
These are 18 case-region PAFs (3 regions times FastGA, wfmash, tagged, pafchainer, longest, longest without pafchainer), 652 PAFs of the 326 regions (FastGA and pafchainer), 3 yeast PAFs of impg 4c9ab4f, 5 yeast PAFs of impg 32933b8, 10 filtered yeast PAFs, 8 yeast PAFs of the short-merge grid and 3 case-region PAFs of G500, I 250.
So no table above was built from a PAF that pafcheck rejects.

### Cost of `--deterministic` (`41-det-cost-all.sh`, `44-det-cost-summary.py`)

Problem: in the fair run, `graph.det` (6.004 h wall-sum) looked cheaper than `graph.fair` (6.513 h).
Measurement: tux05 alone, local `/scratch`, impg fa5e9760 (md5 06473b08), cores 24-39,72-87, 4 jobs x 8 threads, the fair-run `impg query -o gfa` for all 326 regions. Each region ran 4 times in a row (plain, `--deterministic`, plain, `--deterministic`), so both modes had the same neighbours. tux05 runs Debian 11 without GNU time, so a wait4 timer gives the same 4 numbers. 1,304 of 1,304 runs exited 0 (2026-12-18 16:00 to 18:03 CET).

| mode | runs | wall-sum h | CPU h | max peak RSS MB |
|---|---|---|---|---|
| plain `-t 8` | 652 | 3.903 | 19.453 | 2,633.1 |
| `--deterministic` `-t 8` | 652 | 4.230 | 22.370 | 2,701.3 |

So `--deterministic` costs 8.4% more wall-sum and 15.0% more CPU time for `query` alone. Per region, the ratio det / plain (mean of the 2 runs of each mode) is: wall min 0.819, 10th percentile 0.953, median 1.034, 90th percentile 1.143, max 1.375 (62 regions above 1.10). CPU: median 1.077, 90th percentile 1.221 (122 regions above 1.10). The noise floor is plain.2 / plain.1 wall: median 1.000, 10th to 90th percentile 0.912 to 1.090 (`tables/det_cost_all.ratios.tsv`).
Graphs: the 2 `--deterministic` runs gave identical graphs in 326 of 326 regions. The 2 plain runs gave identical graphs in only 64 of 326 regions (`tables/det_cost_all.fingerprint.tsv`).

Why the fair run showed the opposite (lambda01 job logs and steps tables): `graph.fair` and `graph.det` ran at different times next to different jobs, so steps that `--deterministic` does not touch also changed speed.
- 170 regions ran in `graph.fair`'s first run (02:27 to 03:32 -07:00, next to COSIGT on 112-127 and 80-95 and impg on 64-79), and `graph.det` ran them without other fair-run jobs (after 05:58 -07:00). Det/fair ratios: `query` wall 0.841, bwa-mem2 wall 0.822, `project` wall 0.792. bwa-mem2 and `project` do not depend on `--deterministic`, so the host was about 18 to 21% faster for `graph.det`, which hid the cost of `--deterministic`.
- 131 regions were `graph.fair` reruns (05:08 to 05:33 -07:00, next to the COSIGT rerun) against `graph.det` alone. Ratios: `query` 0.982, bwa-mem2 0.997.
- The 25 largest regions ran in both tools next to other runners (`graph.det` before 05:58 -07:00). Ratios: bwa-mem2 0.993, so the host load was comparable, and `query` 1.106 wall and 1.128 CPU, so `--deterministic` cost about 11% here.
Over all 326 regions, `query` took 9,601 s against 10,193 s wall-sum (0.942), and bwa-mem2 took 9,161 s against 10,096 s (0.907). So 6.004 against 6.513 h reflects host load, not `--deterministic`.

### Run notes

- We overwrote `32-fair.sh` in place on tux06-09 while the first variant wave was running (16:06 CET). The 4 jobs running on each node then stopped with "syntax error near unexpected token" after they had written their calls. The runner re-read the changed file, and that emptied its failed-jobs list. `46-rerun-broken.sh` moved the 4 jobs of each variant to `fair/broken/TOOL/` and reran them with the same layout. Since then we replace scripts on running nodes only by rename.
- We started the scoring on lambda01 cores 96-111 (17:08 CET) and stopped it after about 30 s, because erikg's jobs were using those cores (load 250). We scored on tux06 instead. Its logs on lambda01 are `fair/score/*.lambda01-stopped.log`.
- Scripts: `40-fastga-variants.sh`, `42-fastga-wave2.sh`, `46-rerun-broken.sh` (variant runs), `43-case-cos.sh` (case regions), `45-variants-score.sh` (copy and link), `48-score-tux.sh` (scoring on tux06, `07-score.py` reads `SCORE_W` and `FAIR_EXTRA`), `47-variants-compare.py`, `41-det-cost-all.sh`, `44-det-cost-summary.py`, `49-paf-records.py` to `52-graph-coverage.py` (case regions). Outputs: `lambda01:/moosefs/guarracino/impg-paper/genotype-human-fair-tux/fair/` (variants), `tux05:/scratch/guarracino/tmp/impg-paper/fair-tux/fair/detcost/`, `tux06:/scratch/guarracino/tmp/impg-paper/fga-case/` (case PAFs and rescoring).

## Holdout of the FastGA filter (user 2026-12-18)

Question: the FastGA graph path gained 22 QVs > 33 on the pilot with `--min-map-length 1k --min-match-len 101` (3,083 to 3,105), but we chose 1 kb on 3 pilot regions. Does the gain hold on samples we never looked at?
Samples, fixed before any run: positions 6 to 15 of `resources/1000G.hprcy1.txt` (HG00741, HG01071, HG01106, HG01109, HG01175, HG01243, HG01258, HG01358, HG01361, HG01891), plus the 5 pilot samples rerun with the same build. Regions: the 326 CMRG regions. Scoring: `07-score.py` (QV > 33, even and odd halves, same pair as `cosigt.fair`).
impg: pangenome/impg main 32933b8 (2026-12-18, #454), every `impg query` with `--deterministic` (at 32933b8 the deterministic sort is already the default and the flag is a no-op).
Reads (shared, not timed against each other): CRAM, md5 against the 1000 Genomes index, subset realignment (`03-reads.sh`), then `impg recruit` (`53-holdout-reads.sh`). With 32933b8, `impg recruit` on HG00438 gives COSIGT's mapped reads in the same order and COSIGT's unmapped reads as the same set in 326 of 326 regions (4,648,580 and 4,007 reads). 8 of 10 EBI downloads (aria2c, 4 connections) had the right size and a wrong md5, so we downloaded those 8 from the 1000 Genomes AWS mirror (`58-holdout-aws-cram.sh`), and all 10 then matched the index md5.
Layout (`54-holdout-run.sh`): one tool per tux node, 2 runners per node (cores 24-39,72-87 and 0-15,48-63, one per socket), 4 jobs x 8 threads per runner, local `/scratch`. COSIGT on tux06, FastGA default on tux07, `--min-map-length 1k` on tux08, `--min-map-length 1k --min-match-len 101` on tux09 (tux06 to tux09: AMD EPYC 9274F, Debian 12, kernel 6.1, GNU time), wfmash on tux05 (the same CPU, Debian 11, kernel 5.10, a wait4 timer with the same 4 numbers). COSIGT runs its 4b345e6 containers unpacked to sandboxes under Singularity 2.6 and calls the container's avx2 bwa-mem2 binary, the same file as the impg path's (md5 5c683083), because the launcher picks avx512bw on these CPUs and stops. COSIGT's filtered BEDPE and region FASTA equal those of the pilot run in 326 of 326 regions, and on chr22_50059391_50085426 its calls equal `cosigt.fair` in 5 of 5 pilot samples.

| method | holdout: QV > 33 of 6,484 | even / odd | same pair as cosigt.fair of 3,242 | GRCh38 calls | wall-sum h | CPU h | peak RSS MB | pilot rerun: QV > 33 of 3,246 | pilot 2026-12-18 (fa5e9760, not deterministic) |
|---|---|---|---|---|---|---|---|---|---|
| COSIGT published calls | 6,076 | 3,040 / 3,036 | 3,190 | 42 | | | | 3,113 | 3,113 |
| cosigt.fair | 6,078 | 3,040 / 3,038 | 3,242 | 44 | 13.542 | 42.435 | 2,976.7 | 3,106 | 3,112 |
| impg FastGA default | 6,020 | 3,005 / 3,015 | 3,059 | 92 | 7.562 | 20.051 | 2,633.0 | 3,084 | 3,083 (graph.det 3,084) |
| impg FastGA `--min-map-length 1k` | 6,054 | 3,030 / 3,024 | 3,119 | 69 | 7.076 | 19.240 | 2,633.1 | 3,099 | 3,102 |
| impg FastGA 1k + `--min-match-len 101` | 6,056 | 3,035 / 3,021 | 3,142 | 65 | 6.220 | 17.183 | 2,633.0 | 3,100 | 3,105 |
| impg wfmash | 6,062 | 3,023 / 3,039 | 3,146 | 61 | 6.672 (tux05) | 25.864 | 5,088.9 | 3,106 | 3,108 |

Times: index + per-region steps + per-sample steps of the 10 holdout samples, GNU time summed over steps (`tables/holdout.time.tsv`, which also has the pilot samples' per-sample steps). Each tool had its own node, so the tools did not share cores or memory with each other.
Gain of `--min-map-length 1k --min-match-len 101` over the FastGA default: holdout 6,056 against 6,020 (+36 of 6,484 QVs), pilot rerun 3,100 against 3,084 (+16). Over sample-regions, it has more QVs > 33 in 55 and fewer in 19 (two-sided sign test p = 3.4e-5), and more QVs > 33 in 9 of 10 holdout samples (HG01361 586 against 587). Both halves gain (even 3,005 to 3,035, odd 3,015 to 3,021). `--min-map-length 1k` alone: 6,054 (+34, 45 sample-regions more, 11 fewer).
So the gain holds on samples never looked at. The filter closes 36 of the 58 QVs between the FastGA default and `cosigt.fair` (6,078). wfmash (6,062) stays 6 QVs ahead of the best FastGA variant, and GRCh38 calls drop from 92 to 65 (wfmash 61, COSIGT 44).
With `--deterministic` the pilot gain is 16, not 22 (3,084 to 3,100 against 3,083 to 3,105 with the non-deterministic graphs of fa5e9760). `cosigt.fair` on the pilot gives 3,106 here and 3,112 on lambda01, which is COSIGT's own run-to-run change (PGGB at -t 8).
Tables: `tables/holdout.score.tsv` (every call, 07-score.py), `tables/holdout.accuracy.tsv`, `tables/holdout.by_sample.tsv`, `tables/holdout.time.tsv`, `tables/holdout.reads_recruit.tsv`. Scripts: `53-holdout-reads.sh`, `58-holdout-aws-cram.sh` (reads, lambda01), `55-holdout-setup.sh` (inputs), `54-holdout-run.sh` (runs), `56-holdout-score.sh` (collect and score on tux06), `57-holdout-tables.py`. Outputs: `lambda01:/moosefs/guarracino/impg-paper/genotype-human-holdout/` (calls, logs, steps), graphs on `tuxNN:/scratch/guarracino/tmp/impg-paper/holdout/run/`.

## SIFT's IDF node weight in `impg genotype cos` (user 2026-12-19)

Problem: the cosine of `impg genotype cos` weights every graph node the same, so a node that all 78 candidate paths carry counts as much as a node that only 2 carry, although only the second tells haplotypes apart.
Example: in SPI1 (chr11_47354860_47378547) the FastGA graph path calls GRCh38 as one haplotype in all 5 pilot samples (for example HG00438: GRCh38 QV 10.90, HG02080#1 QV 39.32, 5 of 10 QVs > 33 over the 5 samples). With `sqrt-idf` (below) it calls 2 HPRC haplotypes (HG00438: QVs 47.10 and 39.32, 10 of 10).
Idea: SIFT (Ferro et al., bioRxiv 10.64898/2026.11.09.765394, EddieFerro/SIFT `scripts/select_panels.py`, `score_region`) ranks haplotypes by the query bases they cover, each base weighted w = ln(H / |T_m|), H haplotypes, T_m the haplotypes that share the match (w = 0 when all share it).
impg (branch proto/genotype-idf = main 831df81 + commit ae9f8d6 in `/home/guarracino/git/impg`, not pushed): `impg genotype cos --node-weight none|idf|sqrt-idf`, default none. After the node mask, we count for each node the candidate paths that carry it (n) and set w = ln(H / n), H = candidate paths. `idf` multiplies the sample value and every candidate value of the node by w, so the dot product weights the node w². `sqrt-idf` multiplies them by √w, so the dot product weights the node w, as SIFT's per-base score.
Runs (`75-idf-run.sh`): the holdout graphs (impg 32933b8, `--deterministic`, 326 regions), FastGA default on tux07 and wfmash copied from tux05 to tux09 (tux05 ran another job), the 5 pilot and 10 holdout samples. The holdout had deleted its packs, so we reran bwa-mem2, gfainject and `impg project` with the holdout commands, and then `impg genotype cos` once per variant on the same pack: none, idf, sqrt-idf, and idf with `--node-mask none`. Layout as the holdout: 2 runners per node, 4 jobs x 8 threads. Baseline check: the none calls equal the holdout calls row for row in 4,890 of 4,890 sample-regions for FastGA and 4,890 of 4,890 for wfmash.
Scoring (`76-idf-score.sh`, `07-score.py` on tux06): first the pilot only. We chose `sqrt-idf` on the pilot (22:14 CET), then scored the holdout once. Tables (`77-idf-tables.py`): `tables/idf.accuracy.tsv`, `tables/idf.regions.tsv` (regions where the QV > 33 count differs from the same aligner's baseline), `tables/idf.time.tsv`, scores `tables/idf.pilot.score.tsv` and `tables/idf.holdout.score.tsv` (IDF methods only; baselines from `tables/holdout.score.tsv`), steps `tables/idf.steps.tsv`.

Attempts (tuned on the pilot only, QV > 33 of 3,246; holdout of 6,484 scored after the choice):

| attempt | FastGA pilot | wfmash pilot | kept | FastGA holdout | wfmash holdout |
|---|---|---|---|---|---|
| none (baseline) | 3,084 | 3,106 | | 6,020 | 6,062 |
| idf | 3,105 | 3,108 | no (wfmash +2) | 6,082 | 6,111 |
| sqrt-idf | 3,110 | 3,118 | yes | 6,085 | 6,113 |
| idf, `--node-mask none` | 2,985 | 2,988 | no | 5,992 | 6,005 |
| SYNG path, none (impg 50e977a `genotype-infer`, 2026-12-20; FastGA columns hold the SYNG numbers) | 2,664 | | | 5,357 | |
| SYNG path, sqrt-idf on syncmer nodes (proto/syng-idf d7996ae, 2026-12-20) | 3,049 | | yes (pilot +385) | 6,117 | |

| method | pilot QV > 33 of 3,246 | holdout QV > 33 of 6,484 | holdout even / odd | holdout same pair as cosigt.fair of 3,242 | holdout GRCh38 calls | holdout sample-regions more / fewer QVs > 33 than baseline |
|---|---|---|---|---|---|---|
| COSIGT published calls | 3,113 | 6,076 | 3,040 / 3,036 | 3,190 | 42 | |
| cosigt.fair | 3,106 | 6,078 | 3,040 / 3,038 | 3,242 | 44 | |
| impg FastGA | 3,084 | 6,020 | 3,005 / 3,015 | 3,059 | 92 | |
| impg FastGA + sqrt-idf | 3,110 | 6,085 | 3,047 / 3,038 | 2,995 | 23 | 80 / 18 |
| impg wfmash | 3,106 | 6,062 | 3,023 / 3,039 | 3,146 | 61 | |
| impg wfmash + sqrt-idf | 3,118 | 6,113 | 3,059 / 3,054 | 3,023 | 21 | 65 / 17 |

On the holdout, `sqrt-idf` adds 65 QVs > 33 with FastGA (6,020 to 6,085, two-sided sign test over sample-regions p = 1.7e-10) and 51 with wfmash (6,062 to 6,113, p = 9.0e-8). Both halves gain, and every one of the 10 holdout samples gains with both aligners. FastGA + sqrt-idf (6,085) and wfmash + sqrt-idf (6,113) pass cosigt.fair (6,078) on the holdout; per sample, wfmash + sqrt-idf has more QVs > 33 than cosigt.fair in 9 of 10 samples and FastGA + sqrt-idf in 5 (fewer in 3). Calls with a GRCh38 haplotype drop from 92 to 23 (FastGA) and 61 to 21 (wfmash), against 44 for cosigt.fair.
Per region (holdout): FastGA + sqrt-idf has more QVs > 33 than the baseline in 23 regions and fewer in 15, wfmash + sqrt-idf 24 and 14. Pilot: 16 and 14, 17 and 15.
Without the COSIGT mask, idf loses 90 (FastGA, 6,082 to 5,992) and 106 (wfmash, 6,111 to 6,005) holdout QVs, and it is 28 and 57 below the baseline without a weight: the IDF weight does not replace the mask.
Time (`tables/idf.time.tsv`, 4,890 calls per aligner, same node and threads for every variant): `cos` none 0.1284 h wall-sum and 0.2926 CPU h, sqrt-idf 0.1285 h and 0.2919 CPU h (FastGA, tux07); wfmash (tux09) 0.1201 and 0.1202 h. Peak RSS 256.0 and 254.0 MB (FastGA). The shared steps per aligner: bwa-mem2 + gfainject 4.28 h, `impg project` 0.92 h wall-sum.
Same pair as cosigt.fair drops (FastGA 3,059 to 2,995, wfmash 3,146 to 3,023) while QVs > 33 rise. The next two sections explain why.
Not done: the SYNG path (`impg map` packs, integer syncmer counts in `rank_cosigt`) has no `--node-weight`. Prototype on 2026-12-20: section on the impg #461 rerun.
Outputs: `lambda01:/moosefs/guarracino/impg-paper/genotype-human-idf/` (binary, calls, logs, steps, scores), packs on `tux07:/scratch/guarracino/tmp/impg-paper/holdout/idf/impgd/` and `tux09:/scratch/guarracino/tmp/impg-paper/holdout/idf/impgw/`. Regions list for the halves: `tux06:/scratch/guarracino/tmp/impg-paper/score-tux/W/cosigt-mode/regions.txt`.

## impg PR #461: `--node-weight sqrt-idf` as the default (user 2026-12-20)

PR: pangenome/impg#461, branch `genotype-node-weight`, head 4e907df (main 831df81 + 2 commits): `impg genotype cos --node-weight none|sqrt-idf`, default `sqrt-idf` (`idf` of the prototype dropped). cargo test on lambda01 (cores 64-95): 60 suites, 1,051 passed, 0 failed. CI green on ubuntu-latest, ubuntu-24.04-arm and macos-latest.
Check that the PR is what we measured (`80-idf-pr-check.sh holdout`, PR binary md5 19927bee, no `--node-weight` flag): on the packs of `75-idf-run.sh`, the default call rows equal the prototype's `sqrt-idf` call rows in 4,890 of 4,890 sample-regions (FastGA, tux07) and 4,890 of 4,890 (wfmash, tux09). So `tables/idf.accuracy.tsv` holds the scores of the PR default.
COSIGT's own graphs (`80-idf-pr-check.sh cosigtgraph`, tux09): COSIGT's PGGB graphs and gafpack coverage of the 5 pilot samples, as `21-cosigt-mode.sh` gafpack. With `--node-weight none`, impg calls COSIGT's pair in 1,630 of 1,630 sample-regions, as before. With the new default it calls COSIGT's pair in 1,512 of 1,630. Scored with `07-score.py` (`80-idf-pr-check.sh score`, tux06): QVs > 33 of 3,246, none 3,106 (COSIGT's own calls of that run, `cosigt.ours`, 3,106), sqrt-idf 3,119, GRCh38 calls 26 and 14, sqrt-idf has more QVs > 33 than none in 29 sample-regions and fewer in 16. Tables: `tables/idf.pr_check.tsv`, `tables/idf.cosigtgraph.score.tsv`.

Paper numbers that depend on `impg genotype cos` calls (drafts/bioinformatics-2027-01, grep of sections and fig sources): only results paragraph of Fig. 4. Fig. 4a and 4b are yeast SYNG calls of `impg genotype-infer`, which does not read `--node-weight` (only `genotype cos` builds `GraphCosigtConfig`). Fig. 4c is a placeholder.
- "on COSIGT's own region graphs we obtained the same haplotype pair with both tools in 1,630 of 1,630 sample-regions": true only with `--node-weight none`. Default: 1,512 of 1,630.
- "3,112 with impg on region graphs built from wfmash alignments and a minimum match length of 101 bp" (`graph.wfmash.k101`, fair run): no rerun possible, `32-fair.sh` deleted the packs. Closest rerun on the same 5 samples (holdout graphs of impg 32933b8, wfmash without `--min-match-len 101`, tux): 3,106 none, 3,118 sqrt-idf, `cosigt.fair` of that run 3,106. Holdout 10 samples: 6,062 and 6,113, `cosigt.fair` 6,078.
- "8.9 h against 17.6 h": `cos` is 301.8 s of the 8.872 h of `graph.wfmash` (`tables/fair.time.tsv`) and sqrt-idf changes its time by under 1% (0.1201 and 0.1202 h for 4,890 calls, tux09), so 8.9 h stands.
- src comment: `graph.wfmash` 3,108 and FastGA 3,083 (fair run) have no packs either. Pilot reruns: FastGA 3,084 to 3,110, wfmash 3,106 to 3,118.

## Why sqrt-idf picks the cosigt.fair pair less often

Problem: on the holdout, impg + sqrt-idf calls the cosigt.fair pair in fewer sample-regions than impg without weight (wfmash 3,146 to 3,023 of 3,242, FastGA 3,059 to 2,995) while it gains QVs > 33.
Example: SPRN (chr10_133402347_133439193), HG00741, wfmash. COSIGT and impg none call the two true haplotypes HG00741#1 and HG00741#2 (QVs 48.59 and 48.62). sqrt-idf keeps HG00741#2 and calls HG00438#2 instead of HG00741#1 (QV 42.57, still > 33). Under sqrt-idf the COSIGT pair ranks 6th, 0.40% below the top cosine.
Method (`78-same-pair-list.py`, `78-same-pair-rank.sh`, `79-same-pair-tables.py`): for the 466 tool x sample-regions where the sqrt-idf pair differs from cosigt.fair (wfmash 219, FastGA 247), we reran `impg genotype cos --top-n 100000` (every pair ranked) with none and sqrt-idf on the same packs (prototype binary, tux07 and tux09), and read the rank and cosine of the cosigt.fair pair. The rank 1 of every rerun equals the stored call (932 of 932). Categories by QV > 33: both_hq (both pairs have 2 QVs > 33), equal_hq (same count, 0 or 1), impg_more_hq, cosigt_more_hq. Tables: `tables/same_pair.list.tsv`, `tables/same_pair.rank.tsv`, rankings in `lambda01:/moosefs/guarracino/impg-paper/genotype-human-idf/rank/`.

wfmash: 156 sample-regions leave the cosigt.fair pair (none = cosigt.fair, sqrt-idf differs) and 33 join it, net -123.

| category of the 156 | sample-regions | pairs that share 1 haplotype | cosigt.fair pair tied with the top (cosine within 1e-10) | cosigt.fair pair rank 2 / rank <= 5 | median cosine gap to the top | pair QV sum, sqrt-idf minus cosigt.fair: median, > 0, < 0 | pair with more true haplotypes: cosigt.fair, sqrt-idf |
|---|---|---|---|---|---|---|---|
| both_hq | 77 | 73 | 0 | 16 / 33 | 0.29% | -3.01, 31, 46 | 25, 13 |
| equal_hq | 31 | 29 | 0 | 7 / 9 | 2.2% | +0.44, 20, 11 | 0, 5 |
| impg_more_hq | 33 | 31 | 0 | 4 / 13 | 5.2% | +33.97, 33, 0 | 0, 28 |
| cosigt_more_hq | 15 | 15 | 1 | 6 / 11 | 0.07% | -23.30, 0, 15 | 13, 0 |

FastGA: 127 leave and 63 join (net -64): both_hq 63, equal_hq 25, impg_more_hq 24, cosigt_more_hq 15, with the same pattern (both_hq: 61 share 1 haplotype, 0 ties, median gap 0.17%, QV sum median -3.01).
So the drop in same pair is not ties: sqrt-idf ranks pairs by different nodes, and in 108 of 156 (wfmash) the new pair has as many QVs > 33 as COSIGT's. In the both_hq group, sqrt-idf swaps one haplotype for another one with QV > 33 that is a little further from the truth more often than closer (46 against 31), and drops a true haplotype more often than it adds one (25 against 13). The pairs that change the QV > 33 count favour sqrt-idf, 33 against 15 sample-regions.
Two more examples (wfmash):
- IFITM3 (chr11_306851_330574), HG00741: cosigt.fair calls HG00741#1 and NA20129#2 (QVs 46.62 and 7.72), sqrt-idf calls both true haplotypes HG00741#1 and HG00741#2 (46.62 and 46.90). The cosigt.fair pair ranks 29th under sqrt-idf, 6.8% below the top.
- MUC2 (chr11_1074875_1110511), HG01071: cosigt.fair calls both true haplotypes (48.82 and 48.98), sqrt-idf replaces HG01071#1 with HG00621#1 (QV 12.80). The cosigt.fair pair ranks 3rd, 0.007% below the top.
Not done: which nodes carry the weight in each swap.


## Rerun with impg #461 (`--node-weight sqrt-idf` default) and SIFT's weight on the SYNG path (user 2026-12-20)

Question: with impg main 50e977a (#461 merged: `impg genotype cos` weights each graph node by its rarity among the candidate paths, w = ln(H/n), by default), how do the impg graph path, the impg SYNG path and COSIGT compare on the 5 pilot samples and the 10 holdout samples? And does the same weight help the SYNG path, whose cosine counts whole syncmers?
Example: TERT (chr5_1253147_1295068), HG00438. The SYNG path calls HG00741#2 and GRCh38 (QVs 11.25 and 12.18), the true pair ranks 1,226th of the SYNG pairs. With the rarity weight on syncmer nodes it calls both HG00438 haplotypes (QVs 49.49 and 49.45).

impg: pangenome/impg main 50e977a (binary md5 d5154e43, lambda01 build, run in the Ubuntu 24.04 sandbox of the tux runs). SYNG prototype: branch proto/syng-idf = 50e977a + d7996ae in `/home/guarracino/git/impg` (not pushed): `impg genotype-infer --node-weight none|sqrt-idf`, default none. After the shared-node mask, we count for each syncmer node the candidates that carry it (n), set w = ln(H / n) with H candidates, and multiply the sample count and every candidate count of the node by √w, as `--node-weight sqrt-idf` of the graph path. `--node-weight none` gives the 50e977a calls in 330 of 330 chromosome-samples (`tables/r461.syngidf_check.tsv`).
Hosts: lambda01 was busy on every core (per-core use 25% to 100% at 10:22 CET, erikg's unpinned `range_fragment` at 9,433% CPU), so we ran everything on tux07 to tux09 (AMD EPYC 9274F), 4 jobs x 8 threads per runner, the layout of the holdout (`81-rerun461.sh`, which calls `54-holdout-run.sh` with the new binary):
- pilot, as the fair run (Hogwild sort, 5 samples, COSIGT's recruited reads), tux09, one runner per tool: FastGA default (cores 24-39,72-87), wfmash (0-15,48-63), then wfmash + `--min-match-len 101` (24-39,72-87).
- holdout, as `54-holdout-run.sh` (`--deterministic`, 15 samples), two runners per node: FastGA on tux07, wfmash on tux08, then SYNG on tux07 (one SYNG index per chromosome of the 77 haplotype sequences plus GRCh38, `impg map` pack and GAF, `genotype-infer --stitch none`, as `32-fair.sh syng`). The pilot SYNG numbers come from this run: SYNG does not sort a graph, and its calls on the 5 pilot samples equal the fair run's calls row for row (md5 of the call rows of 22 chromosomes x 5 samples, d0dce99a on lambda01 and on tux07).
- SYNG prototype: `genotype-infer` of proto/syng-idf with `--node-weight none` and `sqrt-idf` on the packs and GAFs of the SYNG run (tux07, 4 jobs x 8 threads).
- COSIGT: not rerun, its inputs did not change (same regions, assemblies, PAFs, Flagger blacklist, recruited reads and containers). Pilot: `cosigt.fair` of the lambda01 fair run (3,112). Holdout: `cosigt.fair` of the holdout run (tux06).
Reuse of the 2026-12-19 holdout calls (impg 32933b8 graphs, `75-idf-run.sh`): no. On 3 regions (MLC1, NDUFAF1, CD4; `81-rerun461.sh subset`, tux07) the 50e977a graphs differ from the 32933b8 graphs in 3 of 3 regions (graph md5), the call rows differ in 45 of 45 sample-regions, the pairs in 4 of 45 (`tables/r461.subset_check.tsv`). 50e977a changed the graph builder after 32933b8 (#455 Hogwild sort default again, #456, #457 POA in node orientation, #458 unchop), so we reran both aligners on the whole holdout.
Kept this time: every pack (graph path `*.pack.tsv.gz`, SYNG `*.pack`), graphs, calls, logs and steps in `lambda01:/moosefs/guarracino/impg-paper/genotype-human-rerun461/` (`tux09/pilot`, `tux07/run`, `tux08/run`, `tux07/syngidf.run`, 5.2 GB); SYNG GAFs and indexes stay on `tux07:/scratch/guarracino/tmp/impg-paper/holdout/r461/run/syng/`.
Scoring: `07-score.py` (FAIR_EXTRA, SYNG methods as `syng:DIR/SUFFIX`) on tux07, the pilot first (13:13 CET), then the holdout once (13:18 CET). Tables (`83-rerun461-tables.py`): `tables/r461.accuracy.tsv`, `tables/r461.by_sample.tsv`, `tables/r461.time.tsv`, scores `tables/r461.pilot.score.tsv` and `tables/r461.holdout.score.tsv` (new methods only; the other rows come from `fair.score.tsv`, `holdout.score.tsv` and `idf.holdout.score.tsv`).

Pilot, 5 samples, 3,246 haplotype QVs (same pair against `cosigt.fair` of the lambda01 fair run, 1,623 sample-regions):

| method | QV > 33 | even / odd | same pair as cosigt.fair | GRCh38 calls | host | wall-sum h | CPU h | peak RSS MB |
|---|---|---|---|---|---|---|---|---|
| COSIGT published calls | 3,113 | 1,551 / 1,562 | 1,608 | 27 | | | | |
| cosigt.fair (fair run) | 3,112 | 1,550 / 1,562 | 1,623 | 26 | lambda01 | 17.557 | 65.576 | 2,676.7 |
| cosigt.fair (holdout run, pilot samples) | 3,106 | 1,548 / 1,558 | 1,614 | 26 | tux06 | 10.791 | 37.654 | 2,976.7 |
| impg FastGA, fa5e9760 (fair run) | 3,083 | 1,532 / 1,551 | 1,534 | 53 | lambda01 | 6.513 | 23.060 | 2,612.4 |
| impg FastGA, 50e977a | 3,118 | 1,563 / 1,555 | 1,495 | 14 | tux09 | 3.626 | 12.661 | 2,690.6 |
| impg wfmash, fa5e9760 (fair run) | 3,108 | 1,547 / 1,561 | 1,581 | 29 | lambda01 | 8.872 | 42.445 | 4,403.8 |
| impg wfmash, 50e977a | 3,120 | 1,565 / 1,555 | 1,493 | 14 | tux09 | 4.451 | 21.587 | 5,118.9 |
| impg wfmash + k101, fa5e9760 (fair run) | 3,112 | 1,551 / 1,561 | 1,591 | 25 | tux06 | 4.593 | 20.422 | 4,437.5 |
| impg wfmash + k101, 50e977a | 3,119 | 1,564 / 1,555 | 1,494 | 14 | tux09 | 4.396 | 20.783 | 5,130.0 |
| impg SYNG, 50e977a (= fair run calls) | 2,664 | 1,322 / 1,342 | 827 | 83 | tux07 | 2.301 | 3.935 | 3,100.6 |
| impg SYNG + sqrt-idf (prototype) | 3,049 | 1,526 / 1,523 | 1,050 | 20 | tux07 | 2.318 | 4.000 | 3,100.6 |

Holdout, 10 samples, 6,484 haplotype QVs (same pair against the holdout `cosigt.fair`, 3,242 sample-regions), all `--deterministic`:

| method | QV > 33 | even / odd | same pair as cosigt.fair | GRCh38 calls | host | wall-sum h | CPU h | peak RSS MB |
|---|---|---|---|---|---|---|---|---|
| COSIGT published calls | 6,076 | 3,040 / 3,036 | 3,190 | 42 | | | | |
| cosigt.fair | 6,078 | 3,040 / 3,038 | 3,242 | 44 | tux06 | 13.542 | 42.435 | 2,976.7 |
| impg FastGA, 32933b8, none | 6,020 | 3,005 / 3,015 | 3,059 | 92 | tux07 | 7.562 | 20.051 | 2,633.0 |
| impg FastGA, 32933b8 graphs, sqrt-idf (prototype) | 6,085 | 3,047 / 3,038 | 2,995 | 23 | | | | |
| impg FastGA, 50e977a | 6,098 | 3,049 / 3,049 | 3,006 | 18 | tux07 | 5.579 | 17.091 | 2,633.0 |
| impg wfmash, 32933b8, none | 6,062 | 3,023 / 3,039 | 3,146 | 61 | tux05 | 6.672 | 25.864 | 5,088.9 |
| impg wfmash, 32933b8 graphs, sqrt-idf (prototype) | 6,113 | 3,059 / 3,054 | 3,023 | 21 | | | | |
| impg wfmash, 50e977a | 6,115 | 3,059 / 3,056 | 3,025 | 20 | tux08 | 6.372 | 25.716 | 5,113.2 |
| impg SYNG, 50e977a | 5,357 | 2,636 / 2,721 | 1,563 | 173 | tux07 | 2.818 | 6.149 | 3,100.6 |
| impg SYNG + sqrt-idf (prototype) | 6,117 | 3,037 / 3,080 | 1,952 | 36 | tux07 | 2.852 | 6.290 | 3,100.6 |

Times: GNU time summed over steps. Pilot: index + per-region steps + per-sample steps of the 5 pilot samples; holdout: index + per-region steps + per-sample steps of the 10 holdout samples (`tables/r461.time.tsv`; the 32933b8 and COSIGT tux rows from `tables/holdout.time.tsv`). SYNG has no per-region step: its index (22 chromosomes, 1.770 h wall-sum, 1.634 CPU h) counts in both sets. The SYNG + sqrt-idf rows replace the `genotype-infer` steps by those of the prototype (pilot 0.512 h `none` and 0.513 h `sqrt-idf`, holdout 1.013 h and 1.012 h wall-sum, peak RSS 2,914.9 and 2,923.4 MB). We compare times only within the tux nodes: the lambda01 rows are the fair run.
Per sample (QV > 33 of about 650 each, `tables/r461.by_sample.tsv`), holdout: SYNG + sqrt-idf has more QVs > 33 than cosigt.fair in 5 of 10 samples, as many in 2 and fewer in 3 (for example HG01361 615 against 591, HG01109 620 against 626), impg wfmash 50e977a more in 9 of 10 (HG01106 605 against 606). Pilot: cosigt.fair (lambda01) has more than SYNG + sqrt-idf in 5 of 5 samples (HG00438 630 against 609).

Findings:
- The graph path with the new default calls more haplotypes than COSIGT on both sets: pilot FastGA 3,118 and wfmash 3,120 against cosigt.fair 3,112, holdout FastGA 6,098 and wfmash 6,115 against 6,078. FastGA catches up with wfmash (pilot 3,083 to 3,118 against wfmash 3,108 to 3,120). `--min-match-len 101` adds nothing on the pilot (3,119 against 3,120 without it).
- Same pair as COSIGT drops (pilot FastGA 1,534 to 1,495, wfmash 1,581 to 1,493), as in the section "Why sqrt-idf picks the cosigt.fair pair less often": the weight ranks pairs by different nodes, not by ties.
- The holdout FastGA 50e977a graphs give 6,098 against 6,085 with the same weight on the 32933b8 graphs, wfmash 6,115 against 6,113: the graph-builder changes of #455 to #458 add 13 and 2 QVs > 33.
- SYNG without weight: 2,664 (pilot) and 5,357 (holdout), 454 and 741 fewer QVs > 33 than the FastGA graph path. SYNG + sqrt-idf: 3,049 and 6,117 (+385 and +760). On the holdout it passes cosigt.fair (6,117 against 6,078) at 2.852 h against 13.542 h wall-sum; on the pilot it stays below cosigt.fair (3,049 against 3,112) and impg FastGA (3,118). GRCh38 calls drop from 83 to 20 (pilot) and from 173 to 36 (holdout).

Why SYNG loses haplotypes against the graph path (`84-syng-failures.py`, `tables/r461.syng_failures.tsv`): 1,170 sample-regions where SYNG (none) has fewer QVs > 33 than the FastGA graph path of the same set (pilot 418, holdout 752). Read recruitment is not a category: both paths read the same recruited reads. For each failure we reran `genotype-infer` on the region alone with `--top-n 100000` (every pair ranked); rank 1 equals the stored call in 1,170 of 1,170.

| category | pilot | holdout | definition |
|---|---|---|---|
| no call | 0 | 0 | no PASS call |
| candidate set | 1 | 4 | a true haplotype is not among the SYNG candidate intervals |
| scoring | 417 | 748 | both true haplotypes are candidates, the true pair ranks below the call |

In the 1,165 scoring failures the true pair ranks 2nd in 114 and in the top 5 in 266, median rank 25 of the pairs of a median of 78 candidates, median cosine 0.0050 below the call. SYNG gets one haplotype wrong in 852 and both in 313 (242 against 2 right in the graph path, 71 against 1), and 201 of the calls contain GRCh38. SYNG + sqrt-idf reaches the graph path's count in 833 of the 1,165 scoring failures (pilot 283, holdout 550) and in 0 of the 5 candidate-set failures. So the SYNG path loses haplotypes in the ranking, not in recruitment or in the candidate set, and the rarity weight fixes 71% of those.
Two examples:
- SPI1 (chr11_47354860_47378547), HG00438: SYNG calls HG00438#1 and GRCh38 (QVs 47.10 and 10.90), the true pair ranks 15th, 0.0015 below the top cosine; the graph path calls both true haplotypes (47.10 and 47.10), SYNG + sqrt-idf has 2 QVs > 33.
- MUC2 (chr11_1074875_1110511), HG00741: SYNG calls HG03098#1 and HG01106#2 (QVs 7.04 and 13.07), the true pair ranks 2,723rd, 0.156 below the top cosine; the graph path calls both (48.67 and 49.25), SYNG + sqrt-idf gets one of them (1 QV > 33).
The 5 candidate-set failures are homozygous SYNG calls of one true haplotype in KISS1, HLA-DQB1 (2), HLA-DRB5 and CYP2D6, where the second true haplotype has no SYNG candidate interval.

Draft text, `drafts/bioinformatics-2027-01/sections/04.results.tex` (not edited), suggestions old -> new:
- line 71: "on COSIGT's own region graphs we obtained the same haplotype pair with both tools in 1,630 of 1,630 sample-regions" -> "on COSIGT's own region graphs, with every node weighted equally (`--node-weight none`), we obtained the same haplotype pair with both tools in 1,630 of 1,630 sample-regions (1,512 with the default rarity weight, which gave 3,119 instead of 3,106 haplotypes with QV above 33)" (`tables/idf.pr_check.tsv`, `tables/idf.cosigtgraph.score.tsv`).
- line 72: "with 4 jobs of 8 threads for each tool on the same host, we called 3,112 of 3,246 haplotypes with a quality value above 33 with COSIGT, and 3,112 with impg on region graphs built from wfmash alignments and a minimum match length of 101 bp, as in PGGB" -> "with 4 jobs of 8 threads for each tool, we called 3,112 of 3,246 haplotypes with a quality value above 33 with COSIGT and 3,118 with impg (FastGA alignments, the default), and on 10 more samples 6,078 and 6,098 of 6,484". COSIGT's 3,112 is from lambda01 and impg's from tux09, so "on the same host" no longer holds for the pilot (holdout: every tool on its own tux node of the same model).
- line 73: "With wfmash alignments, the impg calls took 8.9 h of summed wall time against 17.6 h for COSIGT" -> "the impg calls took 3.6 h of summed wall time against 10.8 h for COSIGT on the same nodes (holdout: 5.6 h against 13.5 h)". Both COSIGT numbers are from the tux holdout run (tux06), the lambda01 pair (8.9 h against 17.6 h) is no longer the impg build of the text.
- src comment of line 74: FastGA 3,083 -> 3,118, wfmash 3,108 -> 3,120, wfmash + k101 3,112 -> 3,119 (impg 50e977a, tux09), cosigt.fair 3,112 unchanged, SYNG 2,664 (unchanged) and 3,049 with the prototype weight.
Scripts: `81-rerun461.sh` (push, node, subset, pilot, holdout, syngidf, score, keep), `54-holdout-run.sh` (RUN, IMPGB, IMPGC, SAMPLES_ONLY, DET, tools impgwk and syng, packs kept), `07-score.py` (SYNG extra methods), `83-rerun461-tables.py`, `84-syng-failures.py`.

## Four cosine variants on both paths (user 2026-12-20, `85-cnvar.sh`, `86-cnvar-diag.py`, `87-cnvar-tables.py`)

Question: the cosine counts each node (graph segment or syncmer) by its copies on a candidate, never their order, as COSIGT 4b345e6 (per-node coverage vectors only). Do copy numbers or adjacency help?
Example: two candidates that carry a syncmer 1 and 2 times get weight 0 for it with sqrt-idf, because both carry it.
Variants (prototype proto/syng-cn-edges = impg 22ea631 + 523c1d7 in `/home/guarracino/git/impg`, not pushed, binary md5 8a04833d): 0 = `--node-weight sqrt-idf` (main); a = `sqrt-idf-copy`, n = candidates carrying the node with its most frequent copy number; b = 0 plus edge features, adjacent node pairs of each candidate walk, sample side from the read paths of the GAF (graph: `genotype cos --edge-gaf`, each record weighted 1 / records of its query, as `--weight-queries`; SYNG: `genotype-infer --edge-features`); ab = a + b.
Inputs: the kept r461 graphs (pilot `tux09/pilot/impgd`, `impgw`, Hogwild sort; holdout `tux07/run/impgd`, `tux08/run/impgw`, `--deterministic`), reads mapped again with bwa-mem2 + gfainject to keep the GAF (packs equal to r461 in 1,630 + 1,630 pilot and 3,260 + 3,260 holdout sample-regions), and the r461 SYNG packs and GAFs. Variant 0 equals the r461 calls in every sample-region (graph 1,630 + 1,630 + 3,260 + 3,260 cos files, SYNG 330 of 330 chromosome-samples).
Hosts: pilot graphs tux09, holdout graphs tux08, SYNG tux07 (AMD EPYC 9274F), 4 jobs x 8 threads per runner, as r461. Scoring `07-score.py` on tux07 (`tables/cnvar.pilot.score.tsv`, `tables/cnvar.holdout.score.tsv`).

QVs > 33 (`tables/cnvar.accuracy.tsv`; same pair against cosigt.fair; GRCh38 calls; 0 NO_CALL in every row). cosigt.fair: pilot 3,112 (1,623 same pair, 26 GRCh38), holdout 6,078 (3,242, 44).

| input | set | 0 | a | b | ab |
|---|---|---|---|---|---|
| FastGA graphs | pilot | 3,118 (1,495, 14) | 3,119 (1,496, 15) | 3,132 (1,466, 14) | 3,133 (1,462, 13) |
| FastGA graphs | holdout | 6,098 (3,006, 18) | 6,093 (3,006, 19) | 6,110 (2,985, 16) | 6,106 (2,989, 18) |
| wfmash graphs | pilot | 3,120 (1,493, 14) | 3,118 (1,495, 14) | 3,133 (1,471, 14) | 3,130 (1,471, 14) |
| wfmash graphs | holdout | 6,115 (3,025, 20) | 6,108 (3,027, 19) | 6,125 (2,999, 17) | 6,117 (3,000, 19) |
| SYNG | pilot | 3,049 (1,050, 20) | 2,986 (1,002, 20) | 3,072 (1,082, 17) | 3,024 (1,041, 16) |
| SYNG | holdout | 6,117 (1,952, 36) | 5,997 (1,868, 36) | 6,168 (1,983, 31) | 6,066 (1,919, 32) |

Time (`tables/cnvar.time.tsv`, r461 total with its genotype step replaced by the variant's): holdout FastGA 5.586 h (0, a) and 6.254 h (b, ab) wall-sum, the cos step 0.089 h against 0.757 h (the GAF read for the edges); wfmash 6.328 h and 6.984 h; SYNG 2.866 h (0), 2.862 h (a), 2.939 h (b), 2.934 h (ab); cosigt.fair 13.542 h. Peak RSS of the genotype step: graph 320 to 380 MB, SYNG 2,850 to 2,948 MB.

What the node-count bags miss, over all 326 regions (`tables/cnvar.diag.tsv`, from the variant 0 logs):

| input | regions with nodes on every candidate at different copy numbers (nodes) | candidate pairs with equal node-count bags | of them equal walks | different walks | of these, different edges (regions) |
|---|---|---|---|---|---|
| FastGA, pilot graphs | 161 (33,051) | 23,488 of 974,729 | 8,972 | 14,516 | 17 (2) |
| FastGA, holdout graphs | 156 (33,291) | 23,884 of 974,729 | 8,952 | 14,932 | 109 (2) |
| wfmash, pilot graphs | 81 (32,886) | 23,491 of 974,729 | 8,975 | 14,516 | 21 (2) |
| wfmash, holdout graphs | 90 (34,283) | 23,477 of 974,729 | 8,966 | 14,511 | 32 (2) |
| SYNG | 153 (14,493) | 9,498 of 996,370 | 8,995 | 503 | 1 (1) |

Walks that differ with equal bags and equal edges differ only through nodes left out of the cosine (masked), since the edges skip masked nodes. Candidate pairs that order alone separates are 1 to 109 per input, in at most 2 regions.
Findings: the copy-aware weight (a) changes few graph calls (pilot FastGA 18 sample-regions, +2 / -1 QVs > 33) and loses SYNG haplotypes (pilot 128 changed, +12 / -75; holdout 228, +22 / -142). Edge features (b) gain on every input: FastGA +14 and +12, wfmash +13 and +10, SYNG +23 and +51 QVs > 33 (pilot, holdout), with fewer GRCh38 calls on SYNG (36 to 31 holdout), and lower same-pair agreement with COSIGT on the graphs (holdout FastGA 3,006 to 2,985). b costs 0.67 h more wall-sum on the holdout graph path, 0.07 h on SYNG.
Not measured: the rank of the true pair (we compare the called pairs and their QVs only).

## Rerun with impg main 9d150ec: #463 fallback and #464 edge features as defaults (user 2026-12-21, `89-rerun464.sh`, `90-rerun464-tables.py`)

Question: with impg main 9d150ec (sqrt-idf node weight, unweighted cosine when the weighted sample is zero, edge features on by default when a read GAF is given), how do the impg graph path, the impg SYNG path and COSIGT compare on the 5 pilot and 10 holdout samples?
Design as the r461 run: `89-rerun464.sh` calls `54-holdout-run.sh` with the 9d150ec binary (lambda01 build, md5 9581a200, Ubuntu 24.04 sandbox) and `COSGAF=1`, so `genotype cos` reads the bwa-mem2 + gfainject GAF of each sample (`genotype-infer` already got `--gaf`). Pilot: Hogwild sort, tux09 (FastGA on cores 24-39,72-87, wfmash on 0-15,48-63). Holdout (15 samples, `--deterministic`, 2 runners per node): FastGA on tux06, wfmash on tux08, SYNG on tux09 after the pilot. Every runner 4 jobs x 8 threads, AMD EPYC 9274F. COSIGT not rerun (same inputs): the tux06 holdout run of 2026-12-19, same layout. tux07 was busy with other `impg similarity` jobs, so we left it out of the timed runs.
Contention: from 11:46 to 12:49 CET two other `impg similarity` processes ran on each of tux06, tux08 and tux09 (load average above 64, the most our two runners use, in 36, 30 and 36 of about 115 minutes), so the per-sample times of this run are inflated by an unknown amount. Example: the SYNG index (code unchanged) took 2.031 h wall-sum against 1.770 h in r461.
Kept: `lambda01:/moosefs/guarracino/impg-paper/genotype-human-rerun464/` (`tux09/pilot`, `tux06/run`, `tux08/run`, `tux09/run`, scores in `score/`).

Check against the prototype (`89-rerun464.sh check`, `tables/r464.protob_check.tsv`, data rows compared by position with variant b of `85-cnvar.sh`): holdout FastGA 3,260 of 3,260 cos files identical, wfmash 3,260 of 3,260, SYNG 4,890 of 4,890 rows (330 of 330 files); the holdout graphs have the r461 md5 in 326 of 326 regions for both aligners. Pilot (Hogwild sort): 0 of 326 graphs with the r461 md5, so only 417 (FastGA) and 469 (wfmash) of 1,630 cos files are identical. The 9d150ec tree equals the PR head 1eeba39 (`git diff` empty), whose calls on the r461 graphs equal prototype b in every file (`tables/edgepr.1eeba39.check.tsv`).

COSIGT's own graphs (`89-rerun464.sh cosigtgraph`, tux07, `tables/r464.cosigtgraph_check.tsv`): COSIGT's PGGB graphs and gafpack coverage of the 5 pilot samples as `80-idf-pr-check.sh cosigtgraph`, plus a read GAF from COSIGT's bwa-mem2 command and gfainject (COSIGT's own GAFs were temp files). Same pair as COSIGT: `--no-edge-features` 1,512 of 1,630 (equal to the #461 check), default 1,489 of 1,630.

Accuracy (`tables/r464.accuracy.tsv`, QV > 33 of haplotype QVs; same pair against cosigt.fair; GRCh38 calls; 0 NO_CALL in every row):

| method | pilot, 3,246 QVs | holdout, 6,484 QVs |
|---|---|---|
| cosigt.fair (lambda01 fair run / tux06 holdout run) | 3,112 (1,623, 26) / 3,106 (1,614, 26) | 6,078 (3,242, 44) |
| impg FastGA, 9d150ec (pilot Hogwild / holdout run) | 3,129 (1,453, 13) / 3,127 (1,459, 14) | 6,110 (2,985, 16) |
| impg wfmash, 9d150ec | 3,131 (1,470, 15) / 3,132 (1,468, 15) | 6,125 (2,999, 17) |
| impg SYNG, 9d150ec | 3,072 (1,082, 17) | 6,168 (1,983, 31) |
| r461 for comparison: FastGA, wfmash, SYNG | 3,118, 3,120, 2,664 | 6,098, 6,115, 5,357 |

Time (`tables/r464.time.tsv`, wall-sum h, CPU h, peak RSS MB; pilot = index + per region + 5 pilot samples, holdout = index + per region + 10 holdout samples):

| tool | host | pilot | holdout |
|---|---|---|---|
| COSIGT (2026-12-19) | tux06 | 10.791, 37.654, 2,976.7 | 13.542, 42.435, 2,976.7 |
| impg FastGA | tux09 (pilot), tux06 (holdout) | 4.198, 13.358, 2,632.9 | 6.686, 18.317, 2,633.0 |
| impg wfmash | tux09 (pilot), tux08 (holdout) | 5.072, 22.466, 5,116.3 | 7.555, 27.257, 5,128.4 |
| impg SYNG | tux09 | 2.749, 4.940, 3,101.5 | 3.356, 7.340, 3,101.5 |

The `cos` step with the GAF took 0.806 h for the 10 holdout samples (FastGA), against 0.089 h without edges in `85-cnvar.sh`. r461 totals: pilot FastGA 3.626 h, wfmash 4.451 h, SYNG 2.301 h; holdout 5.579 h, 6.372 h, 2.818 h.

## Full benchmark for the draft (H6, user 2026-12-21): 38 samples on the CMRG regions, 64 samples on the SV regions

Question: on the whole COSIGT benchmark at 30X (Bolognini et al. 2026), how often do COSIGT, impg with FastGA, impg with wfmash and impg with SYNG call a high-quality haplotype pair, and at what time and memory, with the same hosts and threads?
impg: pangenome/impg main 9d150ec (defaults: sqrt-idf node weight, edge features with the read GAF, `--deterministic` graphs), the r464 build. COSIGT: 4b345e6 steps as in `54-holdout-run.sh`. Every tool: 2 runners per node, each 4 jobs x 8 threads, AMD EPYC 9274F.

CMRG (`91-full38.sh`, `92-full38-tables.py`): the 38 HPRCy1 samples of `resources/1000G.hprcy1.txt`, 326 regions. Reads of the 23 samples not run before (HG01928 to NA20129) as the holdout: CRAM from the 1000 Genomes AWS mirror with the index md5, subset realignment (`03-reads.sh`), `impg recruit`. Each tool reruns all 38 samples in one run (graph phase once, sample phase over the 38), so the times of the tools cover the same work, and the 15 samples of r464 give a reproducibility check (`repro_r464` table).
Hosts: COSIGT tux06, FastGA tux09, wfmash tux08 (started 2026-12-21 16:17 CET, no other `impg similarity` jobs on these three nodes at start), SYNG tux09 after FastGA (17:55 to 18:40 CET). A first SYNG start on tux07 at 16:17 was stopped after 6 minutes because of another user's job there. Load monitor per host in `launch/load.HOST.tsv` (every 60 s, CPU% of processes outside the run).

CMRG results (`tables/r38.accuracy.tsv`, scored with `07-score.py`, FULL=1 FAIR=1, 2026-12-21. 38 samples, 12,324 sample-regions with 2 truth haplotypes, 24,648 haplotype QVs, 0 NO_CALL for every tool):

| tool | haplotype QVs > 33 | same pair as COSIGT | GRCh38 calls |
|---|---|---|---|
| COSIGT published table | 23,142 (93.89%) | 12,208 of 12,324 (99.06%) | 139 |
| COSIGT rerun | 23,113 (93.77%) | 12,324 (by definition) | 152 |
| impg FastGA | 23,239 (94.28%) | 11,385 (92.38%) | 53 |
| impg wfmash | 23,279 (94.45%) | 11,420 (92.66%) | 55 |
| impg SYNG | 23,530 (95.46%) | 7,705 (62.52%) | 97 |

On the 23 samples never run before (`new` rows): COSIGT rerun 13,935 of 14,918 (93.41%), FastGA 14,001 (93.85%), wfmash 14,022 (93.99%), SYNG 14,265 (95.62%). Scores redone on 2026-12-23: `07-score.py` compared the soft-masked (lowercase) bases of CHM13 as mismatches, now it writes upper-case sequences. Before the fix FastGA had 23,236, wfmash 23,277 and SYNG 23,486, the COSIGT rerun does not change (23,113). The other tables scored before 2026-12-23 (`fair`, `holdout`, `idf`, `cnvar`, `r461`, `r464`) keep the old scores, which underrate CHM13 calls. Reproducibility (`tables/r38.repro_r464.tsv`): on the 15 samples of r464, FastGA and wfmash call the same pair in 4,865 of 4,865 sample-regions, and SYNG in 3,242 of 3,242 (10 samples, because r464 ran SYNG on the holdout only).
Time and memory (`tables/r38.time.tsv`, sums of GNU time over all steps): COSIGT 27.12 h wall-sum, 67.02 CPU h, 2,452 MB peak RSS. FastGA 18.18 h, 35.27 CPU h, 2,633 MB. wfmash 18.62 h, 44.66 CPU h, 4,574 MB. SYNG 9.81 h, 23.81 CPU h, 3,097 MB (2.11 h wall of it is the one SYNG index).
These times are contended, so they are not comparable between tools (`tables/r38.contention.tsv`): from about 17:30 CET slurm jobs of other projects (HiC-Pro bowtie2 and pigz) ran on tux06, tux08 and tux09. Outside load during each run window: COSIGT 63.94 core-hours, more than 8 outside cores in 108 of 214 minutes (peak 53.7 cores). FastGA 17.98 core-hours, 27 of 140 minutes (peak 91.1). wfmash 3.10 core-hours, 6 of 143 minutes (peak 9.2). SYNG 44.88 core-hours, 34 of 34 monitored minutes (peak 90.3). The user decided (2026-12-21) that timing on idle nodes is a later task.

SV (`93-sv-prep.sh`, `94-sv-reads.sh`, `95-sv-run.sh`): COSIGT's leave-zero-out SV benchmark (cosigt_paper 3d84bf8, copied to `resources/svs/`): 265 regions (`svs_refined.hgsvcv3.bed`, 210 to 602 kb, median 226 kb), graphs from the 195 HGSVCv3 assembly files of 65 samples (hap1, hap2 and unassigned, PanSN `SAMPLE#1|2|U#contig` as in `hgsvcv3.bychrom`) plus CHM13 and GRCh38, Flagger mask `flagger.exclude.hgsvcv3.bed`, reads of the 64 samples of `1000G.hgsvcv3.txt`. Published comparator `cosigt_locityper_svs_hgsvcv3_30X.tsv.gz`: 15,307 sample-regions, 29,615 of 30,614 haplotype QVs > 33 (96.74%). Assemblies from EBI (not on the AWS mirror), md5 against the HGSVC3 batch manifests (`resources/svs/hgsvcv3.md5.tsv`). The published chr1 list also holds the 6,096 contigs of chr10 to chr19 and the chr2 list the 1,964 contigs of chr20 to chr22 (a prefix match). We keep each contig only on its own chromosome (user 2026-12-22), so chr1 goes from 7,290 to 1,194 contigs and chr2 from 2,816 to 852. None of the published COSIGT or Locityper calls on the 50 chr1 and chr2 regions uses a contig of the wrong chromosome, so the published numbers stay comparable: haplotype QVs > 33 on these 50 regions COSIGT 99.04% (5,856), Locityper 99.49% (5,852), on all 265 regions COSIGT 96.74% (30,614), Locityper 98.37% (30,570), which is 98.23% of the 30,614 when the 44 haplotypes without a Locityper call count as not high quality. Data: `lambda01:/moosefs/guarracino/impg-paper/genotype-human-sv/`.
Deviation, NA24385: the paper lists a GIAB HiSeqX BAM on ENA (ERR3684866, 136,809,435,483 bytes), which ENA served at 0.3 MB/s on 2026-12-21 (about 5 days). We took the same run from the SRA copy on AWS (72,768,005,067 bytes, `vdb-validate` consistent). It is an aligned SRA run whose reads need the 2,546 GRCh38 reference sequences it lists (`align-info`), and NCBI's resolver answered HTTP 500 for them on 2026-12-21, so we downloaded the 2,545 remote ones next to the run file. We streamed the run with `fasterq-dump --split-spot` (sra-tools 3.4.1) into `bwa mem -p -Y -K 100000000`, and so realigned every read of NA24385, as the paper's Methods describe, while the other 63 samples get the subset realignment of `03-reads.sh` (pairs within 20 kb of a region, unmapped, or on ALT, decoy, HLA or EBV sequences). The whole-CRAM check on HG00438 measures what the subset leaves out.
EBI downloads: on 2026-12-21, 60 of the 195 assembly files arrived with the manifest size but a wrong md5 (gzip CRC errors). Two downloads of HG00358 hap2 (FTP and HTTPS) differed from each other in 793 bytes, in 4 blocks of about 200 bytes. `96-ebi-patch.py` re-fetches each block 3 times with HTTP range requests and takes the byte with at least 3 of 5 votes. On HG00358 hap2 it changed 397 bytes and the md5 then matched the manifest. `93-sv-prep.sh asm` keeps the previous corrupt copy and calls it when the second download is corrupt too.

SV results (`tables/sv.accuracy.tsv`, `103-score-run.sh` and `99-sv-tables.py`, 2026-12-24. 64 samples, 265 regions, 15,307 sample-regions with 2 truth haplotypes, 30,614 haplotype QVs, 0 NO_CALL for every tool that we ran):

| tool | haplotype QVs > 33 | GRCh38 calls |
|---|---|---|
| COSIGT published table | 29,615 (96.74%) | |
| Locityper published table | 30,072 (98.23%, 22 sample-regions without a call) | |
| COSIGT rerun | 29,667 (96.91%) | 128 |
| impg FastGA | 30,351 (99.14%) | 45 |
| impg wfmash | 30,305 (98.99%) | 46 |
| impg SYNG | 30,383 (99.25%) | 48 |

The COSIGT rerun calls the published pair in 14,623 of 15,307 sample-regions (95.53%), and its 265 filtered projections and region FASTAs equal those of `cosigt-run`. Our scores of the published COSIGT calls give the published count (29,615).
Haplotypes with QV <= 33: COSIGT rerun 947 in 66 regions, FastGA 263 in 36, wfmash 309 in 30 (100 of them in USP14, chr18:68526-280967), SYNG 231 in 80 (47 in POTEH, chr22:15326560-15928214), Locityper 542 in 59.
Slurm jobs of 64 CPUs, elapsed time: COSIGT 30 h 41 min (tux06), FastGA 26 h 23 min (tux09), wfmash 22 h 20 min (tux08), SYNG 8 h 35 min (tux07). The nodes also ran other jobs, so these times are not comparable between tools.
Strand of the scored sequences (2026-12-24): `07-score.py` scores every sequence on the strand that shares more 31-mers (one every 20 bp) with the GRCh38 sequence of the region. The rule used before (aligned bp summed per contig) gave the wrong strand to 100 of 119,879 panel sequences, in 9 regions. We rescored these regions for every tool: on the SV regions 29 QVs change for the 64 people (COSIGT rerun 12, published COSIGT calls 8, FastGA 3, wfmash 2, SYNG 4) and 3 for the 38 people, and no haplotype crosses QV 33, so the table above does not change.

Crossed tests (user 2026-12-22, `tests.sh`, `98-cross.sh`): COSIGT's paper runs the CMRG regions on 38 HPRCy1 people and the SV regions on 64 HGSVCv3 people, so a difference between the two results mixes regions and people. We also run the CMRG regions on the 64 HGSVCv3 people (`TEST=cmrg-hgsvc`) and the SV regions on the 38 HPRCy1 people (`TEST=sv-hprc`), with the same steps. The paper has no numbers for these two, so the comparator is COSIGT rerun by us.
Reads: 102 sample-tests, 97 with a new subset realignment. The other 5 use BAMs that exist: HG00733 and HG02818 are in both cohorts (one BAM per region set each, 4 sample-tests), and NA24385 is realigned whole. Check before the array: `03-reads.sh` on tux05 and on lambda01 gives the same BAM records for HG00733 on the CMRG regions (md5 e9d85508ccc49169e235a98899a52048 of `samtools view`). The array is Slurm job 2996901 (16 CPUs, 48 GB per task).
Graph phase of `sv-hprc` (`93-sv-prep.sh cosigt sv-hprc`): 265 region FASTAs, 9,982 of 10,070 person-regions with 2 haplotypes (99.13%), worst region chr13_57039180_57417863 (19 of 38 people without 2 haplotypes). CMRG on the same people: 12,324 of 12,388 (99.48%).
`93-sv-prep.sh albed` writes the files of COSIGT's `make_alignment_bed` rule, which `impg recruit` needs and COSIGT's graph target leaves out: 326 of 326 CMRG files equal those of Snakemake.

## Nine tests with COSIGT and Locityper rerun by us (2026-12-26)

Question: how often do COSIGT, Locityper and impg give a high-quality haplotype (QV > 33) when the person is in the panel, when the person is new, and with few reads?
All rows are in `tables/tests.accuracy.tsv` (`111-tests-table.py`), with the published calls of COSIGT and Locityper (its version 1.2.0) where the paper has them. `no_call` counts sample-regions.
HG00514 is out of the tests with the HGSVC people (user 2026-12-26, `119-without-hg00514.sh`), so they count 63 people on both sets of regions and 57 new people on the SV regions.
Reason: our three files of HG00514 (folder `20240201_verkko_batch3`) are corrupted. The HGSVC released corrected ones, and its README of 2024-12-18 says that the old ones should not be used (https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGSVC3/working/20241218_phase3-main-pub_data/20241218_phase3-main-pub_data.README.txt).
The sequences of HG00514 (two haplotypes and unassigned contigs) stay in the HGSVC panel until the final rerun. COSIGT, Locityper, FastGA, wfmash and SYNG call them for other people in 161, 247, 132, 130 and 129 of 39,338 haplotypes (CMRG, 63 people), 148, 149, 51, 47 and 80 of 30,142 (SV, 63 people), and 100, 132, 73, 69 and 67 of 22,050 (CMRG, 34 new people).
With HG00514 the five programs, in the same order and with the corrected SYNG, had 36,296, 38,490, 37,034, 37,017 and 37,377 of 39,922 haplotypes (CMRG), 29,667, 30,104, 30,351, 30,305 and 30,402 of 30,614 (SV), and 11,546, 11,582, 11,633, 11,682 and 11,728 of 27,738 (SV, new people). The order of the programs does not change.
The sections with an earlier date still count HG00514 (64 people), and so does the test of the best 200 candidates in "One genotyping command against the two old ones".
Programs: impg 9d150ec, COSIGT 4b345e6 and Locityper 1.8.2 (the last version on 2026-12-27, `102-locityper-cross.sh`, `104-locityper-slurm.sh`).

Person in the panel, 30X, haplotypes with QV > 33:

| test | haplotypes | COSIGT | Locityper 1.8.2 | impg FastGA | impg wfmash | impg SYNG |
|---|---|---|---|---|---|---|
| CMRG, 38 HPRCy1 people | 24,648 | 23,113 (93.77%) | 24,190 (98.14%) | 23,239 (94.28%) | 23,279 (94.45%) | 23,530 (95.46%) |
| CMRG, 63 HGSVCv3 people | 39,338 | 35,778 (90.95%) | 37,952 (96.48%) | 36,512 (92.82%) | 36,496 (92.78%) | 36,673 (93.23%) |
| SV regions, 63 HGSVCv3 people | 30,142 | 29,213 (96.92%) | 29,644 (98.35%) | 29,887 (99.15%) | 29,842 (99.00%) | 29,930 (99.30%) |
| SV regions, 38 HPRCy1 people | 19,964 | 19,600 (98.18%) | 19,688 (98.62%) | 19,786 (99.11%) | 19,861 (99.48%) | 19,853 (99.44%) |

The impg columns of this section are the calls on counts (`--score cos`, impg 9d150ec). The draft shows FastGA and wfmash on read pairs (`--score read-pairs`, impg 80a4638, `124-read-pairs.sh`, `125-read-pairs-table.py`, `tables/tests.read-pairs.tsv`), for example 24,439 and 24,440 of 24,648 haplotypes on the first row. The study is in `../genotype-above-2x/README.md`.
Those calls use the sequences of HG00514 for other people in 187 and 191 of 39,338 haplotypes (CMRG, 63 people), 53 and 53 of 30,142 (SV, 63 people), and 141 and 141 of 22,050 (CMRG, 34 new people).

Few reads, person in the panel, CMRG, 38 HPRCy1 people, 24,648 haplotypes (`samtools view -s` on the 30X reads, as in the paper):

| depth | COSIGT | Locityper 1.8.2 | impg FastGA | impg wfmash | impg SYNG |
|---|---|---|---|---|---|
| 1X | 19,605 (79.54%) | 17,154 (69.60%) | 20,516 (83.24%) | 20,622 (83.67%) | 19,577 (79.43%) |
| 2X | 21,369 (86.70%) | 21,130 (85.73%) | 21,932 (88.98%) | 21,974 (89.15%) | 21,415 (86.88%) |
| 5X | 22,526 (91.39%) | 23,414 (94.99%) | 22,789 (92.46%) | 22,821 (92.59%) | 22,756 (92.32%) |

New person, 30X (`105-new-people.sh`, `106-new-best.py`, `107-new-tables.py`): the panel comes from the other cohort, and people with a relative in the panel are left out (HG01891 and HG03453 for CMRG, HG00731, HG00732, HG01890 and HG03452 for the SV regions).
The first number counts haplotypes with QV > 33, the second the sample-regions where the called pair has more than 0.8 of the summed QV of the best pair in the panel, after we round the ratio to 2 decimals as the scripts of COSIGT do.

| test | COSIGT | Locityper 1.8.2 | impg FastGA | impg wfmash | impg SYNG | best in the panel |
|---|---|---|---|---|---|---|
| CMRG, 34 HPRCy1 people, 22,050 haplotypes | 13,435 (60.93%) | 14,447 (65.52%) | 13,629 (61.81%) | 13,632 (61.82%) | 13,860 (62.86%) | 16,018 (72.64%) |
| same, 11,025 sample-regions | 9,606 (87.13%) | 10,236 (92.84%) | 9,783 (88.73%) | 9,773 (88.64%) | 9,803 (88.92%) | |
| SV regions, 57 HGSVCv3 people, 27,266 haplotypes | 11,342 (41.60%) | 11,384 (41.75%) | 11,429 (41.92%) | 11,477 (42.09%) | 11,523 (42.26%) | 12,846 (47.11%) |
| same, 13,633 sample-regions | 12,374 (90.77%) | 12,466 (91.44%) | 12,179 (89.33%) | 12,236 (89.75%) | 12,214 (89.59%) | |

Rows `impg.syng.5fac78a`: SYNG with the label correction of impg PR 471, merged as e311b66 (`110-syng-options.sh`). impg 9d150ec reads the unassigned contigs of one person (`SAMPLE#U#contig`) as one haplotype, and drops both when each holds a whole copy of the region. With the correction SYNG has 14,016 of 22,050 (was 13,860) on the 34 new people, 36,865 of 39,338 (was 36,673) on CMRG and 29,948 of 30,142 (was 29,930) on the SV regions of the 63 people.
The other six tests use the HPRC panel, where all 4,830 names have a haplotype number, so the correction cannot change them. The draft shows the corrected numbers.
How wrong are the wrong haplotypes? `tests.accuracy.tsv` also holds the classes of the COSIGT paper (its Fig. 2b and 2c): haplotypes with QV up to 17 (1 edit in 50 bases or more), 17 to 23, 23 to 33 and above 33, and for new people the sample-regions by the QV of the called pair over that of the best pair, in steps of 0.2.
Fig. 4c and 4d of the draft show them as stacked bars, as the COSIGT paper does (user 2026-12-27), with the horizontal axes broken after 0. Haplotypes with QV up to 17 (SYNG with the label correction):

| test | haplotypes | COSIGT | Locityper 1.8.2 | impg FastGA | impg wfmash | impg SYNG | best in the panel |
|---|---|---|---|---|---|---|---|
| CMRG, 38 people, 1X | 24,648 | 734 (2.98%) | 2,642 (10.72%) | 503 (2.04%) | 493 (2.00%) | 828 (3.36%) |  |
| CMRG, 38 people, 2X | 24,648 | 509 (2.07%) | 1,125 (4.56%) | 326 (1.32%) | 330 (1.34%) | 618 (2.51%) |  |
| CMRG, 38 people, 5X | 24,648 | 356 (1.44%) | 202 (0.82%) | 209 (0.85%) | 208 (0.84%) | 501 (2.03%) |  |
| CMRG, 38 people | 24,648 | 245 (0.99%) | 119 (0.48%) | 167 (0.68%) | 161 (0.65%) | 437 (1.77%) |  |
| CMRG, 63 people | 39,338 | 675 (1.72%) | 285 (0.72%) | 397 (1.01%) | 438 (1.11%) | 896 (2.28%) |  |
| SV regions, 38 people | 19,964 | 226 (1.13%) | 246 (1.23%) | 58 (0.29%) | 49 (0.25%) | 41 (0.21%) |  |
| SV regions, 63 people | 30,142 | 558 (1.85%) | 313 (1.04%) | 147 (0.49%) | 135 (0.45%) | 54 (0.18%) |  |
| CMRG, 34 new people | 22,050 | 1,092 (4.95%) | 816 (3.70%) | 941 (4.27%) | 949 (4.30%) | 1,135 (5.15%) | 147 (0.67%) |
| SV regions, 57 new people | 27,266 | 1,809 (6.63%) | 1,791 (6.57%) | 2,017 (7.40%) | 1,988 (7.29%) | 2,055 (7.54%) | 442 (1.62%) |

With 1X of reads, 2,642 haplotypes of Locityper are in this class, against 503 of impg with FastGA. On the CMRG regions at 30X SYNG has the most of them (437 of 24,648), although it has more haplotypes above 33 than COSIGT and the two alignment runs.

The runs shared their nodes with other jobs, so we compare no times here.

## Same calls with impg main 46ffa18? (user 2026-12-26, `112-rerun-main.sh`)

Question: main has 8 commits after the 9d150ec of every human number (SYNG seeds, tpa, sweepga and FastGA pins). Do the 5 pilot people keep their calls?
FastGA, wfmash and SYNG run again on the 326 CMRG regions with `--deterministic` graphs, against the same 5 people of the 38-person run (`91-full38.sh`).
Calls, graph checksums and `check.tsv` in `/moosefs/guarracino/impg-paper/genotype-human-main-46ffa18/`.
Result: yes. FastGA and wfmash 326 of 326 graphs with the same md5, and 1,630 of 1,630 calls equal for FastGA, wfmash and SYNG.

## Where and why impg loses (user 2026-12-25 and 2026-12-26, `causes/`)

Question: in which regions do the impg calls differ from the person, and what hides the right pair of haplotypes?
A sample-region is one person in one region. It is wrong when at least one of the two called haplotypes has QV <= 33. The true pair is the pair of the person, for a new person the best pair of the panel. For a new person the sample-region is wrong when the called pair has fewer haplotypes with QV > 33 than the best pair.
Example: in ORC6 (chr16, 38 people) FastGA has 34 of 76 good haplotypes and Locityper 76. In 29 of the 31 people with a wrong call the called and the true pair differ only in nodes that the COSIGT mask removes, so both pairs get the same score.
SYNG has the calls after the label correction of impg PR 471 in the three tests with the HGSVC panel. `causes/results/where.tsv` has the haplotypes with QV > 33 of the five programs in each region of the nine tests (2,751 rows, the sums equal the table of the nine tests in 54 of 54 cells).

Where, against Locityper 1.8.2 (a negative number means that impg has more):

| test | program | haplotypes that Locityper has more | regions worse | regions better | regions equal | half of the loss is in | worst regions |
|---|---|---|---|---|---|---|---|
| CMRG, 38 people | FastGA | 951 | 162 | 25 | 139 | 25 | ORC6 42, FLAD1 32, DSPP 31, SH2B1 28, CYP4F3 27 |
| CMRG, 38 people | wfmash | 911 | 152 | 29 | 145 | 24 | ORC6 42, FLAD1 32, DSPP 31, SH2B1 28, CYP4F3 27 |
| CMRG, 38 people | SYNG | 660 | 145 | 29 | 152 | 18 | GPIHBP1 37, MUC2 37, GALR1 34, TCF3 31, P2RX5 29 |
| CMRG, 63 people | FastGA | 1,440 | 159 | 66 | 101 | 22 | ORC6 83, PHKG2 67, HBM 66, MPG 59, SLC22A12 49 |
| CMRG, 63 people | wfmash | 1,456 | 162 | 67 | 97 | 23 | ORC6 83, MPG 67, PHKG2 67, HBM 55, SLC22A12 48 |
| CMRG, 63 people | SYNG | 1,087 | 173 | 58 | 95 | 22 | GCSH 62, GALR1 53, SLC6A3 50, MUC2 42, TCF3 41 |
| CMRG, 34 new people | FastGA | 818 | 175 | 71 | 80 | 32 | ORC6 43, PHKG2 32, COX14 24, P2RX2 23, HBM 23 |
| CMRG, 34 new people | wfmash | 815 | 174 | 68 | 84 | 31 | ORC6 43, PHKG2 32, P2RX2 24, COX14 24, DSPP 21 |
| CMRG, 34 new people | SYNG | 431 | 155 | 81 | 90 | 32 | GCSH 28, INPP5E 16, ESRRA 13, MOGS 13, ORC6 13 |
| SV, 63 people | FastGA | -243 | 19 | 43 | 203 | 3 | USP14 37, C1QTNF3 22, POTEH 12, CLEC18B 11, TRIM49C 10 |
| SV, 63 people | wfmash | -198 | 16 | 43 | 206 | 1 | USP14 99, C1QTNF3 22, POTEH 13, CLEC18B 13, TRIM49C 10 |
| SV, 63 people | SYNG | -304 | 37 | 39 | 189 | 8 | CAPN8 8, POTEH 7, RGPD1 7, COMMD10 4, RAG1 3 |
| SV, 38 people | FastGA | -98 | 19 | 20 | 226 | 1 | USP14 65, CLEC18B 21, POTEH 17, TRIM49C 5, WASHC2C 3 |
| SV, 38 people | wfmash | -173 | 15 | 20 | 230 | 2 | CLEC18B 21, POTEH 17, TRIM49C 5, WASHC2C 2, MGAM 1 |
| SV, 38 people | SYNG | -165 | 26 | 22 | 217 | 4 | POTEH 10, LILRA6 9, RAG1 5, RGPD1 5, THEG 3 |
| SV, 57 new people | FastGA | -45 | 75 | 108 | 82 | 12 | USP14 41, ANKRD30B 10, RYR1 9, ZNF675 6, RGPD1 6 |
| SV, 57 new people | wfmash | -93 | 75 | 108 | 82 | 17 | ANKRD30B 10, RYR1 9, MLXIPL 6, CLEC18B 6, RGPD1 5 |
| SV, 57 new people | SYNG | -139 | 72 | 121 | 72 | 18 | POTEA 8, ANKRD30B 8, MTX1 8, CLEC18A 6, SESTD1 5 |

FastGA, wfmash and COSIGT lose most of their haplotypes in CMRG regions under 30 kb: 83%, 84% and 77% of those that Locityper has more (38 people, `second-reader/small.py`). Under 12 kb (41 regions) they lose 10.7, 10.6 and 10.8 of 100 haplotypes, which is 35%, 36% and 31% of the total. From 12 to 30 kb (115 regions) they lose 5.2, 5.0 and 5.7 of 100, which is 48%, 48% and 46%. Under 12 kb QV > 33 is FastGA 86.2%, wfmash 86.2%, COSIGT 86.1%, SYNG 94.3%, Locityper 96.8% (`exact.py`). On the SV regions every impg input has more good haplotypes than Locityper and COSIGT.
The mask explains the short regions. With FastGA (38 people) the called and the true pair differ only in masked nodes in 318 of 343 wrong sample-regions under 12 kb, 469 of 581 from 12 to 30 kb, 110 of 209 from 30 to 100 kb and 8 of 74 above. The wrong calls that the mask does not explain are 1.6, 2.6, 2.2 and 3.3% of all sample-regions (`maskall.tsv` on lambda01, by region length).

Why, count of the wrong sample-regions with a call (`mxsum.py`). "Masked nodes only": the called and the true pair differ in no unmasked node that has a weight (in 10 of these sample-regions they differ in unmasked nodes that every sequence of the panel has, and these have weight 0). "Reads missing": under half of the expected reads on the copies that only the true pair has. "Extra reads": at least half of the expected reads on the copies that only the called pair has. "Reads favour the true pair": neither of the two (in 59 of these 1,562 sample-regions no copy with expected reads tells the pairs apart). "Other": no candidate in the panel, equal pairs, or only nodes with weight 0 (1 of SYNG):

| test | program | wrong | masked nodes only | reads missing | reads missing and extra reads | extra reads | reads favour the true pair | other |
|---|---|---|---|---|---|---|---|---|
| CMRG, 38 people | FastGA | 1,207 | 905 | 142 | 50 | 67 | 42 | 1 |
| CMRG, 38 people | wfmash | 1,181 | 901 | 132 | 50 | 59 | 39 | 0 |
| CMRG, 38 people | SYNG | 996 | 15 | 808 | 72 | 22 | 67 | 12 |
| CMRG, 63 people | FastGA | 2,407 | 1,363 | 346 | 137 | 312 | 240 | 9 |
| CMRG, 63 people | wfmash | 2,422 | 1,387 | 331 | 138 | 359 | 206 | 1 |
| CMRG, 63 people | SYNG | 2,173 | 23 | 1,593 | 170 | 150 | 200 | 37 |
| CMRG, 34 new people | FastGA | 2,074 | 450 | 218 | 1,016 | 242 | 146 | 2 |
| CMRG, 34 new people | wfmash | 2,073 | 462 | 193 | 1,038 | 262 | 118 | 0 |
| CMRG, 34 new people | SYNG | 1,810 | 10 | 836 | 662 | 123 | 153 | 26 |
| SV, 63 people | FastGA | 237 | 2 | 115 | 48 | 54 | 18 | 0 |
| SV, 63 people | wfmash | 245 | 3 | 91 | 50 | 82 | 19 | 0 |
| SV, 63 people | SYNG | 186 | 0 | 110 | 45 | 2 | 22 | 7 |
| SV, 38 people | FastGA | 144 | 1 | 45 | 40 | 44 | 14 | 0 |
| SV, 38 people | wfmash | 96 | 1 | 37 | 42 | 9 | 7 | 0 |
| SV, 38 people | SYNG | 106 | 0 | 43 | 30 | 16 | 17 | 0 |
| SV, 57 new people | FastGA | 1,318 | 1 | 93 | 937 | 193 | 94 | 0 |
| SV, 57 new people | wfmash | 1,287 | 1 | 86 | 951 | 154 | 95 | 0 |
| SV, 57 new people | SYNG | 1,254 | 0 | 452 | 674 | 63 | 65 | 0 |

Control without the bias of the call (`near.py`, `nearsum.py`): for every sample-region, right or wrong, we count the reads on what tells the true haplotypes apart from the most similar other haplotype of the panel. Sample-regions with under half of the expected reads:

| test | FastGA wrong | FastGA right | wfmash wrong | wfmash right | SYNG wrong | SYNG right |
|---|---|---|---|---|---|---|
| CMRG, 38 people | 78 of 1,206 (6.5%) | 138 of 11,117 (1.2%) | 80 of 1,178 (6.8%) | 146 of 11,143 (1.3%) | 546 of 986 (55.4%) | 1,024 of 11,328 (9.0%) |
| CMRG, 63 people | 173 of 2,403 (7.2%) | 383 of 17,261 (2.2%) | 180 of 2,422 (7.4%) | 386 of 17,247 (2.2%) | 1,114 of 2,147 (51.9%) | 2,727 of 17,491 (15.6%) |
| CMRG, 34 new people | 487 of 2,071 (23.5%) | 1,509 of 8,950 (16.9%) | 491 of 2,073 (23.7%) | 1,535 of 8,952 (17.1%) | 910 of 1,781 (51.1%) | 3,244 of 9,183 (35.3%) |
| SV, 63 people | 41 of 237 (17.3%) | 55 of 14,834 (0.4%) | 32 of 245 (13.1%) | 53 of 14,826 (0.4%) | 67 of 180 (37.2%) | 1,020 of 14,884 (6.9%) |
| SV, 38 people | 17 of 144 (11.8%) | 21 of 9,838 (0.2%) | 11 of 96 (11.5%) | 23 of 9,886 (0.2%) | 30 of 106 (28.3%) | 254 of 9,876 (2.6%) |
| SV, 57 new people | 368 of 1,318 (27.9%) | 2,329 of 12,315 (18.9%) | 351 of 1,287 (27.3%) | 2,317 of 12,346 (18.8%) | 594 of 1,253 (47.4%) | 4,020 of 12,376 (32.5%) |

What we measured on each cause:

- **Mask (FastGA, wfmash, COSIGT).** On the CMRG regions of the 38 people it explains 905 of 1,207 (FastGA), 901 of 1,181 (wfmash) and 844 of 1,335 (COSIGT) wrong sample-regions, on the 63 people 1,363 of 2,407, 1,387 of 2,422 and 1,122 of 3,044, on the SV regions 3 at most (FastGA, wfmash). In these errors the reads do not miss (30 of 905 have under half). Without the mask the calls are worse: with the nodes only and the 38 people, 22,733 against 23,211 haplotypes with QV > 33 (FastGA) and 22,642 against 23,255 (wfmash).
- **Equal scores: the masked nodes can break the tie (FastGA, wfmash, COSIGT).** Pairs that differ only in masked nodes get the same score, and impg, as COSIGT, then takes the first pair by name. Example: in ORC6 between 2,990 and 3,015 of the 3,081 pairs lie in groups of equal score, and FastGA, wfmash and COSIGT call HG00438#2 wrongly for 22 of the 38 people. We ordered the pairs of equal score by the cosine over all nodes. This gives more good haplotypes in every CMRG test and changes the SV tests by 4 at most (table below). The new pair is often another one in right calls too (2,216 of 11,117 with FastGA and the 38 people), but only 151 of these lose a haplotype, and 568 of the 905 wrong calls of this class gain one. On 2026-12-26 we had dropped this order because it moved 10.6 to 32.7% of the right calls (`tieall.py`), without the QV of the new pairs. That was wrong. impg does not have this order yet, `experiments/genotype-above-2x` tests it with all the features.
- **Very long sequences (FastGA, wfmash, counts of the 63 people).** HG00512#2 has 151,547 bases in the 10 kb region of MPG and 157,105 in the 15 kb region of HBM, and NA18989#2 has 113,806 in the 32 kb region of FCGR2B. Their extra part collects reads of other places: a median of 91 to 95% of the signal in MPG and HBM and 66% in FCGR2B (wfmash) lies on nodes that only the very long sequences have. The rarity weights raise them. FastGA calls a sequence over twice the median length wrongly 118 times in 178 (114 are HG00512#2), wfmash 182 in 245 (119 are HG00512#2 and 60 NA18989#2), Locityper 96 in 162, COSIGT 1 in 61, SYNG 1 in 65. With the 38 people the counts are 18 in 69, 1 in 50, 53 in 105, 1 in 51 and 0 in 52. Without these sequences among the candidates FastGA has 76 good haplotypes in place of 44 of 122 in MPG and 87 in place of 33 of 120 in HBM (`lenout.py`, `longwhy.py`, `longidf.py`, `second-reader/fcgr.py`, `second-reader/longdrop.py`).
- **USP14 (FastGA, wfmash, SV regions).** Eight nodes of 1 or 2 bases in a beta satellite get far more reads than the rest: 79 to 133 times the normal depth and 57% of the signal with FastGA and the 38 people, 95 to 114 times and 64% with wfmash and the 63 people, 39% of the signal with FastGA and the 63 people (`usp.py`, `usp2.py`). Good haplotypes there with the 38 and with the 63 people: FastGA 11 of 76 and 83 of 120, wfmash 75 and 21, COSIGT 13 and 55, SYNG 76 and 119, Locityper 76 and 120. A limit of 1.5 times the expected reads per node repairs USP14 for the people in the panel (FastGA 38 of 38 and 32 of 34 wrong calls, wfmash 57 of 59), but not for the new people (FastGA 9 of 35, and 10 right calls lose the first place). On the CMRG tests at 30X it repairs 5 to 12 wrong calls and moves 2 to 40 right ones, at 1X 246 and 395 with FastGA (`capall.py`, `second-reader/ev_cap.py`), so we did not add it.
- **Reads that miss (SYNG).** A read counts for a syncmer only if it has its 63 bases without a difference. We took the 1,590 wrong sample-regions of the 63 people where the syncmers that only the true pair has get under half of the expected reads (rule of `drop.py`). Of the 2,085,328 syncmers of their true pairs, 278,896 (13.4%) have under half of the expected reads. On these SYNG counts 0.24 of the expected and a direct count of the exact 63 bases gives 0.24, on the others both give 1.08, so SYNG drops no read. Reads with 1 to 6 differences bring at least 63.3% of these syncmers over half of the expected (`exactreads.py` finds a read with differences only if it shares 21 exact bases with the syncmer). These reads are 1.47 times the expected number, so a part of them comes from other copies or other places of the genome. GC content alone does not explain it: syncmers with 80 to 90% GC get 0.96 of the expected reads in the right and 0.57 in the wrong sample-regions (`gcnode.py`).
- **SYNG errors with enough reads on the nearest haplotype.** 440 (38 people) and 1,033 (63 people) wrong sample-regions remain. Their people have more of the weight on syncmers with under half of the expected reads than the right people of the same region: a median of 27.1% against 19.6% (38 people, mean rank 0.657) and 27.2% against 19.6% (63 people, 0.649), where 0.5 means no difference. For syncmers without any read the ranks are 0.539 and 0.556 (`rest.py`, `lowsum.py`).

Haplotypes with QV > 33 when the cosine over all nodes orders the pairs of equal score (nodes only, `second-reader/ruletest.py`, `second-reader/rulesum.py`, `results/tie-rule.txt`). "Today" is the present rule of impg with the nodes only. The stored calls also use the pairs of neighbouring nodes and have 23,239, 36,512 and 13,629 with FastGA on the three CMRG tests at 30X:

| test | FastGA today | FastGA, new order | wfmash today | wfmash, new order | Locityper 1.8.2 | COSIGT |
|---|---|---|---|---|---|---|
| CMRG, 38 people, 1X (24,648) | 20,384 | 20,498 | 20,476 | 20,577 | 17,154 | 19,605 |
| CMRG, 38 people, 2X (24,648) | 21,845 | 22,020 | not run | not run | 21,130 | 21,369 |
| CMRG, 38 people, 5X (24,648) | 22,720 | 23,048 | not run | not run | 23,414 | 22,526 |
| CMRG, 38 people, 30X (24,648) | 23,211 | 23,691 | 23,255 | 23,728 | 24,190 | 23,113 |
| CMRG, 63 people, 30X (39,338) | 36,355 | 36,902 | 36,348 | 36,952 | 37,952 | 35,778 |
| CMRG, 34 new people, 30X (22,050) | 13,564 | 13,814 | 13,566 | 13,808 | 14,447 | 13,435 |
| SV, 38 people, 30X (19,964) | 19,762 | 19,763 | not run | not run | 19,688 | 19,600 |
| SV, 63 people, 30X (30,142) | 29,811 | 29,811 | not run | not run | 29,644 | 29,213 |
| SV, 57 new people, 30X (27,266) | 11,436 | 11,440 | not run | not run | 11,384 | 11,342 |

**Why the reads miss (SYNG, `causes/whyreads-check/run.sh`, `causes/results/whyreads.check.txt`).**
We asked why the reads of a person lack the exact 63 bases of syncmers (the pieces of 63 bases that SYNG takes from every sequence) that the person's own haplotypes have.
We took the class "reads missing", which is 2,871 of the 3,461 wrong SYNG calls of the four tests with people in the panel (880 in cmrg-hprc, 1,763 in cmrg-hgsvc, 73 in sv-hprc, 155 in sv-hgsvc, HG00514 left out).
One reader gave every missing read a cause from alignments (`causes/whyreads_run.sh`, `causes/results/whyreads.split.tsv`), and a second reader counted the numbers again with own scripts.
The numbers below come from the second reader, except where we name the first.
We expect for every syncmer the reads per copy of the sample-region times its copies in the true pair, and we call a syncmer low when SYNG has under half of its expected reads.
The missing reads are the expected minus the counted reads, summed over the low syncmers that the true pair has more often than the called pair.
A read that lies on several of these syncmers counts once for each, 2.4 to 4.4 times on average.
Example: in the region of MUC2 (chr11_1074875_1110511) the true pair of HG00741 has 132 syncmers more often than the called pair, we expect 4,719 reads on them and SYNG has 887, and 94 of the 132 are low and miss 3,853 reads, 99.8% of these in tandem repeats.

*Where the reads miss.*
In cmrg-hprc and cmrg-hgsvc 87.7% and 85.8% of the missing reads lie in tandem repeats (at least half of the 12-mers of the 63 bases occur again within 150 bases), and 82.5% and 80.5% by the rule of the first reader.
In sv-hprc and sv-hgsvc it is 23.9% and 15.8%, and without the region of POTEH (chr22_15326560_15928214), which holds 65.8% and 78.8% of the missing reads of these two tests, it is 64.0% and 64.3%.
Over all syncmers in tandem repeats SYNG has 0.33 and 0.34 of the expected reads in the two CMRG tests, against 1.08 and 1.09 over syncmers without a special context.
Other people with the same 63 bases miss 93.4% and 92.5% as many reads at these places, so the loss belongs to the place and not to the person.
All people except NA24385 were sequenced by one centre, so this does not separate the place from the way of sequencing.
The right calls of the same regions have about as many low syncmers in the CMRG tests (181.8 per sample-region against 198.8 in the class in cmrg-hprc, 188.9 against 173.8 in cmrg-hgsvc) and fewer in the SV tests (685.8 against 1,476.3 in sv-hprc, 671.3 against 1,578.7 in sv-hgsvc).

*What the reads look like there.*
Over the low syncmers of the two CMRG tests the reads that we recruited (took from the BAM for the region) have 19.66 and 20.09 substitutions per 1,000 bases, against 2.43 and 2.95 over the other syncmers of the same people.
The rate is 30.20 and 30.90 in the second half of the read and 12.68 and 12.93 in the first half.
It is higher over the low syncmers that tell the pairs apart than over the other syncmers in 38 of 38 and 63 of 63 people.
The right calls of the same regions have the same rates (18.11 against 2.36 and 19.01 against 2.94).
For 7.0% and 7.8% of the missing reads (9.9% and 11.3% by the first reader) the DNA fragment is shorter than the read, so the read ends in the adapter before the 63 bases are complete.

*Where the missing reads are.*
We divided them into three groups, reads that are nowhere in the whole read set of the person, reads that exist but that we did not recruit, and recruited reads with differences.
The first reader used alignments, and the second counted k-mers of 21, 31 and 63 bases that the person's assembly has only in low syncmers of the region (`chk_strict.py`).

| test | in no read, alignments | in no read, k-mers | not recruited, alignments | not recruited, k-mers | recruited with differences, alignments | recruited with differences, k-mers |
|---|---|---|---|---|---|---|
| CMRG, 38 people | 40.7% | 53.9% | 12.7% | 16.1% | 46.6% | 30.0% |
| CMRG, 63 people | 35.5% | 50.2% | 11.5% | 15.5% | 53.0% | 34.3% |
| SV, 38 people | 29.6% | 23.5% | 50.6% | 63.7% | 19.8% | 12.8% |
| SV, 63 people | 30.8% | 11.0% | 53.1% | 75.8% | 16.2% | 13.2% |

In the CMRG tests the reads that we did not recruit are the smallest group by both methods, and the order of the other two groups depends on the method, so we do not know it.
In the SV tests they are the largest group by both methods, and POTEH alone has 89.6% and 95.2% of them (k-mers).
Without POTEH they are 19.5% and 16.9% of the missing reads (k-mers).
Of the 21-mers that we did not recruit 88.6 to 95.9% stand in reads that the aligner put at another place of GRCh38.

*What repairs the calls.*
A complete recruitment is not enough, because with the exact counts of the whole read set 307 of the 2,871 calls are right, and at POTEH 10 of 71.
When we fill up the missing reads 2,667 of the 2,871 calls are right, against 146 when we put as many reads on other syncmers of the true pair.
This is an upper limit, because after the same fill a random wrong pair of the panel is first in 48.8% of the sample-regions and the best scored other pair in 64.9%, against 91.0% for the true pair.
At POTEH 20 of 71 calls are right after the fill.

*The other programs on these calls.*
FastGA has 1,631 of the 2,871 calls right, wfmash 1,641, COSIGT 1,548 and Locityper 1,995, but this set contains only wrong calls of SYNG.
Over all sample-regions of the CMRG tests SYNG has more right calls than FastGA, wfmash and COSIGT (11,328 against 11,117, 11,143 and 10,989 of 12,324 in cmrg-hprc, 17,494 against 17,260, 17,245 and 16,623 of 19,667 in cmrg-hgsvc).
The mask is one reason why these three have more of the 2,871 calls right.
In the CMRG tests 93.3 to 95.3% of the low syncmers that tell the pairs apart lie on nodes that they mask, against 33.1 to 54.5% of the other syncmers that tell the pairs apart.
With the FastGA mask SYNG has 1,506 of the 2,871 right, and with a random mask of the same size 335.
When we score the graphs again without their mask, FastGA has 1,177 instead of 1,564 right of 2,785, and COSIGT 410 instead of 1,425 of 2,648.
With the mask the reads with differences change little (FastGA 1,523 right with exact reads only and 1,566 with all reads, COSIGT 1,349 and 1,425), and without the mask they change more (FastGA 655 and 1,097, COSIGT 138 and 410).
The mask is no gain for SYNG, because over every scored sample-region SYNG has 10,853 instead of 11,325 right of 12,324 in cmrg-hprc and 16,627 instead of 17,503 of 19,667 in cmrg-hgsvc, and with a random mask of the same size 10,963 and 16,975.
We do not know why Locityper has more of these calls right.
Whole reads favour the true pair in 2,287 of 2,785 sample-regions, but the exact reads of SYNG favour it too in 2,282 of 2,871 when a missing read does not count against a pair.
With such a score SYNG has 1,795 of the 2,871 right, but over every scored sample-region 10,571 instead of 11,325 of 12,324 in cmrg-hprc and 16,337 instead of 17,503 of 19,667 in cmrg-hgsvc.
In cmrg-hprc Locityper has 620 of the 880 right with read alignments only, 74 with read depth only and 690 with both.

*New people.*
For the 34 and 57 new people 52.3% and 76.4% of the missing reads lie on copies that the person's own two sequences do not have, because the true pair is there only the best pair of the panel.
The right calls have more of them (69.9% and 84.5%), so this does not tell wrong from right calls.

*Unknown.*
We do not know why the sequencing fails in tandem repeats.
We do not know how the missing reads of the CMRG tests divide between reads that do not exist and reads with many differences.
We do not know whether the assemblies have too many copies there, and only for the two people with an assembly of the HPRC and one of the HGSVC (HG00733 and HG02818) we could compare them, with 246,786 and 246,507 copies in cmrg-hprc and 316,152 and 316,119 in cmrg-hgsvc.
We do not know which part of Locityper makes the difference.
We do not know why 204 of the 2,871 calls stay wrong after the fill, 51 of them at POTEH.

**Magnets (2026-12-27).** We call a panel sequence a magnet when a program calls it wrongly in at least 3 people of a region, and we measured on the six 30X tests why it wins over the true sequences (`causes/magnets/go.sh`, second reading `causes/magnets-check.py`, tables `causes/results/magnets.*`).
The true pair is the two sequences of the person, or for a new person the two panel sequences with the highest QV, and the expected reads are the copies in the true pair times the depth.
Wrong haplotypes on a magnet are 2,529 of 7,161 with SYNG, 3,879 of 8,427 with FastGA, 3,827 of 8,320 with wfmash, 4,856 of 10,416 with COSIGT and 1,214 of 5,609 with Locityper, and 291, 405, 405, 518 and 134 when we place the wrong calls at random (1,000 permutations).
The magnets attract other people too: the 63 people of cmrg-hgsvc and the 34 new people of cmrg-new have the same panel and no person in common, and 410 of 884 wrong SYNG haplotypes and 775 of 1,455 wrong FastGA haplotypes of the new people fall on a magnet of the 63 people (21 and 37 by chance).
SYNG: in 1,830 of the 2,529 (72%) the true pair wins when we give the expected reads to the syncmers (the 63-mers that SYNG counts) that the true pair has more often than the called pair and that have under half of them.
The right people of the same regions miss these reads too: these syncmers have 0.18 of the expected reads in the wrong people and 0.27 in the right people, and the other syncmers that the true pair has more often have 1.00 and 1.00 (medians of the magnets).
With only the reads of the other people of the region we predict the same magnet for 1,549 of 2,525 wrong SYNG haplotypes (61%, 78 when we shuffle them), so for the other 39% we do not know if the error belongs to the region or to the person.
PKN3 (SYNG, 63 people): most panel sequences have a run of one base (median 43 bases) that gets 0.35 of the expected reads in the 27 wrong people and 0.46 in the 36 right people, the two magnets have runs of 21 and 23 bases, and with the expected reads on this stretch 27 of 27 wrong calls become right and 2 of 36 right calls become wrong.
A short run alone does not make a magnet: NA20847#2 has the same run of 21 bases as the magnet HG01457#2, and it gets 1 wrong haplotype and HG01457#2 gets 12.
DRD4 (SYNG, 59 people): the two magnets have the lowest weight of all panel sequences on a GC-rich tandem repeat that gets 0.61 of the expected reads in the 20 wrong people and 0.63 in the 39 right people, and with the expected reads there 18 of 20 wrong calls become right and no right call becomes wrong.
The length of the repeat does not explain the magnet: HG00864#2 has 2,516 bases and gets 13 wrong haplotypes, HG03065#1 has 2,232 bases and gets 1.
GCSH (SYNG, 63 people): the magnet has one syncmer that is nearly only A, a median of 1,202 reads per person match it (10 expected per copy), their mates lie all over GRCh38, and without this syncmer 60 of 60 wrong calls become right and 1 of 3 right calls becomes wrong.
FastGA and wfmash: in 2,233 of 3,879 (58%) and 2,252 of 3,827 (59%) a right pair has the same score as the called pair, because the mask hides the nodes that tell them apart, and impg takes the first name.
Of the right FastGA calls only 5% (3,452 of 74,361) have a wrong pair at the same score.
ORC6 (FastGA, wfmash, COSIGT, 59 people): the mask leaves 28 groups of equal score for 98 different sequences, and with the masked nodes at their expected reads 54 of 54 wrong FastGA calls become right and none of the 5 right calls becomes wrong.
With a random name instead of the first, the wrong FastGA haplotypes on magnets of the CMRG tests fall from 3,375 to about 1,400, and all wrong FastGA haplotypes only from 6,594 to about 6,540.
Extra reads decide in 759 (FastGA) and 773 haplotypes (wfmash), 530 and 576 of them in the CMRG tests.
In 220 and 259 of these most of the extra reads cross an end of the region on GRCh38 or lie outside of it: the true sequences stop there and the magnet goes on, for example HG00512#2 with 151,547 bases in the 10 kb region of MPG.
In 200 and 209 most of the extra reads are clipped, and the clipped parts are sequencing errors: 51% and 52% of their bases have a quality under 20 (13% and 14% in the aligned parts), and two or more other reads of the person have only 9% and 8% of their 21-mers (78% in the aligned parts).
In USP14 (132 and 97 haplotypes) reads of a satellite repeat pile up on 7 kb of GRCh38 and fit no panel sequence.
SYNG calls GRCh38 wrongly 334 times and CHM13 174 times (78 expected for each), and the difference comes from two regions, POTEH (101 and 0) and CBS (61 and 0).
There the reads that the true sequences miss lie elsewhere on GRCh38 (0.70 and 0.50 of the expected reads, 0.01 for the other magnets), and we lose them because we recruit the reads by their place on GRCh38.
We do not know why FastGA and wfmash call GRCh38 wrongly 330 and 313 times (CHM13 72 and 71).
New people: in 325 (SYNG), 375 (FastGA) and 364 haplotypes (wfmash) the magnet beats the best panel sequences also with error-free reads of the person's own two sequences, so our score and the edit distance do not choose the same sequence.
With these tests we find no cause for 5 (SYNG), 106 (FastGA), 69 (wfmash) and 126 haplotypes (COSIGT).

The scripts read the calls and the reads on lambda01 (`/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new`), the `go-*.sh` files hold the commands.

### How often known limits of the genotyping code cause a wrong call (2026-12-26, `causes/syngcls.py`)

Question: a review of the genotyping code found haplotypes that are dropped before the scoring and differences between haplotypes that get no weight. How many wrong calls on the human data can come from them?
Example: a haplotype whose region has a tandem duplication longer than half of the region is dropped before the scoring, so impg cannot call it.
We counted the 6,525 wrong sample-regions of SYNG with a call in the six 30X tests (3 more have no call, 2 of the 63 people and 1 of the 34 new people in chr11_65589416_65599628) (`causes/results/syngcls.*.txt`):

| test | wrong | true haplotype dropped before the scoring | the pairs differ only in masked nodes | the pairs differ only in nodes with weight 0 |
|---|---|---|---|---|
| CMRG, 38 people | 996 | 9 | 15 | 1 |
| CMRG, 63 people | 2,173 | 22 | 23 | 0 |
| CMRG, 34 new people | 1,810 | 18 | 10 | 0 |
| SV, 63 people | 186 | 6 | 0 | 0 |
| SV, 38 people | 106 | 0 | 0 | 0 |
| SV, 57 new people | 1,254 | 0 | 0 | 0 |
| sum | 6,525 | 55 | 48 | 1 |

The three columns together are 104 of 6,525 wrong sample-regions (1.6%). Not measured: which filter drops the 55 haplotypes.

### Less strict mask of the shared syncmers in SYNG (2026-12-26, `causes/go-ratio.sh`, `causes/go-ratio64.sh`, `causes/ratiocmp.py`)

Question: the default leaves out of the score every syncmer that the panel also has outside of the region. Is it better to keep those that are mostly inside?
Example: with ratio 0.2 a syncmer with 100 copies in the region and 15 outside is scored, with ratio 0 (the default) it is not.
Trial option `--max-outside-ratio` on the local branch `try/genotype-outside-ratio` (c07c919, not in impg). Haplotypes with QV > 33:

| test | ratio 0 | 0.05 | 0.2 | 0.5 | 1 |
|---|---|---|---|---|---|
| CMRG, 34 new people (22,050), used to choose the ratio | 14,016 | 14,087 | 14,102 | 14,086 | 14,096 |
| CMRG, 63 people (39,338), holdout | 36,865 | | 36,919 | | |
| SV, 63 people (30,142), holdout | 29,948 | | 29,917 | | |

The two holdouts disagree: 54 haplotypes more on the CMRG regions (234 sample-regions better, 184 worse), 31 fewer on the SV regions (19 better, 46 worse, GOLGA6L4 alone loses 25). The default stays at ratio 0.

## Why Locityper passes impg above 2X (user 2026-12-26, `120-locityper-signals.sh`)

Question: Locityper 1.8.2 has fewer good haplotypes than impg at 1X and 2X and more at 5X and 30X. Which part of its score makes the difference?
Locityper adds two signals. Read alignments say how well each read fits one of the two haplotypes of a pair. Read depth says whether each window of 100 bases of the pair holds the expected number of reads.
With the default (`--skew 0.85`) the read depth weighs 1.85 and the alignments 0.15, so 12 times less (`src/model/assgn.rs` of v1.8.2).
We ran Locityper again on the same reads with alignments only (`--skew -0.999`) and with read depth only (`--skew 0.999`): 38 people, 326 CMRG regions, 304 runs, 326 regions called in each.

Haplotypes with QV > 33 of 24,648. The last two columns come from the distribution that Locityper fits to each person and logs (reads whose middle lies in a window of 100 bases, GC content 40%, median of the 38 people): the mean for one haplotype, and the share of windows of a right haplotype that get no read by chance.

| depth | Locityper, default | alignments only | read depth only | impg FastGA | reads in a window | windows without reads |
|---|---|---|---|---|---|---|
| 1X | 17,154 (69.60%) | 20,481 (83.09%) | 785 (3.18%) | 20,516 (83.24%) | 0.40 | 67% |
| 2X | 21,130 (85.73%) | 21,812 (88.49%) | 1,049 (4.26%) | 21,932 (88.98%) | 0.81 | 45% |
| 5X | 23,414 (94.99%) | 22,769 (92.38%) | 1,862 (7.55%) | 22,789 (92.46%) | 2.05 | 13% |
| 30X | 24,190 (98.14%) | 23,327 (94.64%) | 12,100 (49.09%) | 23,239 (94.28%) | 12.39 | 0.002% |

The read depth makes the difference. With alignments only Locityper and FastGA differ by 35, 120, 20 and 88 haplotypes. The read depth takes 3,327 haplotypes away at 1X and 682 at 2X, and adds 645 at 5X and 863 at 30X.
The direction is the same in 38 of 38 people at 1X, 5X and 30X and in 31 of 38 at 2X. `causes/results/locityper-signals.txt` has the counts by region length.
The COSIGT paper (https://doi.org/10.1186/s13059-026-04242-4) says that likelihood models based on alignments lose accuracy with few reads. In our runs the alignments alone keep 83.09% at 1X (COSIGT 79.54%), and the loss comes from the read depth.

- **Why the read depth hurts at 1X and 2X.** At 1X 67 of 100 windows of a right haplotype are empty by chance, and an empty window looks like sequence that the person does not have. In the 3,892 sample-regions that the read depth spoils at 1X, the called pair is over 100 bases shorter than the true pair in 1,940 and longer in 300 (`causes/locwhy.py`). In 3,313 of the 3,373 where alignments only have both haplotypes right, the true pair has 31-mers that the called pair lacks (`causes/lockmer.py`). There the reads contradict the call, but they weigh 12 times less.
- **Why it helps at 5X and 30X.** At 30X it repairs 935 sample-regions and spoils 85. In 707 of the 910 where the default has both haplotypes right, the pair called with alignments only holds every 31-mer of the true pair. In 697 of them it also has 31-mers that the person does not have (median 493 over the 910), in 10 only another number of copies. All the reads fit this wrong pair, and only the lack of reads on the additional sequence shows the error.

Where impg stays behind: haplotypes that Locityper has right and FastGA not, and the reverse (`causes/locsig.py`):

| depth | Locityper run | Locityper right, FastGA wrong | of which the COSIGT mask hides the true pair | FastGA right, Locityper wrong |
|---|---|---|---|---|
| 1X | default | 1,485 | 147 | 4,847 |
| 2X | default | 1,432 | 330 | 2,234 |
| 5X | default | 1,273 | 579 | 648 |
| 30X | default | 1,141 | 889 | 190 |
| 30X | alignments only | 1,054 | 831 | 966 |

So two facts make the lead at 30X. The read depth removes errors of Locityper (966 to 190), and the mask keeps errors of impg.
More reads do not help under the mask: the wrong sample-regions of FastGA with the true pair hidden by the mask are 389, 570, 753 and 905 at 1X, 2X, 5X and 30X, the others 3,105, 1,769, 848 and 302 (`causes/results/mxsum.txt`).
wfmash gives the same picture (911 behind at 30X, 48 with alignments only). SYNG is 660 behind the default and 203 ahead of alignments only.
impg counts reads too, on each node of the graph, and compares the whole region at once. Not measured: whether this is the reason why few reads hurt it less.

## One genotyping command against the two old ones (user 2026-12-26, `114-one-command.sh`, `115-topk.sh`, `116-syng-equal.sh`)

Question: impg had `impg genotype cos` for a graph and `impg genotype-infer` for a SYNG index. Does one command `impg genotype` give the same calls?
Same inputs, 5 pilot people, 326 CMRG regions, 30X, old program impg e311b66.

- FastGA graphs, scored by nodes and by edges: 3,260 of 3,260 tables equal. wfmash graphs: 3,260 of 3,260.
- SYNG, best 200 candidates in both: 1,630 of 1,630 calls equal, 5,659 s with the old and 5,605 s with the new command (110 runs, tux06).
- The final code, after four reviewers, gives the same: 6,520 of 6,520 tables on the graphs, 1,630 of 1,630 calls with SYNG (`118-syng-equal-final.sh`, lambda01) and 6,849 of 6,849 windows on 12 yeast haplotypes.
- The new command scores all the candidates. Only 1 CMRG and 4 SV regions have more than 200. On the 64 people 0 of 320 haplotype pairs change, median time 37.14 against 37.84 s in the slowest region of chr11.

## Do the older bugs of `impg genotype` change the human calls? (2026-12-27, `122-old-bugs.sh`, `123-old-bugs-count.py`)

We ran the 38 people on the 326 CMRG regions at 30X with SYNG again, with impg main 5816381 and with the same code plus our tested fixes of the older genotyping bugs (branch `try/genotype-old-bugs`, not in impg).
The calls of main are byte for byte the stored ones in 836 of 836 files.
With the fixes 25 of 12,324 sample-regions get another pair of haplotypes: 7 become better, 2 become worse, and the haplotypes with QV above 33 go from 23,530 to 23,536 of 24,648.
A node weight of 1 + ln(H/n) in place of ln(H/n) gives 22,440, so we dropped it.
The read packs are those of the older `impg map`, so this run does not test the fix that counts every occurrence of a node in a read.

## SYNG with shorter syncmers on the human regions (user 2026-12-26, `113-syng-length.sh`)

Question: a read counts for a syncmer only if it holds all its bases without a difference. Do syncmers of 41 or 31 bases give more right calls than the default 63?
The 5 pilot people, 326 CMRG regions, 30X, impg 9d150ec, smer length 8. Only `impg syng --syncmer-length` changes, `impg map` and `impg genotype-infer` read the length from the index.
Calls and scores in `/moosefs/guarracino/impg-paper/genotype-human-syng-length/`, the calls with 63 are those of the 38-person run.
On yeast, 31 bases helped one strain and hurt another (`experiments/syncmer-k/README.md`).

| Syncmer length | haplotypes with QV > 33 of 3,246 | sample-regions better / worse than with 63 | sign test p | syncmers left out of the cosine, median of the 326 regions |
|---|---|---|---|---|
| 63 bases (default) | 3,082 (94.9%) | | | 2.4% |
| 41 bases | 3,065 (94.4%) | 43 / 57 | 0.19 | 7.8% |
| 31 bases | 3,035 (93.5%) | 52 / 89 | 0.002 | 12.5% |

The default stays at 63. Same people and regions: COSIGT 3,110, FastGA 3,127, wfmash 3,132, Locityper 1.8.2 3,173.

Possible cause, not shown (`117-mask-length.sh`, `causes/maskcmp.py`, `causes/results/maskcmp.txt`): a shorter syncmer is found more often outside the region too, and `impg genotype` leaves such syncmers out of the cosine.
The regions that lose haplotypes lose more syncmers in this way than the regions without a change. With 31 bases the share left out grows by 12.5 points (median of 52 regions) against 8.5 (243 regions), rank 0.60, p 0.02. With 41 bases it grows by 6.7 points (38 regions) against 4.5 (255 regions), rank 0.61, p 0.04.
This is not a proof. With 31 bases the regions that lose haplotypes already leave out more syncmers at 63 bases (3.5% against 2.4%, p 0.02). With 41 bases the regions that gain haplotypes do not differ from those that lose them (6.0 points against 6.7, p 0.51, `causes/second-reader/shorter-mask.py`).
We also scored the calls of one person without this mask (HG00438, 646 haplotypes, nodes only, `causes/second-reader/keep1.py`): 596 good haplotypes against 610 with the mask at 63 bases, 522 against 608 at 41 and 388 against 601 at 31. Of the regions that lose against 63 bases, 6 of 12 (41 bases) and 1 of 19 (31 bases) are right again without the mask. The rest of the loss is unknown.
