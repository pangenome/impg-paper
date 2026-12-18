# genotype-human

Question: on the COSIGT human benchmark, repeated with COSIGT's own regions, samples, assemblies, alignments, reads, recruitment and scoring, how often do impg's two genotypers (the graph path and the SYNG path) call a high-quality haplotype pair, next to COSIGT's published per-sample calls?
User decision: 2026-12-12 (repeat the COSIGT benchmark exactly, impg as genotyper, published per-sample COSIGT results as comparator). Stage 1 = pilot: 5 HPRCy1 samples, all 326 CMRG regions, 30X, leave-zero-out.

Work directory: `lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human/` (scripts copied to `scripts/`).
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

## Methods compared

- `cosigt`: COSIGT's published calls for the 5 samples (`cosigt_locityper_cmrgs_hprcy1_30X.tsv.gz`), rescored by us against the truth from our own region FASTAs, to check that our inputs are COSIGT's inputs.
- `graph`: the impg graph path, `05-graph-region.sh`. impg builds the region graph from COSIGT's own minimap2 PAF and sequences (`impg query -o gfa`, sequences restricted to the contigs of COSIGT's filtered region BEDPE plus GRCh38), COSIGT's read set (mapped + kfilt-recruited reads) goes to the graph with COSIGT's commands (bwa-mem2 mem -p -h 10000 -c 500 on the graph paths, gfainject --alt-hits 10000), then `impg project --graph-contribution-model length-normalized --weight-queries` (COSIGT's `gafpack --len-scale --weight-queries`) and `impg genotype cos --graph --ploidy 2 --graph-contribution-model length-normalized --target-path` on the graph's GRCh38 path, impg main 8590983 (2026-12-12, with #418, #420, #421, #422, #424, #425, #426).
- `graph.cosigt`: a diagnostic, `05b-graph-cosigt.sh`. COSIGT's own genotyper (odgi paths, panplexity and coverage-outlier node mask, gafpack --len-scale --weight-queries, cosigt) on the same impg graph and the same GAFs as `graph`. `graph` versus `graph.cosigt` isolates the genotyper, `graph.cosigt` versus `cosigt` isolates the graph.
- `syng.old` and `syng.default`: the impg SYNG path, `06-syng.sh`. One SYNG index per chromosome (built with impg aebe6c2, the aebe6c2..8590983 changes touch no index-building code) of the 77 haplotype sequences plus GRCh38, COSIGT's reads of all regions of the chromosome mapped with `impg map`, then `impg genotype-infer --target-bed --ploidy 2 --stitch none` with the old candidate rule (`--min-span-fraction 0.8 --min-anchor-ratio 0`, kept for the paper until the #406 fix merges) and with the defaults (0.3, 0.02).

Scoring (`07-score.py`) uses COSIGT's `compute_qv` on every call.
A `graph` or `graph.cosigt` call is a path of the impg graph, which `impg query` names `contig:start-end`.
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
- `impg query --sequence-files` refuses a `.fa.gz` file next to a `.fasta.gz` file (defect 1 below), so `05-graph-region.sh` links COSIGT's GRCh38 chromosome FASTA under a `.fa.gz` name (same bytes).

## Results, pilot (5 samples, 326 CMRG regions, 30X, leave-zero-out)

Unit: one haplotype QV, as in the paper. High quality = QV > 33. 1,623 sample-regions have exactly 2 truth haplotypes (7 have 0, 1 or 3 and are not scored, as in COSIGT), so each method has 3,246 haplotype QVs. Tables: `tables/pilot.per_sample.tsv`, `tables/pilot.score.tsv` (every call), `tables/pilot.check.tsv`, `tables/pilot.pairs.tsv`.

Check of our inputs against the paper: our region FASTAs contain every haplotype name of COSIGT's published calls for the 5 samples, and our rescoring of the published calls reproduces the published QVs in 1,617 of 1,623 sample-regions (difference < 0.001). The other 6 differ only in a QV below 33 on both sides (for example HG00735 chr2_1374066_1544598: ours 3.80, published 15.24), so the high-quality counts are identical: per sample 630/646, 624/650, 621/652, 626/650, 612/648, the published numbers.

| sample | COSIGT published | impg graph | graph.cosigt (diagnostic) | impg SYNG, old rule | impg SYNG, default rule |
|---|---|---|---|---|---|
| HG00438 | 630 of 646 (97.52%) | 413 (63.93%) | 486 (75.23%) | 536 (82.97%) | 537 (83.13%) |
| HG00621 | 624 of 650 (96.00%) | 417 (64.15%) | 408 (62.77%) | 534 (82.15%) | 535 (82.31%) |
| HG00673 | 621 of 652 (95.25%) | 412 (63.19%) | 380 (58.28%) | 536 (82.21%) | 539 (82.67%) |
| HG00733 | 626 of 650 (96.31%) | 422 (64.92%) | 378 (58.15%) | 530 (81.54%) | 531 (81.69%) |
| HG00735 | 612 of 648 (94.44%) | 377 (58.18%) | 360 (55.56%) | 521 (80.40%) | 522 (80.56%) |
| all | 3,113 of 3,246 (95.90%) | 2,041 (62.88%) | 2,012 (61.98%) | 2,657 (81.85%) | 2,664 (82.07%) |

No impg call is missing: every method returned a pair for all 1,623 sample-regions.

## Where impg fails (diagnosis)

A sample-region is right when both of its QVs are > 33. Groups (`12-diagnose.py`, `tables/pilot.diag.tsv`, `tables/pilot.diag_summary.tsv`):

| impg method | impg wrong, COSIGT right | COSIGT wrong, impg right | both right | both wrong |
|---|---|---|---|---|
| graph | 710 | 23 | 792 | 98 |
| SYNG default | 392 | 47 | 1,110 | 74 |
| SYNG old | 394 | 44 | 1,108 | 77 |

For every sample-region of the first two groups, `11-diagnose.sh` rebuilt the evidence of the method and ranked every haplotype pair (graph: 3,003 or 3,081 pairs, SYNG: 3,003 to 3,081). The steps of the chain:

- Region extraction: in 318 of 326 regions the impg graph's paths are exactly the sequences of COSIGT's region FASTA (same multiset of sequences, for example 77 of 77 in chr10_101354033_101557321). In the other 8 the graph holds all of COSIGT's sequences plus extra paths (chr22_39095117_39122647: 78 COSIGT sequences, 147 graph paths, chr6_31335469_31369490: 78 and 108). Of 3,246 graph-path haplotype calls, 1 is an extra path (MUC20, HG00438, QV 2.01), so region extraction explains at most 1 graph-path failure. SYNG candidates miss a truth haplotype in 1 sample-region (KISS1, HG00673: truth contig JAHBBZ020000012.1 is not a candidate, and SYNG called JAHBBZ020000048.1 twice, QV 25.36 and 43.29).
- Read recruitment: every method uses COSIGT's own recruited reads, so recruitment cannot separate impg from COSIGT.
- Read-to-graph alignment: in the 710 graph-path failures, bwa-mem2 aligned a median of 99.28% of the reads (minimum 83.32%) to the graph's path sequences, median 10,030 reads per sample-region. Not the failing step.
- Graph: SYNG gives the truth pair and the called pair the same score in 3 sample-regions (SBK3, HG00621: truth and HG00621#2 + CHM13 both 0.915881, called QV 44.37 and 2.66, also SBK3 in HG00733 and TM4SF19 in HG00673).
- Coverage: in all 710 graph-path failures and in 388 of 392 SYNG default failures, the called pair scores higher than the truth pair on the method's own evidence. Graph path: truth pair median rank 222 (90th percentile 1,713), only 87 of 710 truth pairs in the top 10, called-minus-truth cosine median 0.0027 (90th percentile 0.0394, 231 below 0.001). COSIGT's published (right) pair ranks median 234 in the impg graph ranking. SYNG default: truth pair median rank 25 (90th percentile 681), 130 of 388 in the top 10, gap median 0.0048, COSIGT's pair median rank 27.
- Candidate choice: in no failure does the truth pair score higher than the called pair.

The graph-path failures split by genotyper, with `graph.cosigt` (COSIGT's genotyper on the same impg graph and the same GAFs):

- COSIGT's coverage-outlier node mask (`coverage_outliers.r`: keep nodes whose mean path coverage lies within 1.5 interquartile ranges of the quartiles) removes every node that separates haplotypes in 114 of the 326 impg region graphs (`14-mask-check.py`, `tables/mask_check.tsv`). In these graphs most nodes have mean path coverage 1 (chr10_101354033_101557321: 8,191 of 11,287 nodes), so the first and third quartiles are both 1 and every variant node is an outlier. All pairs then tie and cosigt reports the first pair (HG00438#1 twice in chr10_101354033_101557321, for all 5 samples). `graph.cosigt` is a clean comparator only in the other 212 regions.
- In those 212 regions (2,106 haplotype QVs): COSIGT published 2,014 (95.63%), COSIGT's genotyper on the impg graph 1,617 (76.78%), impg's genotyper on the impg graph 1,294 (61.44%), SYNG default 1,720 (81.67%). With COSIGT's genotyper fixed, the impg graph instead of COSIGT's PGGB graph costs 18.85 points. On the impg graph, impg's genotyper instead of COSIGT's costs 15.34 points.
- Of the 710 graph-path failures, COSIGT's genotyper on the same graph and GAFs is right in 310 (285 in the 212 regions). impg's `genotype cos` has no node mask: COSIGT masks low-complexity nodes (panplexity) and nodes with outlier path coverage before the cosine.

Examples (QV of the two called haplotypes, cosine on the method's own evidence):

- NDUFAF1, HG00438 (chr15_41380371_41402519, 22 kb, 6,221 reads, 6,161 aligned to the graph): impg graph calls HG02717#1 twice, QV 20.96 and 20.96, cosine 0.963366. The truth pair ranks 343 of 3,081 with 0.941896. COSIGT published HG00438#1 twice, QV 46.46 and 46.46. COSIGT's genotyper on the same impg graph and GAFs calls HG00438#1 + HG02723#2, QV 46.46 and 37.43. Failing step: coverage scoring in `impg genotype cos`.
- BTRC, HG00438 (chr10_101354033_101557321, 203 kb): impg graph calls HG03453#2 + HG00438#1, QV 22.07 and 56.09, cosine 0.954696. The truth pair ranks 80 with 0.951962. SYNG default calls the truth, QV 56.09 and 56.12, truth rank 1 (0.945308). COSIGT's genotyper on the impg graph calls HG00438#1 twice for every sample: 8,191 of the 11,287 nodes have mean path coverage 1, and the mask keeps 0 of the 2,312 separating nodes.
- TERT, HG00735 (chr5_1253147_1295068): SYNG default calls HG00741#2 + GRCh38, QV 11.00 and 12.72, cosine 0.878580. The truth pair ranks 2,944 of 3,081 with 0.706962. COSIGT published the truth, QV 49.46 and 49.52.
- SLC22A1, HG00735 (chr6_160121815_160158719): SYNG default calls HG00733#1 + HG01978#1, QV 18.75 and 48.69, cosine 0.934944. The truth pair ranks 25 with 0.924143. COSIGT published HG00733#1 + HG00735#2, QV 48.69 and 48.69.

Where COSIGT is wrong and impg is right (graph 23, SYNG default 47), impg ranks the truth pair first in 14 of 23 (graph) and 35 of 47 (SYNG default), and COSIGT's published pair ranks median 66 (graph) and 47 (SYNG default) in impg's ranking. We did not rerun COSIGT's PGGB graphs, so we cannot name COSIGT's failing step. One observation: among COSIGT's published calls for the 4 samples other than HG00438, 37 of 107 wrong calls (34.6%) contain an HG00438 haplotype, against 137 of 1,193 right calls (11.5%). HG00438 is the first sequence of 325 of the 326 region FASTAs (HG00621 in the other), and cosigt reports the first pair it enumerates when pairs tie, as it does on the impg graphs above.

- CYP2D6, HG00621 (chr22_42122284_42152960): COSIGT published HG00621#1 + HG01978#1, QV 47.88 and 4.02. impg graph and SYNG default both call the truth, QV 47.88 and 45.69, truth pair rank 1 in both.
- COX14, HG00735 (chr12_50110926_50121939): COSIGT published HG00438#2 twice, QV 30.01 and 30.42. impg graph calls the truth, QV 43.43 and 43.43, rank 1 (cosine 0.989444, COSIGT's pair rank 513 with 0.984851).
- MPG, HG00735 (chr16_76429_86429): COSIGT published HG00673#2 twice, QV 14.83 and 20.68. impg graph calls the truth, QV 43.04 and 43.16, rank 1.

## Time and memory (lambda01, pilot)

| step | runs | median wall | max wall | sum of wall | max RSS |
|---|---|---|---|---|---|
| COSIGT graph inputs (minimap2 asm20 batches, impg 0.3.3 projection, Flagger filter, getfasta), shared by both impg paths and by COSIGT | 847 minimap2 batches | | | 100.7 h (176.5 CPU h), 3 h 54 min elapsed | |
| read realignment of the subset, per sample (`03-reads.sh`) | 5 | 30 min | 37 min | 2.6 h | 7.7 GB |
| read realignment of the whole CRAM, HG00438 (`03c-whole.sh`, 112 threads) | 1 | 2.3 h | | 2.3 h (124 CPU h) | 74.6 GB |
| impg graph path: `impg query -o gfa` | 326 | 109 s | 1,749 s | 19.32 h | 19.63 GB |
| impg graph path: bwa-mem2 + gfainject (2 of them failed on the full disk and were rerun) | 1,643 | | | 6.60 h | |
| impg graph path: `impg project` | 1,641 | | | 4.18 h | |
| impg graph path: `impg genotype cos` | 1,639 | | | 0.18 h | |
| impg SYNG path: index, one per chromosome | 22 | | 1,669 s | 4.37 h (4.28 CPU h) | 3.10 GB |
| impg SYNG path: `impg map` | 110 | | | 0.04 h | |
| impg SYNG path: `genotype-infer`, old rule / default rule | 110 each | | | 1.08 h / 1.01 h | 2.9 GB |

The SYNG path needs neither the minimap2 alignments (176.5 CPU h) nor a region graph (19.32 h). It reads the 76 haplotype sequences and GRCh38 per chromosome. The COSIGT paper reports for its PGGB graph construction (`pggb_construct`) a median of 5.0 min and a maximum of 70.6 min per region, maximum RSS 7.76 GB (SV regions).

`impg project --weight-queries` wrote directories of median 0.9 GB, 90th percentile 3.0 GB, maximum 33 GB per sample-region, 2.3 TB over 1,545 sample-regions, so `05-graph-region.sh` deletes them after the call.

## Defects hit

1. `impg query --sequence-files` refuses `.fa.gz` next to `.fasta.gz` ("Mixed file types not supported"), worked around with a link.
2. `impg project` output with `--weight-queries` reaches 33 GB for one sample-region (above), more than the BAM of the realigned subset.
3. `impg genotype cos` has no node mask. COSIGT drops low-complexity nodes (panplexity) and nodes with outlier path coverage before the cosine. With COSIGT's genotyper on the same impg graph and GAFs, 310 of the 710 graph-path failures become right.
4. COSIGT's coverage-outlier mask removes every haplotype-separating node of the impg graph in 114 of 326 regions, because most nodes of these graphs have mean path coverage 1. This affects only the `graph.cosigt` diagnostic.
5. Disk full on `/mnt/nvme3n1` (other users, 36 to 107 GB free): 32 graph builds failed with write errors at 15:27 MST and 4 regions with "No space left on device" at 16:23 MST. We reran them and all 326 regions have a graph and calls.
6. 8 of 862 diagnosis runs ended without output when we restarted the diagnosis, and we reran them (all 862 complete, 0 failed).

## Cost of the full run (estimate from the pilot)

The full CMRG leave-zero-out benchmark has 38 samples at 4 coverages (1X, 2X, 5X, 30X, the published `cosigt_locityper_cmrgs_hprcy1_{1X,2X,5X,30X}.tsv.gz`), 152 sample-coverages.
The region graphs, the SYNG indexes and COSIGT's graph inputs are per region or per chromosome and already exist for these 38 samples, so only the per-sample steps remain.
Per sample at 30X the pilot used: subset realignment 30 min elapsed (about 4 CPU h), graph path 2.19 h wall-sum (bwa-mem2 + gfainject 1.32 h, project 0.84 h, cos 0.04 h), `graph.cosigt` 0.27 h, SYNG path 0.43 h (map, both infer rules).
Read counts scale with coverage, so 1X + 2X + 5X add at most 8/30 of the 30X cost, and we did not measure the downsampling step.
Estimate for the 33 samples not yet run plus the 3 lower coverages of all 38: realignment 33 x 4 = 132 CPU h, graph path 38 x 2.19 x 38/30 - 5 x 2.19 = 94 h wall-sum, `graph.cosigt` 12 h, SYNG path 19 h, plus the CRAM downloads (33 CRAMs, not timed here).
Leave-all-out and the 265 SV regions need new graph inputs from the 65 HGSVCv3 assemblies: COSIGT's minimap2 step scales with the number of haplotypes (176.5 CPU h for 76 haplotypes here) and `impg query` took 19.32 h wall-sum for 326 CMRG regions. We have not measured SV region sizes, so we give no number for them.

## Whole-CRAM check (HG00438)

User approval 2026-12-12: we realigned the whole HG00438 CRAM (374,982,351 read pairs, `03c-whole.sh`, the paper's bwa mem -Y -K 100000000 command) and ran COSIGT's recruitment, the graph path, `graph.cosigt` and the SYNG path on it as sample `HG00438whole`.
The impg region graphs are byte-identical in both runs (326 of 326 `g.gfa`).

Recruited reads (`10-whole-reads.py`, `tables/whole_reads.tsv`), summed over the 326 regions: region reads 4,648,580 with the subset, 4,704,850 with the whole CRAM, 4,618,913 shared, 29,667 only in the subset, 85,937 only in the whole CRAM. kfilt-recruited unmapped reads 4,007 and 4,010, 4,004 shared.
301 of 326 regions differ in at least one read, with a median difference of 0.08% of the region's reads (90th percentile 0.81%).
Six regions differ by more than 35%: KCNE1, H19, DNMT3L, CBS, TRAPPC10, FCGR2B. In KCNE1 (chr21_34372623_34512210), 5,514 read names are only in the whole-CRAM set. 3,681 of them are also in the subset realignment, 3,626 of these on chr21 with MAPQ < 20 outside the region, and in the whole-CRAM BAM all their 10,952 records in the region ±20 kb have MAPQ < 20. These are the equal-score placements that the bwa mem tie-break by read index decides (see "Deviations").

Calls, HG00438 with the subset against HG00438 with the whole CRAM (323 scored regions, 646 haplotype QVs, `tables/pilot_whole.score.tsv`):

| method | same pair | changed pair | high QVs, subset | high QVs, whole CRAM | changed pairs right (both QV > 33), subset / whole CRAM |
|---|---|---|---|---|---|
| graph | 300 | 23 | 413 | 415 | 4 / 6 |
| graph.cosigt | 320 | 3 | 486 | 488 | 0 / 2 |
| SYNG old | 320 | 3 | 536 | 539 | 0 / 2 |
| SYNG default | 320 | 3 | 537 | 540 | 0 / 2 |

The graph path changes its call in 23 regions, 7 of them with less than 0.1% of reads different, because its called and truth pairs differ by a median cosine of 0.0027 (above). The SYNG path and `graph.cosigt` change only in the regions with the largest read differences (KCNE1, TRAPPC10, DNMT3L for SYNG). The subset realignment moves the high-quality fraction of HG00438 by 2 to 3 of 646 haplotype QVs for every method, and the conclusions above do not change.
We deleted the whole-CRAM BAM (33.7 GB) after the run.

## Pilot rerun with impg 4c9ab4f1 (user 2026-12-16)

Question: with the fixes merged since the pilot, how far is impg from COSIGT on the pilot, and what does each tool cost in time and memory?
User decision 2026-12-16: rerun the 5-sample pilot first, record wall time, CPU time and peak RSS of every step of impg and COSIGT on lambda01, and wait for the user's go before the 38-sample run.

- impg: pangenome/impg main 4c9ab4f1 (2026-12-16), with POA scoring default 2,4,6,2,24,1 (#440), povu b9ac5d6 (#434), `genotype cos --node-mask repeat` on by default (#437), seqwish phase-1 BFS fix (#438), gfasort unchop fix (#439). Source `lambda01:/moosefs/guarracino/impg-paper/genotype-human-full/impg-4c9ab4f1`, binary `lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human/impg-target-4c9ab4f1/release/impg`, built by `FULL=1 00-build.sh` (target directory on nvme3n1, 1.2 GB, because rust-lld crashed when it linked on /moosefs, and impg finds the FastGA binaries of fastga-rs in its target directory).
- Samples: the 5 pilot samples (HG00438, HG00621, HG00673, HG00733, HG00735), 30X, the same realigned BAMs and the same COSIGT-recruited reads as the pilot.
- Regions: the 326 CMRG regions of `resources/cmrgs_refined.hprcy1.bed`.
- Work directory: `lambda01:/moosefs/guarracino/impg-paper/genotype-human-full/` (F), because `/mnt/nvme3n1` was 94% full (940 GB free of 14 TB, 2026-12-16 15:56 CET). Inputs shared with the pilot (partitions, COSIGT graph-phase outputs and recruited reads, SYNG indexes, containers) are read from the pilot directory.
- Settings: `config.sh` with `FULL=1 FULL_SAMPLES="HG00438 HG00621 HG00673 HG00733 HG00735"`.

Methods:

- `graph`: the impg graph path as in the pilot, with the region graphs rebuilt by impg 4c9ab4f1 (`05-graph-region.sh` with `GRAPH_ONLY=1`), then per region-sample `16-graph-pair.sh`: bwa-mem2 + gfainject as in the pilot, `impg project --graph-contribution-model length-normalized --weight-queries -o pack-tsv` (the pilot wrote the `-o proj` bundle, the same pack plus a copy of the GAF and `read-contributions.tsv`, up to 33 GB per sample-region), `impg genotype cos -p PACK --ploidy 2 --top-n 1 --graph-contribution-model length-normalized --target-path TP` with the default node mask. We check pack-tsv against proj on HG00438 in 5 regions (`PROJ_CHECK`).
- `syng.default`: the impg SYNG path as in the pilot (`06-syng.sh`), the pilot SYNG indexes (impg aebe6c2..4c9ab4f1 change no index-building code: `src/syng.rs`, `src/syng_parallel.rs` and the syng dependency are the same), `impg map` and `impg genotype-infer` of 4c9ab4f1 with the default candidate rule only (the pilot kept the old rule until #406 merged on 2026-12-12).
- `cosigt.ours`: COSIGT 4b345e6 run to the end on the same inputs (`04-cosigt-inputs.sh genotype`: pggb_construct, odgi, panplexity, filter_nodes, bwa-mem2, gfainject, gafpack, make_clusters, cosigt), for its step times and its calls on our inputs. The published COSIGT calls stay the comparator of record.

Time and memory: every impg step runs under GNU time (`%e %U %S %M`: wall s, user s, system s, peak RSS KiB) into the steps tables, COSIGT steps under Snakemake's benchmark files (s, max_rss, cpu_time). The steps shared by COSIGT and the impg graph path (minimap2 asm20, impg 0.3.3 projection, read recruitment) come from the pilot's Snakemake benchmark files on the same host.

Commands (lambda01, each detached with a done-file `F/logs/STAGE.done` holding the exit code):

```
cd /moosefs/guarracino/impg-paper/genotype-human-full
export FULL=1 FULL_SAMPLES="HG00438 HG00621 HG00673 HG00733 HG00735"
nohup setsid bash -c 'bash scripts/17-rerun.sh graph 96-159 > logs/graph.log 2>&1; echo $? > logs/graph.done' &
nohup setsid bash -c 'bash scripts/17-rerun.sh syng 160-223 > logs/syng.log 2>&1; echo $? > logs/syng.done' &
nohup setsid bash -c 'bash scripts/17-rerun.sh cosigt 0-95 > logs/cosigt.log 2>&1; echo $? > logs/cosigt.done' &
# after the three: scoring and tables
nohup setsid bash -c 'bash scripts/17-rerun.sh score 0-63 > logs/score.log 2>&1; echo $? > logs/score.done' &
```

### COSIGT filters and their impg equivalents (input for integrating COSIGT into impg)

Paths are inside the repositories: COSIGT = davidebolo1993/cosigt at 4b345e6 (`W/` = `cosigt_smk/workflow/`, `main.go` = `cmd/cosigt/main.go`), impg = pangenome/impg at 4c9ab4f1.
We searched impg's `src/` at 4c9ab4f1 for `kfilt`, `meryl`, `panplexity`, `linguistic`, `flagger` (0 hits each), `complexity`, `entropy`, `IQR`, `quantile`, `outlier`, `blacklist`, `mapq`, `cluster`, `dbscan`, `edlib` (hits only outside both genotyping paths, except `blacklist` in `impg refine`).

| category | COSIGT rule (parameters) | COSIGT file:line | impg graph path | impg SYNG path |
|---|---|---|---|---|
| read recruitment | reads in the merged target-side intervals of the kept projections plus alternative intervals, `samtools view -L -M`, no MAPQ or flag filter, `samtools fasta` drops secondary and supplementary records | `W/rules/bedtools.smk:25-31,84-93`, `W/rules/samtools.smk:32-46` | absent (the benchmark gives impg COSIGT's reads) | absent (same) |
| read recruitment | unmapped reads (`samtools view -f 4`) kept by `kfilt filter -n 1 -m 0`: at least 1 exact region-unique 31-mer (`meryl difference` of allele and reference 31-mers) | `W/rules/samtools.smk:77-91`, `W/rules/kfilt.smk:30-31,78-90,127-137` | absent | different: `impg map -o pack` counts a read with at least 1 panel syncmer node (`--min-anchors 1`, `src/main.rs:6361-6363`), no region-unique k-mer rule |
| assemblies | Flagger blacklist: `bedtools intersect -v -wa` drops a projected interval that overlaps a Flagger block by 1 bp or more (the docstring at line 33 says "at least 10%", the code has no `-f`) | `W/rules/impg.smk:72-77` | absent in `query` and `genotype` (`impg refine --blacklist-bed`, `src/commands/refine.rs:761-773`, is not on this path; the benchmark passes COSIGT's kept contigs with `--subset-sequence-list`, per contig, not per interval) | absent |
| assemblies | 200 kb merge of consecutive projected intervals, then 1 kb flank filter (block must cover both 1 kb ends of the region) | `W/scripts/bedpe_merge_filter.sh:29-35,42-65` | merge: `impg query -d 200000` (benchmark setting). Flank filter absent (span fraction computed but not used, `src/commands/genotype.rs:2009-2013`) | different: candidates need `--min-span-fraction 0.3`, `--min-anchors 2`, `--min-anchor-ratio 0.02` (`src/commands/genotype.rs:496-527,640-662`) |
| graph | PGGB `-c 2 -k 101 -x auto`, `-n` = number of sequences, `-s` from the shortest sequence, `odgi sort -Y -H` on the reference path | `W/rules/pggb.smk:37-50` | different parameters: impg's pggb engine, seqwish `--min-match-len 23`, POA 2,4,6,2,24,1 (`src/main.rs:2058,2080`) | no graph: syncmer 63, smer 8 |
| node mask | panplexity `-t auto -k 16 -w 100 -d 100 --complexity linguistic`: low-complexity nodes masked (threshold Q1 - 1.5 IQR of window complexity) | `W/rules/odgi.smk:63-71` | absent | absent |
| node mask | `coverage_outliers.r`: node masked when its mean path coverage lies outside [Q1 - 1.5 IQR, Q3 + 1.5 IQR]; final mask = panplexity AND coverage | `W/scripts/coverage_outliers.r:31-40` | different rule: `--node-mask repeat` (default) masks nodes that one candidate path visits more than once, not applied when no separating node or no sample coverage remains (`src/commands/genotype.rs:2392-2402,2430-2483`) | different rule: shared-node mask (node masked when its GBWT occurrences exceed 2 x its copies in the candidates) and unique anchors (`src/commands/genotype.rs:76-113,537-557,1357-1373`) |
| read alignment | `bwa-mem2 mem -p -h 10000 -c 500`, `-c` halved on each retry down to 50, 3 retries | `W/rules/bwa-mem2.smk:67-70,86-88` | same command run outside impg in the benchmark, without the retry | different: syncmer matching, no aligner |
| read alignment | `gfainject --alt-hits 10000` (skips unmapped and secondary records, keeps XA hits with NM at most the primary's) | `W/rules/gfainject.smk:30` | same, outside impg | not applicable |
| coverage | `gafpack --len-scale --weight-queries` (bases per node divided by the records sharing query name, start, end, then by node length) | `W/rules/gafpack.smk:29-30` | same: `impg project --graph-contribution-model length-normalized --weight-queries` (`src/projection/converter.rs:208-229,319-369`) | different: +1 per distinct syncmer node per read, no length scaling, no multi-mapping weight (`src/main.rs:1205-1216`) |
| genotyper | cosine over masked node vectors, ploidy from BED column 5 (default 2), every multiset of haplotypes, no cap | `main.go:35-72,301-321,455-461` | same cosine; `--ploidy 2` only, `--candidate-top-k 200` prefilter, `--max-combinations 1000000` (`src/genotyping.rs:391-404`, `src/main.rs:4717-4729`) | same as the graph path, plus no pair of two copies of one path |
| ties and no-call | cosines within 1e-10 are ties, broken by the haplotype names in ascending order; zero coverage gives cosine 0 and the first pair, no no-call | `main.go:66-72,483-498` | exact cosine, then larger dot product, then candidate order (`src/genotyping.rs:468-473`); zero coverage gives a `NO_CALL` row (`src/commands/genotype.rs:811-814,912-917`) | zero coverage NO_CALL, no candidate is an error |
| clustering | DBSCAN (minPts 1, eps chosen in 0 to 0.30) on `odgi similarity` distances, labels only, does not change the call | `W/rules/odgi.smk:131-134`, `W/scripts/cluster.r:234-272` | absent | absent |
| QV benchmark | paths oriented with `odgi flip --ref-flips`; scored only with exactly 2 truth sequences and a diploid call; `compute_qv` (edlib NW, -10 log10(max(0.5, ED) / alignment length)), assignment with the higher QV sum | `W/rules/benchmark.smk:49-58`, `W/scripts/benchmark_prepare.sh:70-93`, `W/scripts/compute_qv.cpp:23-34` | absent in impg (`07-score.py` here reimplements it); impg's `qv` column is -10 log10(1 - cosine), another quantity (`src/genotyping.rs:193-198`) | absent |

What impg lacks for a COSIGT integration, both paths: read recruitment (region reads plus kfilt-filtered unmapped reads), the Flagger blacklist and the 1 kb flank filter inside `query`/`genotype`, the panplexity mask, COSIGT's interquartile coverage mask (replaced on purpose by `--node-mask repeat`, see experiments/genotype-cos-mask), per-region ploidy, COSIGT's tie rule, haplotype clustering, and the QV benchmark.
The SYNG path also lacks length-normalized and multi-mapping-weighted coverage.
impg has rules COSIGT lacks: `--candidate-top-k` and `--max-combinations`, an explicit NO_CALL at zero coverage, and on the SYNG path unique anchors, the shared-node mask and one copy per path.

### Status 2026-12-16 17:30 CET and results so far

Done (impg 4c9ab4f1, 5 pilot samples, 30X, 326 regions):

- Graph path: 326 of 326 graphs, 1,630 of 1,630 region-samples, 0 failed. pack-tsv against proj: identical call rows in 5 of 5 checked region-samples (HG00438), proj 0.40 to 9.13 GB, pack 37 to 400 KB.
- SYNG path: 110 of 110 chromosome-samples, 0 failed.
- Scoring (`tables/rerun.accuracy.tsv`, `.pairs.tsv`, `.check.tsv`, final after the COSIGT run ended with exit 0), haplotype QVs > 33 of 3,246. COSIGT rerun on our inputs (`cosigt` row) 3,113 (95.90%), equal to the published calls. Our own COSIGT scoring (`cosigt.ours`) 3,106 (95.69%):

| method | 12-12 pilot | rerun 4c9ab4f1 |
|---|---|---|
| COSIGT published | 3,113 (95.90%) | 3,113 (95.90%), our rescoring equal in 1,617 of 1,623 sample-regions |
| impg graph path (node mask) | 2,835 (87.34%, genotype-cos-mask) | 2,826 (87.06%), mean QV 44.23, median 46.92 |
| impg SYNG path, default rule | 2,664 (82.07%) | 2,664 (82.07%), mean QV 42.85, median 46.66 |

The SYNG calls are the same pairs as on 12-12 in 1,623 of 1,623 sample-regions. The graph path changed its pair in 374 of 1,623 sample-regions (new graphs): right in both runs 1,195, only on 12-12 86, only now 65, in neither 277.
Sample-regions right (both QVs > 33) against COSIGT published: graph 1,222 both, 38 only impg, 280 only COSIGT, 83 neither; SYNG 1,110, 47, 392, 74.

Time, preliminary (`19-time.py`, GNU time, lambda01): COSIGT inputs shared by all three methods (pilot Snakemake runs): graph phase 4.01 h elapsed, 202.90 CPU h, peak 27.99 GB; read recruitment 1.37 h elapsed, 65.90 CPU h, peak 17.47 GB. impg graph path: graphs and indexes 20.53 h wall-sum, 16.09 CPU h, peak 18.72 GB (`impg query -o gfa` 20.28 h of it), per-sample steps 7.07 h wall-sum, 6.65 CPU h, peak 1.14 GB for 5 samples. impg SYNG path: index 4.37 h wall-sum, 4.28 CPU h, peak 2.96 GB, per-sample steps 0.77 h wall-sum, 3.02 CPU h, peak 2.76 GB for 5 samples.

Still running at 17:30 CET on lambda01:
- COSIGT genotype phase (`17-rerun.sh cosigt 0-223`, PID 3954526, Snakemake PID 3955530), every apptainer call timed by `apptainer-time.sh` into `cosigt-run/time.genotype.calls.tsv`; 1,352 of 8,803 jobs and 14 of 326 PGGB graphs done at 17:26 CET. Log `F/logs/cosigt.log`, Snakemake log `cosigt-run/run.genotype.5.log`, done-file `F/logs/cosigt.done`.
- `20-after-cosigt.sh` (PID 258113) waits for `cosigt.done`, then runs `17-rerun.sh score` (done-file `F/logs/score.done`, tables `F/scripts/tables/rerun.{accuracy,pairs,check}.tsv`) and `19-time.py` (done-file `F/logs/time.done`, tables `F/score/rerun.time.{steps,totals}.tsv`).

Collect next session:

```
ssh lambda01 'cat /moosefs/guarracino/impg-paper/genotype-human-full/logs/{cosigt,score,time}.done'
scp lambda01:/moosefs/guarracino/impg-paper/genotype-human-full/scripts/tables/rerun.{accuracy,pairs,check}.tsv lambda01:/moosefs/guarracino/impg-paper/genotype-human-full/score/rerun.time.{steps,totals}.tsv /home/guarracino/git/impg-paper/experiments/genotype-human/tables/
```

## Time and memory, rerun 2026-12-16 (lambda01, GNU time, `tables/rerun.time.totals.tsv`)

| component | wall-sum h | CPU h | peak RSS GB |
|---|---|---|---|
| shared COSIGT inputs: graph phase (minimap2, impg 0.3.3 projection) | 4.005 elapsed | 202.899 | 27.99 |
| shared COSIGT inputs: read recruitment, 5 samples | 1.373 elapsed | 65.898 | 17.47 |
| COSIGT genotype, once per region | 8.984 | 60.305 | 2.93 |
| impg graph path, once per region | 20.531 | 16.093 | 18.72 |
| impg SYNG path, once per chromosome | 4.371 | 4.276 | 2.96 |
| COSIGT genotype, per sample, sum of 5 | 4.370 | 8.842 | 1.88 |
| impg graph path, per sample, sum of 5 | 7.066 | 6.652 | 1.14 |
| impg SYNG path, per sample, sum of 5 | 0.771 | 3.019 | 2.76 |

The SYNG path uses COSIGT's recruited reads here, so it also pays the shared read recruitment.

## COSIGT in impg (user 2026-12-17)

Goal (user): impg integrates COSIGT entirely, with no differences, first on the graph path, then on the SYNG path. Only after that do we analyze the regions where only COSIGT is right.
Example of what "no differences" means: NDUFAF1 (chr15_41380371_41402519), HG00438: COSIGT calls HG00438#1 twice with cosine 0.9579822426112666, and impg must call the same pair with the same cosine.

### Design: each COSIGT step and its impg equivalent

COSIGT = davidebolo1993/cosigt 4b345e6, file:line as in the table "COSIGT filters and their impg equivalents" above.

| step | COSIGT | impg | status |
|---|---|---|---|
| region projection | `impg query` (impg 0.3.3) on minimap2 asm20 PAFs | `impg query` | same tool |
| Flagger blacklist, 200 kb merge, 1 kb flank filter | bedtools intersect -v, `bedpe_merge_filter.sh` | none | missing: an `impg query` option that drops intervals overlapping a blacklist BED by 1 bp or more, merges within 200 kb and keeps blocks covering both 1 kb ends |
| region sequences | bedtools getfasta | `impg query -o fasta` | to check against COSIGT's FASTA |
| graph | PGGB -c 2 -k 101 -x auto, odgi sort -Y -H | impg's own engine (sweepga/FastGA alignments, seqwish port, POA) | differs, see "To decide" below |
| path coverage | odgi paths -H | computed inside `genotype cos` | equal (masks below) |
| node mask | panplexity -t auto -k 16 -w 100 -d 100 --complexity linguistic AND coverage_outliers.r | `genotype cos --node-mask cosigt`, the default since impg #443 | done |
| read alignment | bwa-mem2 mem -p -h 10000 -c 500, gfainject --alt-hits 10000 | the same tools outside impg | missing in impg |
| coverage | gafpack --len-scale --weight-queries | `impg project --graph-contribution-model length-normalized --weight-queries` | equal |
| genotyper | cosigt 0.2: every multiset of paths, ties within 1e-10 ordered by '$'-joined names in graph order, zero coverage scores 0 | `impg genotype cos`, default since impg #443 (no `--candidate-top-k` by default with a graph) | done |
| ploidy | BED column 5, default 2 | `--ploidy` per call | the 326 CMRG rows have 4 columns, so ploidy 2 everywhere |
| clusters | DBSCAN on odgi similarity, labels only | none | does not change the call |
| read recruitment | samtools view -L region + kfilt on unmapped reads (1 region-unique 31-mer) | none | missing |
| QV benchmark | compute_qv | `07-score.py` here | outside the genotyper |

Acceptance test: on the pilot, impg gives the same haplotype pair as COSIGT in 1,630 of 1,630 sample-regions (1,623 scored plus 7 without exactly 2 truth haplotypes), or we list every mismatch with its cause, and the QV > 33 count is COSIGT's.
The reference is COSIGT 4b345e6 run to the end on our inputs (`cosigt.ours`): the published calls come from reads realigned by the authors, and they share the pair with `cosigt.ours` in 1,608 of 1,630 sample-regions.

### Step 1: genotyper, mask and coverage on COSIGT's own graphs (impg #443)

Scripts: `21-cosigt-mode.sh` (one region), `22-cosigt-mode-all.sh` (all 326, summary), on lambda01 in `cosigt-mode/`.
Inputs: COSIGT's PGGB graph (odgi view), COSIGT's GAF (bwa-mem2 + gfainject) and COSIGT's gafpack output of `cosigt.ours`.
impg runs `genotype cos` twice per sample-region: on COSIGT's gafpack coverage converted to an impg pack (isolates the genotyper), and on `impg project` of COSIGT's GAF.

| impg build | calls equal to COSIGT (gafpack / impg project) | masks equal (low-complexity, coverage-outlier, masked node counts) | impg project = gafpack |
|---|---|---|---|
| 607bcee2 (`--cosigt` flag) | 1,630 / 1,630 of 1,630 | 326 of 326 | 1,630 of 1,630, max difference 0 |
| 19ecfd79 (COSIGT rules as default, user 2026-12-17) | 1,630 / 1,630 of 1,630 | 326 of 326 | 1,630 of 1,630, max difference 0 |
| 0ad4cfb (8e5f691e code plus two test fixes) | 1,630 / 1,630 of 1,630 | 326 of 326 | 1,630 of 1,630, max difference 0 |

QV > 33: 3,106 of 3,246 haplotype QVs, the same as `cosigt.ours` because the pairs are the same (published COSIGT 3,113).

Time and memory of `impg genotype cos` on the impg project pack, 1,630 runs, lambda01, GNU time, 32 runs in parallel on cores 0-31:

| impg build | wall-sum s | CPU-sum s | max wall s | peak RSS MB |
|---|---|---|---|---|
| 4c9ab4f1 defaults (repeat mask, `--candidate-top-k 200`) | 145.2 | 116.8 | 0.86 | 96.1 |
| 19ecfd79 (COSIGT defaults) | 1,053.5 | 946.4 | 7.19 | 862.2 |
| 0ad4cfb (8e5f691e code: byte counts, histogram), second run, 4c9ab4f1 in the same run 130.4 s, 113.7 s, 0.58 s, 96.0 MB | 507.4 | 468.8 | 3.43 | 131.9 |

The slowdown is the panplexity part of the COSIGT mask, not the candidate cap: the largest region has 92 paths, under the old cap of 200, so the cap never pruned in the pilot.
On the slowest region (chr16_70701860_71230722, 529 kb, 77 paths, 7,961 nodes, HG00438), 19ecfd79 took 4.85 s and 882,880 KB with the COSIGT mask, against 0.25 s and 53,296 KB with `--node-mask repeat`.
19ecfd79 held one f64 per window of every path (77 paths x about 529,000 windows) plus a sorted copy of all of them.
8e5f691e stores the distinct k-mer count of each window as one byte, takes the quartiles from a histogram of those counts and computes paths in parallel: 2.90 s and 105,080 KB with -t 1, 0.69 s and 241,204 KB with -t 8, the same output bytes.
The remaining time is hashing 16-mers once per base of every path (compute bound).

### Step 1b: the COSIGT genotyper on impg's own graphs

Script: `23-cosigt-mode-impg-graph.sh`. impg 4c9ab4f1 region graphs of the rerun, COSIGT's recruited reads aligned with bwa-mem2 + gfainject as in `16-graph-pair.sh`, `impg project`, `impg genotype cos` with the COSIGT rules (607bcee2 `--cosigt` in 317 regions, 19ecfd79 defaults in 9 regions rerun after a script edit broke them, the same rules). Scored with `07-score.py` (`COSIGT_MODE=1`), table `cosigt-mode/impg-graph.score.tsv`.

| method | QV > 33 of 3,246 |
|---|---|
| COSIGT on our inputs (`cosigt.ours`) | 3,106 |
| impg graph path, 4c9ab4f1 defaults (repeat mask) | 2,826 |
| COSIGT rules on impg's graphs | 2,190 |

Sample-regions right (both QVs > 33): both 860, only COSIGT 636, only impg graph 11, neither 116.
Cause: COSIGT's coverage-outlier rule masks 302,297 of 1,490,656 nodes of the impg graphs, against 13,920 of 687,783 nodes of COSIGT's graphs (low-complexity: 297,846 and 247,741). For HG00438, every genotype ties in 106 of 326 impg graphs (the mask removes every node that separates paths), and in 0 of 326 COSIGT graphs. So the impg graph, not the genotyper, is now the difference from COSIGT.

### Step 2: gafpack lives in `impg project` (impg #444, gafpack #10)

`impg project -o gafpack|gafpack-column [--len-scale] [--weight-queries]` writes gafpack's row and column outputs (script `24-gafpack-check.sh`).
Against gafpack b539b0f on COSIGT's graphs and GAFs of the pilot, the output bytes are identical in 1,630 of 1,630 files for each of the 8 modes (`-l`, `-w`, `-c` on or off), and in 1,630 of 1,630 against the gafpack output COSIGT stored.
gafpack issue #9: vg giraffe writes `@` header lines in GAFs. impg 6115d4f stopped with "GAF line 1 has 2 field(s); expected at least 12", gafpack panics ("index out of bounds"), impg 0fee41c skips them and writes the same values as without the header lines.
gafpack #10 (merged) marks the gafpack README deprecated, as gfalace for `impg lace`.

### Step 3: the graph gap is the missing unchop (impg #446, 7eb8885)

PGGB runs gfaffix, then `odgi unchop`, then `odgi sort -p Ygs`. impg 4c9ab4f1 runs gfaffix, then the sort, without the unchop, so its graphs keep chains of nodes that every path crosses the same way.
Example chr1_6184624_6209389: 1,670 nodes in impg 4c9ab4f1, 644 after `odgi unchop`, 598 in PGGB.
Those chains are many nodes with a mean path coverage of 1, so the first quartile of the mean coverage becomes 1, the interquartile range 0, and COSIGT's coverage-outlier rule masks every node that separates paths.
Scripts: `25-graph-coverage.py` (coverage statistics), `26-unchop-graphs.sh` (odgi unchop of the 4c9ab4f1 graphs), `27-impg-graph-rebuild.sh` (rebuild with an impg build, then `23-cosigt-mode-impg-graph.sh`), `29-graph-time.py`, scoring with `07-score.py` (`COSIGT_MODE_DIR`).
Tuning half = regions at even positions of the sorted region list (163), holdout = the other 163. Nothing was tuned: the change is the PGGB step.

| graphs (COSIGT rules in `impg genotype cos`) | nodes | coverage-outlier nodes | low-complexity nodes | HG00438 regions where all genotypes tie | QV > 33 of 3,246 | tuning half | holdout half |
|---|---|---|---|---|---|---|---|
| COSIGT PGGB | 687,783 | 13,920 | 247,741 | 0 | 3,106 | 1,573 | 1,533 |
| impg 4c9ab4f1 | 1,490,656 | 302,297 | 297,846 | 106 | 2,190 | 1,081 | 1,109 |
| impg 4c9ab4f1 + odgi unchop + odgi sort -p Ygs | 671,143 | 31,529 | 163,758 | 0 | 3,087 | 1,563 | 1,524 |
| impg 7eb8885 (unchop inside impg) | 672,150 | 31,538 | 164,172 | 0 | 3,084 | 1,563 | 1,521 |

Sample-regions right (both QVs > 33), 7eb8885 graphs against COSIGT: both 1,465, only COSIGT 31, only impg 13, neither 121 (4c9ab4f1: 860, 636, 11, 116).

Graph building, 326 regions, lambda01, impg `query -o gfa -t 1` (32 regions in parallel), PGGB as run by COSIGT (24 threads, snakemake benchmark, CPU and RSS missing in 143 of 326 regions):

| build | wall-sum s | CPU-sum s | max wall s | max RSS MB |
|---|---|---|---|---|
| impg 4c9ab4f1 | 72,990 | 57,372 | 1,576 | 19,172 |
| impg 7eb8885 | 58,229 | 52,927 | 1,439 | 19,181 |
| PGGB (COSIGT) | 30,318 | 93,829 (183 regions) | 1,084 | 2,282 (183 regions) |

### Step 4 (started): Flagger blacklist, 200 kb merge, 1 kb flank filter

COSIGT (impg.smk): `impg query -b`, `bedtools intersect -v -wa` with the Flagger blacklist on the query side (any overlap), `bedtools sort`, `bedpe_merge_filter.sh` (same query and target, next start at most 200,000 after the current end, then keep blocks whose target covers START..START+1000 and END-1000..END).
`28-region-filter-check.py` applies these rules to current `impg query -o bedpe --no-merge` and gets COSIGT's rows at every stage in 326 of 326 regions: 26,336 projected, 26,277 after the blacklist, 25,043 kept.
impg's own `-d 200000` merge gives different rows in 16 of 326 regions (25,468 rows against 25,286 of COSIGT's merge on the same input), so `impg query -d` cannot replace COSIGT's merge as it is.
impg #447 adds `impg query --exclude-bed FILE --pair-merge BP --span-flanks N` (with `--no-merge`), in COSIGT's order.
`30-region-filter-impg.py`: `impg query -o bedpe --no-merge --exclude-bed flagger_blacklist.bed --pair-merge 200000 --span-flanks 1000` gives COSIGT's filtered rows in 326 of 326 regions, 25,043 of 25,043 rows.

### Step 5: read recruitment in impg (impg #448)

`impg recruit -a realigned.bam -r GRCh38 -b regions.bed -s sequences.tsv -O DIR` on COSIGT's input BAMs (`cosigt-mode/recruit/`, check `31-recruit-check.py`).
Mapped reads equal COSIGT's `samtools_fasta_mapped` output in content and order in 1,630 of 1,630 sample-regions (22,856,101 reads), unmapped reads equal COSIGT's `kfilt_filter_unmapped` output as sets in 1,630 of 1,630 (20,848 reads, kfilt writes them in thread order).
Time: impg 845 s wall-sum for 5 samples (6 threads each, max RSS 2.4 GB), COSIGT 169,220 s wall-sum (samtools 48,940 s, meryl 32,709 s, kfilt 87,571 s, max RSS 17.7 GB).
On the 1000 Genomes CRAM with GENCODE GRCh38, impg stops on a slice whose reference MD5 differs (chr16:88365633-88399301), and so does samtools 1.23.1 (`samtools view -T GENCODE HG00438.final.cram chr16:88382960-88440797`: "MD5 checksum reference mismatch", exit 1). An MD5 bypass added in 53d836bd was removed in 0c458c4. COSIGT itself reads the realigned BAMs, not the CRAMs.

### panplexity as a library (panplexity #5, impg #451)

panplexity CLI before/after the library split: mask, BED and weights byte-identical on 357 GFAs (326 COSIGT CMRG graphs + 31 fair-run graphs, linguistic and entropy). `impg genotype cos` with the library on COSIGT's graphs and gafpack coverage: calls and mask identical in 1,630 of 1,630 sample-regions, wall-sum 277.5 s before and 771.1 s after, mean peak RSS 30,166 KiB before and 154,477 KiB after (-t 1, tux09, scripts in tux09:/scratch/guarracino/tmp/impg-paper/panplexity-lib/).
Lean library (u8 counts, histogram threshold, u32 k-mers in FxHashMap, linear node mapping; panplexity ed6d8c8): same identities (357 GFAs, 1,630 of 1,630 calls and masks), `genotype cos` wall-sum 290.7 s before and 325.8 s after, peak RSS mean 30,228 / 30,034 KiB, max 136,124 / 132,852 KiB (tux05 cores 0-47, rust:1.94-bookworm container, tux05:/scratch/guarracino/tmp/impg-paper/panplexity-lib/).
Remaining 12% gap: panplexity allocated the counts before the k-mer table, so glibc returned the freed table to the system and each path page-faulted it back (chr16_70701860_71230722: 351,770 minor faults against 210,923). panplexity #6 (06f8bf1) and impg #453: genotype cos wall-sum 249.9 s against 247.0 s for the old copy and 265.6 s before the fix (326 regions x 3, octopus01), calls and masks identical in 1,630 of 1,630 runs, CLI identical on 357 GFAs.
