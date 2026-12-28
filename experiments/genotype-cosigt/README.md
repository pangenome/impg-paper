# genotype-cosigt

Two questions about impg genotyping on the yeast12 panel (7 S. cerevisiae haplotypes: S288C#0, ABA#0, AIC#0, AIS#1, AIS#2, CIH#1, CIH#2; impg d98a430):
1. Why the fraction of bp with both haplotypes correct does not rise with read depth (BBF 2X 0.4735, 5X 0.4778, 10X 0.5278, 30X 0.5050; AIS public reads 0.6815; experiments/yeast235/08-genotype.sh).
2. How impg compares with COSIGT (Bolognini et al. 2026, Genome Biology 27:286) on the same panel, reads, truth and score.

Work directory: `lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-check/`. Every script runs there pinned to cores 0-31 and sources `experiments/yeast235/config.sh` (impg, wgsim, timing helper).

## Scripts

| Script | What it does |
|---|---|
| `00-regions.sh` | Region BEDs: `all.bed` = the 284 S288C#0 windows (chrMT left out) that impg d98a430 genotype-infer called for sim.30, `first.bed` = CUP1 and chrII:500155-600177 |
| `01-positive-control.sh` | Reads simulated from panel haplotypes (AIS#1+AIS#2, and S288C#0 twice) at 10X and 30X, the 08-genotype.sh pipeline and score |
| `02-cos-recompute.sh`, `cos_recompute.py` | Dumps impg's per-window cosine evidence (`impg genotype cos --emit-report`) and recomputes the call in four modes: `raw` (as impg), `rep` (repeat nodes masked), `anc` (low-anchor candidates dropped), `rep_anc` |
| `05-ceiling-tiles.sh`, `ceiling.py`, `split_by_mosaic.py` | Per-window ceiling for BBF: identity of the best panel haplotype, haplotypes within the 0.001 tolerance, mosaic of panel haplotypes inside the window (10 kb tiles) |
| `03-cosigt-inputs.sh` | COSIGT inputs: S288C#0 reference, per-chromosome assemblies of the other 6 haplotypes, bwa-mem2 BAMs of the same reads (9 samples) |
| `04-cosigt-run.sh`, `cosigt-kfilt-empty.patch` | Runs COSIGT (master 4b345e6, Snakemake 9.23.1, Apptainer 1.3.5, pggb at 4 threads instead of 24) on a region BED, `/usr/bin/time -v` and per-rule benchmarks; the patch lets kfilt accept an empty unmapped-read file |
| `06-impg-regions.sh` | impg genotype-infer on the same regions, one `-r` call per region, `/usr/bin/time -v` |
| `07-impg-variants.sh`, `08-qv-rerun.sh` | impg genotype-infer with one build and option set on the 9 samples, both scores |
| `09-score-regions.sh` | Both scores for region mosaics (COSIGT or impg) |
| `cosigt_to_mosaic.py` | Converts COSIGT calls to the mosaic rows that genotype_score.py scores |
| `genotype_qv.py` | Sequence-level score as in COSIGT: QV = -10 log10(max(0.5, D) / S), D and S the edit distance and alignment length of an edlib global alignment of called and true sequence |
| `12-four-way.sh`, `fourway.py` | impg d98a430, impg old default (a38babd), impg new default (0e25462) and COSIGT on the same 284 regions and 9 samples: score A per region, then the COSIGT-defined QV |
| `agreement.py` | Per-window agreement of two tools: both right, only one, neither |
| `11-cosigt-truth.sh` | Truth graphs for COSIGT's leave_all_out benchmark: COSIGT `TARGET=graph` on the panel assemblies plus BBF#1 and BBF#2, same regions and settings |
| `cosigt_qv.sh`, `cosigt_qv.py` | QV exactly as COSIGT's benchmark computes it, for COSIGT, impg d98a430 and the impg PR alike (definition below) |

genotype_score.py is used unchanged from experiments/yeast235.

## Results (2026-12-11 MST)

Score A is genotype_score.py: the fraction of window bp where both called haplotypes are within 0.001 identity of the best panel haplotype for each true haplotype.
Score B is genotype_qv.py: QVpred per haplotype call, QVmax the best QV any panel haplotype reaches; the called sequence is the projection of the window on the called path, clipped to the interval the tool reports.

### Why accuracy is flat with depth

The same reads model with a truth inside the panel (positive control, impg d98a430):

| Sample | Score A |
|---|---|
| pos.AIS.10 | 0.7495 |
| pos.AIS.30 | 0.7475 |
| pos.S288C.10 | 0.7903 |
| pos.S288C.30 | 0.7874 |

S288C at 30X, the reference itself, has 42 none_correct windows of 285.
Example S288C#0#chrI:0-100174: impg calls ABA/ABA (cosine 0.302449) and ranks S288C/S288C 8th (0.143748).
13 repeat nodes carry 697 to 1362 reads against about 17 on a single-copy node, they occur 2 or 3 times in ABA's candidate and not in S288C's, so they dominate the cosine.
Cause 1: syncmer nodes that the panel carries elsewhere in the genome (repeats) collect reads from every copy.
Cause 2: a paralog candidate, e.g. S288C#0#chrII:600177-643903 called S288C#0#chrII + S288C#0#chrXVI:405734-436199 (cosine 0.961724 vs 0.933701), the chrXVI candidate has 2 anchors against 1628.

Recomputing the cosine from the `--emit-report` evidence (`cos_recompute.py`; raw reproduces impg in every window):

| Sample | raw | rep | anc | rep_anc |
|---|---|---|---|---|
| sim.2 | 0.4735 | 0.5400 | 0.4835 | 0.5408 |
| sim.5 | 0.4778 | 0.5075 | 0.4813 | 0.5084 |
| sim.10 | 0.5278 | 0.5526 | 0.5317 | 0.5536 |
| sim.30 | 0.5050 | 0.5462 | 0.5087 | 0.5470 |
| sra.AIS | 0.6815 | 0.7739 | 0.6737 | 0.7661 |
| pos.AIS.10 | 0.7495 | 0.8507 | 0.7354 | 0.8366 |
| pos.AIS.30 | 0.7475 | 0.8641 | 0.7334 | 0.8500 |
| pos.S288C.10 | 0.7888 | 0.9776 | 0.8008 | 0.9840 |
| pos.S288C.30 | 0.7859 | 0.9813 | 0.7987 | 0.9877 |

BBF ceiling (BBF is held out of the panel): best panel identity quantiles 5/25/50/75/95% are 0.99050/0.99461/0.99594/0.99714/0.99915 (BBF#1) and 0.99173/0.99469/0.99598/0.99741/0.99915 (BBF#2).
The median gap between the best and second-best panel haplotype is 0.00020 (BBF#1) and 0.00021 (BBF#2), five times below the 0.001 tolerance.
Windows with 1/2/3+ acceptable haplotypes: BBF#1 43/55/181, BBF#2 55/42/182.
Only 0.3368 (BBF#1) and 0.3057 (BBF#2) of the bp lie in windows where one haplotype is acceptable over the window and in each of its 10 kb tiles: BBF is a mosaic of panel haplotypes inside many windows.
Identity deficit of called haplotypes (<=0.001 / 0.001-0.002 / 0.002-0.005 / 0.005-0.02 / >0.02): sim.2 raw 373/69/74/32/10, sim.30 raw 387/71/61/29/10, sim.30 rep 408/70/55/18/7.
Depth does not help because the errors are not sampling noise: repeats and paralogs bias the cosine at every depth, and the remaining BBF errors are near-ties between panel haplotypes that differ by less than the tolerance or a mosaic inside the window.

### impg fixes, before and after (Score A)

Tuned on the positive controls; sra.AIS (public reads) is the holdout.
`mask` = leave out of the cosine the candidate nodes that occur in the panel outside the candidates (GBWT occurrence count > 2 x copies inside the candidates; the GBWT stores each path in both orientations).
`anc` = drop candidates with fewer anchors than a fraction of the best-anchored candidate. `span0` = no minimum span fraction. `ext` = span measured against the extent of the window's unique syncmers (the CUP1 fix).

| Sample | d98a430 | ext | ext+anc0.5 | ext+mask | ext+mask+anc0.5 | ext+mask+anc0.01 | ext+mask+span0 | ext+mask+span0+anc0.01 |
|---|---|---|---|---|---|---|---|---|
| sim.2 | 0.4735 | 0.4735 | 0.4835 | 0.5556 | 0.5513 | 0.5597 | 0.4846 | 0.5144 |
| sim.5 | 0.4778 | 0.4778 | 0.4813 | 0.5583 | 0.5627 | 0.5624 | 0.4960 | 0.5270 |
| sim.10 | 0.5278 | 0.5278 | 0.5317 | 0.5907 | 0.5946 | 0.5948 | 0.5324 | 0.5554 |
| sim.30 | 0.5050 | 0.5050 | 0.5087 | 0.5654 | 0.5691 | 0.5696 | 0.4934 | 0.5366 |
| sra.AIS (holdout) | 0.6815 | 0.6815 | 0.6737 | 0.7834 | 0.7756 | 0.7781 | 0.6842 | 0.7997 |
| pos.AIS.10 | 0.7495 | 0.7495 | 0.7354 | 0.8631 | 0.8512 | 0.8578 | 0.8123 | 0.8927 |
| pos.AIS.30 | 0.7475 | 0.7475 | 0.7334 | 0.8683 | 0.8563 | 0.8630 | 0.8319 | 0.8910 |
| pos.S288C.10 | 0.7903 | 0.7903 | 0.8008 | 0.9949 | 0.9990 | 0.9990 | 0.7323 | 0.9235 |
| pos.S288C.30 | 0.7874 | 0.7874 | 0.7987 | 0.9949 | 0.9990 | 0.9990 | 0.7271 | 0.9259 |

Score B, median QVpred / median QVmax and the bp fraction with QVpred/QVmax >= 0.8, d98a430-equivalent (`ext`) vs `ext+mask`:
sim.30 21.45/23.67, 0.8412 vs 21.75/23.66, 0.8863; sra.AIS 26.30/47.54, 0.0907 vs 27.59/47.60, 0.0973; pos.S288C.30 31.15/47.88, 0.1633 vs 32.54/47.88, 0.2171.
For truths inside the panel QVmax is about 48 (an exact match), and QVpred stays near 27-33 even for correct calls, because the path interval the tool reports ends tens of bp short of the projected window (S288C#0#chrII:35932-100160: QVpred 33.9 for the correct S288C call, QVmax 51.1).

The PR (pangenome/impg#399, branch fix/genotype-locus-nodes, commit 22c3841 on main c1e1d32) keeps `ext+mask` with masking on by default (`--keep-shared-nodes` turns it off); the default build reproduces the `ext+mask` column in every sample.
`anc` is left out: it lowers the holdout (0.7834 to 0.7756 or 0.7781).
The remaining AIS error is candidate discovery: in pos.AIS.30, 40 windows are called AIS#1/AIS#1 or AIS#2/AIS#2, in 39 of them the other AIS haplotype is not a candidate, and its identity to the called one is 0.82 to 0.87 (a divergent region): few syncmers are shared, so its span is below 0.8 (S288C#0#chrVII:441094-500182: AIS#2 has 104 anchors, span 0.2948).
Without span and anchor minimums 33 of the 40 become heterozygous calls, but span 0 lets in spurious candidates elsewhere (pos.S288C.30 0.9949 to 0.7271).

CUP1 (S288C#0#chrVIII:213042-233213): d98a430 finds no candidate, S288C#0's own interval has 18 anchors and span 0.208 of the window, because the tandem CUP1 copies share their syncmers and `unique_anchor_hits` drops every syncmer repeated inside the window.
Measuring the span against the extent of the unique syncmers makes S288C#0 span 1.0, and S288C 30X reads get S288C/S288C (cosine 0.997548 without the mask, 0.997955 with it).
For BBF reads it stays a no-call: the other haplotypes carry fewer CUP1 copies (3 to 12 kb intervals) and fail the span minimum, and BBF reads touch none of S288C's 47 unmasked nodes.

### QV as COSIGT computes it

The user asked on 2026-12-11 to measure QV the way COSIGT does; genotype_qv.py (Score B above) clipped the called sequence to the path interval the tool reports, which is why a correct S288C call scored 33.9 against a best of 51.1.
How COSIGT builds the two sequences (COSIGT 4b345e6; paper Bolognini et al. 2026, Methods "Leave-zero-out: CMRGs" and "Leave-all-out: CMRGs"):
- Predicted: the whole path of each called haplotype in the region graph, written by `odgi paths -f` after `odgi flip --ref-flips` against the reference path, with the `_inv` suffix removed (workflow/rules/benchmark.smk:19-60, scripts/benchmark_prepare.sh:95-103). A path is one haplotype's whole allele: impg query of the region, blocks merged within 200 kb, kept when they span both 1 kb flanks (rules/impg.smk:64-78).
- True: the sample's own paths in the same flipped FASTA, matched by PanSN sample name, exactly two required, otherwise the sample is recorded as missing (benchmark_prepare.sh:76-93). In leave_zero_out the truth graph is the genotyping graph, in leave_all_out a separate graph that holds the held-out haplotypes (benchmark.smk:7-16).
- Orientation: only through odgi flip, compute_qv itself aligns forward only (scripts/compute_qv.cpp, edlib EDLIB_MODE_NW, QV = -10 log10(max(0.5, D) / alignment length)).
- Pairing: both pred-true pairings are scored and the one with the higher sum is kept (scripts/benchmark_qv.sh:69-90).
- Normalisation: only in leave_all_out, QVmax of each true haplotype is its best QV against every path of the genotyping graph, and QVfrac = (QV1 + QV2) / (QVmax1 + QVmax2) (benchmark_qv.sh:41-59, 95-100; paper: "QVmax = sum of the two best-matching QVs"). In leave_zero_out QVmax and QVfrac are NA.

cosigt_qv.py applies this to all three tools on one truth graph per region (11-cosigt-truth.sh: panel plus BBF, so BBF is the leave_all_out case and AIS and S288C are leave_zero_out cases whose QVmax is their own exact path), and computes QVmax and QVfrac for every sample.
COSIGT calls are allele names, so they map to paths directly.
An impg call is a mosaic of path intervals per phase: each phase takes the truth-graph path of the same contig that overlaps its rows (the most overlapping bp when several do), and the counts of phases that span several paths (`mosaic`) or none (`outside_graph`, scored with the called interval itself) are logged.
The S288C positive control has one S288C path (the reference interval), used as both true haplotypes (COSIGT would record it as missing).
Regions where COSIGT cannot build the genotyping graph (no assembly spans both 1 kb flanks) are excluded and counted.

Test on the 2 first-run regions (`qv-cosigt/first/`): the correct S288C/S288C call in chrII:500155-600177 now scores QV 53.01 for all three tools, equal to QVmax 53.01, and the BBF call AIS#2 + S288C#0 scores 22.32 and 21.69 against QVmax 22.43 and 22.41 (QVfrac 0.9815) for all three tools.
In CUP1 (chrVIII:213042-233213, 20171 bp) COSIGT's BBF call CIH#1/CIH#1 scores 0.65 per haplotype against QVmax 30.48 (QVfrac 0.0212), and impg has no call in its genome-wide windows.

### COSIGT vs impg

The 284 regions (`00-regions.sh`) are impg's own genotyping windows, with impg d98a430 on partitions of `impg partition -d 20k`.
Since 2026-12-27 the draft compares the two programs on the 538 windows of impg 71b79f3 with `-d 25k` (`/home/guarracino/git/impg-paper/experiments/fig4-independent-reads`), 257 of them the same as here.
impg genotype-infer turns each of the 124 partitions of partitions.ref-first.bed into windows from the rows on the contig of its first row (the longest S288C#0 row when the partition has one), merging rows that touch and naming separate blocks `<partition>#part<i>`; 113 partitions start with an S288C#0 row, which gives 289 S288C#0 windows, 2 of them on chrMT.
The other 446 of the 735 S288C#0 rows lie on another S288C#0 contig than the first row of their partition and give no window.
all.bed keeps the 284 windows with a d98a430 sim.30 call, after leaving out chrMT; the 3 windows without a sim.30 call are chrIV:1030749-1030770 (21 bp), chrX:459749-459769 (20 bp) and chrXV:3177-10984 (7807 bp).
Lengths: 63 to 130507 bp, median 30817.5 bp (the two middle values are 30665 and 30970), 44 under 10 kb.
The PR has no sim.30 call in 4 of them (chrII:347893-348196, chrII:643903-644295, chrIII:317822-320275, chrVII:1004347-1004650), the windows are the same.
CUP1 (chrVIII:213042-233213) is in first.bed only: in all.bed it lies inside the window chrVIII:200167-248365 (partition 47).

First run, 2 regions x 9 samples, COSIGT wall 2:00.64 (h:mm:ss), peak RSS 2398208 KiB (largest rule pggb_construct on chrII, 826.73 MB), sum of per-rule wall times 516.74 s.
impg genotype-infer per region: 0.58 to 3.98 s wall and 105088 to 120504 KiB peak RSS (genome-wide read mapping, once per sample, is extra: map pack 1.28 s and map gaf 1.38 s for sim.30, 9.48 s and 9.33 s for sra.AIS).
COSIGT input alignment with bwa-mem2 (whole genome, once per sample): index 9.08 s, sim.2 2.60 s, sim.30 23.01 s, sra.AIS 79.86 s.

| Region | Samples | COSIGT | impg d98a430 | impg PR |
|---|---|---|---|---|
| chrII:500155-600177 | BBF 2/5/10/30X | one_correct (AIS#2 + S288C#0) | one_correct | one_correct |
| chrII:500155-600177 | sra.AIS, pos.AIS.10/30 | both_correct | both_correct | both_correct |
| chrII:500155-600177 | pos.S288C.10/30 | both_correct | both_correct | both_correct |
| CUP1 | BBF 2/5/30X | none_correct (CIH#1/CIH#1) | no call | no call |
| CUP1 | BBF 10X | none_correct (AIS#2/CIH#1) | no call | no call |
| CUP1 | sra.AIS, pos.AIS.10 | one_correct (AIS#1 + S288C#0) | no call | sra.AIS none_correct (S288C/S288C), pos.AIS no call |
| CUP1 | pos.AIS.30 | one_correct (AIS#1 + CIH#1) | no call | no call |
| CUP1 | pos.S288C.10/30 | both_correct | no call | both_correct |

All 284 regions x 9 samples (`cosigt-runs/all/`): attempt 1 ran 2:09:56 (peak RSS 2406400 KiB) and stopped at 5621 of 18867 steps, because bedtools_getfasta wrote an empty FASTA for two regions where no assembly spans both 1 kb flanks (chrIX:9787-100178, 90391 bp; chrII:347893-348196, 303 bp, shorter than the two flanks) and samtools faidx exited 1 ("File truncated at line 1").
Attempt 2 resumes with `--keep-going` (13246 steps left) and leaves such regions without a COSIGT call; `10-compare-all.sh` then scores COSIGT and compares it per window with impg d98a430 and the PR (genome-wide mosaics; the PR has a sim.30 call in 280 of the 284 regions).

### Four tools on the 284 regions (score A, 2026-12-11 19:22 MST)

Regions (`results/four.bed`): all.bed with p2_part3 and p50 replaced by the regions COSIGT can build (experiments/genotype-candidates/adjusted.bed: chrII:346893-349196 and chrIX:39787-100178).
impg calls are the genome-wide genotype-infer windows for the 282 unchanged regions and `genotype-infer -r` for the 2 adjusted ones.
impg old default = the PR #399 build (a38babd, span minimum 0.8, no anchor ratio): its genome-wide calls are those of `variants/pr`, identical to the span 0.8 ratio 0 run of experiments/genotype-candidates.
impg new default = 0e25462 (PR #406, span minimum 0.3, anchor ratio 0.02), run here on all 9 samples (`variants/new-0e25462`): its calls are identical to the s0.3_r0.02 run of experiments/genotype-candidates in all 9 samples.
COSIGT has no call in 11 regions (144,327 bp; 7 of them under 1 kb), where no assembly spans both 1 kb flanks: chrII:0-7908, chrII:414523-414826, chrII:643903-644295, chrIII:0-82301, chrIII:332846-341580, chrIV:1359827-1360019, chrV:431608-431694, chrV:576314-576377, chrVI:228006-271539, chrVII:1004347-1004650, chrXII:599623-600135.

Score A on the 273 regions COSIGT can type (10,530,610 bp): both_correct bp fraction (both_correct regions).

| Sample | impg d98a430 | impg old | impg new | COSIGT |
|---|---|---|---|---|
| sim.2 | 0.4703 (129) | 0.5417 (140) | 0.5478 (142) | 0.4819 (137) |
| sim.5 | 0.4789 (135) | 0.5458 (145) | 0.5208 (142) | 0.5068 (144) |
| sim.10 | 0.5308 (144) | 0.5786 (156) | 0.5779 (155) | 0.5316 (150) |
| sim.30 | 0.5078 (143) | 0.5573 (151) | 0.5579 (152) | 0.5408 (151) |
| sra.AIS | 0.6775 (175) | 0.7803 (194) | 0.8102 (200) | 0.7258 (186) |
| pos.AIS.10 | 0.7461 (198) | 0.8608 (224) | 0.8900 (229) | 0.8069 (219) |
| pos.AIS.30 | 0.7441 (201) | 0.8659 (227) | 0.8958 (233) | 0.8093 (219) |
| pos.S288C.10 | 0.7924 (220) | 0.9956 (271) | 0.9995 (271) | 0.9945 (271) |
| pos.S288C.30 | 0.7895 (219) | 0.9956 (271) | 0.9995 (271) | 0.9951 (272) |

On all 284 regions (COSIGT no-calls counted as not right) the same columns are in `results/fourway.summary.tsv`; per region statuses and calls in `results/fourway.windows.tsv`; the set of tools right per region in `results/fourway.patterns.tsv`.
These fractions differ from the genome-wide table above because the region set and the denominator differ (284 regions here, the scored windows there).
impg new against COSIGT, per region (`results/agreement.new.summary.tsv`, regions where both have a call):
- sim.30: both right 134 regions (5,036,970 bp), only impg 18 (837,768 bp; chrI:100174-204079, impg AIS#1/AIC#0, COSIGT ABA#0/AIS#1), only COSIGT 17 (657,573 bp; chrX:210840-300150, impg CIH#1/AIS#2, COSIGT CIH#1/CIH#1), neither 104 (3,998,299 bp).
- sra.AIS: both 180 (7,561,348 bp), only impg 20 (970,270 bp; chrII:700167-813597, impg AIS#1/AIS#2, COSIGT AIS#1/S288C#0), only COSIGT 6 (82,138 bp; chrXV:200150-228237, impg AIC#0/AIS#2, COSIGT AIS#1/AIS#1), neither 67 (1,916,854 bp).
- pos.AIS.30: both 216, only impg 17 (951,473 bp), only COSIGT 3 (41,048 bp), neither 37 (1,056,246 bp).
- pos.S288C.30: both 270, only impg 1 (chrXII:448879-500169, COSIGT ABA#0/ABA#0), only COSIGT 2 (5,161 bp; chrIII:223472-226180, impg AIS#1/S288C#0), neither 0.

### Four tools on the 284 regions, QV as COSIGT computes it (2026-12-11 21:29 MST)

Truth graphs: COSIGT `TARGET=graph` on four.bed with BBF#1 and BBF#2 added to the panel (`cosigt-runs/truth-four`, 1:54:41 wall, peak RSS 990844 KiB), built for the same 273 regions as the genotyping graphs.
The QV is computed where COSIGT's benchmark computes it: the truth sample must have exactly 2 paths in the region graph.
AIS has 2 paths in 202 of the 273 regions (1 path in 65, 0 in 6); BBF in 250 (1 in 12, 0 in 10, 3 in 1); S288C has its single reference path in all 273, used twice.
So the AIS samples are scored on 202 regions, the BBF samples on 250 and the S288C positive controls on 273, the same regions for all four tools.
The 65 AIS regions with one path include chrII:700167-813597, where impg new is right and COSIGT is not by score A: a haplotype whose alignment does not span both 1 kb flanks as one block has no path, and COSIGT's QV skips the region.
impg phases whose called interval overlaps no graph path of the same contig are scored with the called sequence itself: per sample 20 to 22 regions for d98a430 on BBF, 13 for old, 16 to 18 for new, 3 to 17 on the positive controls (counts in the `fourway-qv.log` lines `pred_outside_graph`).

Per sample: median QVpred of the called haplotypes, median QVmax (best panel path per true haplotype, the same for all tools), bp fraction of regions with QVfrac >= 0.8 (`results/qv.summary.tsv`, per region `results/qv.regions.tsv`).

| Sample (regions) | QVmax | impg d98a430 | impg old | impg new | COSIGT |
|---|---|---|---|---|---|
| sim.2 (250) | 23.62 | 22.49, 0.8100 | 22.93, 0.9169 | 22.94, 0.8939 | 23.00, 0.9361 |
| sim.5 (250) | 23.62 | 22.57, 0.8202 | 22.91, 0.9209 | 22.89, 0.9255 | 23.03, 0.9331 |
| sim.10 (250) | 23.62 | 22.54, 0.8204 | 23.02, 0.9390 | 22.98, 0.9299 | 23.02, 0.9485 |
| sim.30 (250) | 23.62 | 22.51, 0.8165 | 22.98, 0.9371 | 22.96, 0.9205 | 23.07, 0.9413 |
| sra.AIS (202) | 48.00 | 46.62, 0.7503 | 47.03, 0.8396 | 47.04, 0.8451 | 46.72, 0.8055 |
| pos.AIS.10 (202) | 48.00 | 47.06, 0.8404 | 47.81, 0.9819 | 47.83, 0.9873 | 47.15, 0.9728 |
| pos.AIS.30 (202) | 48.00 | 47.07, 0.8489 | 47.87, 0.9881 | 47.87, 0.9935 | 47.41, 0.9671 |
| pos.S288C.10 (273) | 48.00 | 47.02, 0.7835 | 47.99, 0.9941 | 48.00, 0.9980 | 47.97, 0.9891 |
| pos.S288C.30 (273) | 48.00 | 47.02, 0.7805 | 47.99, 0.9941 | 48.00, 0.9980 | 47.97, 0.9898 |

COSIGT wall time on the 284 regions x 9 samples: 2:09:56 (attempt 1) plus 5:25:21 (attempt 2, resumed), peak RSS 2406400 KiB; impg 0e25462 genome-wide genotype-infer 5.27 s (sim.2) to 30.47 s (sra.AIS) per sample, peak RSS 351096 to 369864 KiB (read mapping not included in either).

