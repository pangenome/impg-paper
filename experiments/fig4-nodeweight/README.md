# Fig. 4a-b with the SYNG node weight (impg #462)

Question (user, 2026-12-20): impg main 22ea631 (#462 merged) weights each syncmer node of the SYNG cosine by its rarity among the candidate haplotypes (`--node-weight sqrt-idf`, weight sqrt(ln(H/n)), H candidates, n candidates carrying the syncmer) by default. How do Fig. 4a (reads simulated from the left-out strain BBF) and Fig. 4b (public AIS reads) change, against the old unweighted cosine (`--node-weight none`) on the same build?

Example: at 30X, the fraction of window bp where both called haplotypes are correct goes from 0.5397 (unweighted) to 0.5846 (weighted).

## Inputs and commands

On 2026-12-20 the draft Fig. 4 came from `lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/analysis/yeast12nd/genotype` (impg a39d01a, `experiments/hapseeds/figures-run/data/yeast12nd`).
Since 2026-12-27 the regions and the numbers of Fig. 4a and 4b come from `/home/guarracino/git/impg-paper/experiments/fig4-independent-reads` (impg 71b79f3, `impg partition -d 25k`), and every number of this README is from `-d 20k`.
We reran `experiments/yeast235/08-genotype.sh` with impg 22ea631 (`lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/impg-22ea631`) on the same FASTA, reads, packs and partitions (md5 equal), once with `--node-weight none` and once with the default (`run.sh`).
We scored both against the truth of the draft (FastGA eval alignment of impg e1aad21, scored with impg d98a430, `rescore12nd.sh`).
Check: 22ea631 `--node-weight none` gives the draft calls and mosaics row for row in 5 of 5 samples, and its Fig. 4 PDF renders pixel-identical to the draft PDF.
Host: lambda01, cores 64-127, 32 threads, every run.

## Results (`fig4.compare.tsv`)

| sample | both correct, draft a39d01a | 22ea631 none | 22ea631 sqrt-idf | NO_CALL windows none / sqrt-idf | genotype-infer wall s none / sqrt-idf |
|---|---|---|---|---|---|
| BBF 2X | 0.5194 | 0.5194 | 0.5612 | 166 / 202 | 7.50 / 8.96 |
| BBF 5X | 0.5061 | 0.5061 | 0.5749 | 150 / 184 | 8.34 / 9.87 |
| BBF 10X | 0.5522 | 0.5522 | 0.5818 | 147 / 179 | 9.05 / 10.48 |
| BBF 30X | 0.5397 | 0.5397 | 0.5846 | 142 / 175 | 13.12 / 14.24 |
| AIS 106X | 0.7959 | 0.7959 | 0.8147 | 95 / 130 | 31.91 / 33.91 |

Peak RSS of genotype-infer: 371 to 386 MB with both weights. Fig. 4b: 597 windows drawn on S288C#0 and 30 on other contigs (draft) against 559 and 9 (sqrt-idf).
The Fig. 4 of 2026-12-20 (`drafts/bioinformatics-2027-01/fig/fig4-genotype.pdf`) was drawn by `fig4_only.py` (the Fig. 4 block of `experiments/figures/plot_figures.py`, unchanged) from `data/sqrt-idf`.

## NO_CALL rows caused by the weight (`nocall.py`, `data/nocall.summary.tsv`, `data/nocall.windows.tsv`)

A window is weight-caused when sqrt-idf writes "zero coverage over candidate graph features" and none calls it: 39, 40, 38, 39 (BBF 2X to 30X) and 59 (AIS) windows.
Two causes: all node weights are zero (16, 22, 22, 24, 49 windows), or the sample has no reads on the few weighted syncmers (the rest).
All weights zero: with one candidate (9, 14, 14, 16, 37 windows) or with several candidates that all spell the same syncmer walk (7, 8, 8, 8, 12 windows, every one of them).
In none of the 215 windows do candidates carry a syncmer at different copy numbers, and no pair of candidates with equal syncmer counts has different adjacent syncmer pairs.
So these candidates are identical in sequence up to 55 bp at the ends (closed syncmers of 63 bp, starts at most 55 bp apart, SIFT Theorem 1), and neither copy-aware weights nor edge features can separate them.
Over all 685 yeast regions with candidates (`data/diag.tsv`): 21 regions have syncmers on every candidate at different copy numbers (209 syncmers); 1,037 of 10,664 candidate pairs have equal syncmer counts, of them 1,006 the same walk and 31 different walks, with 0 different adjacent pairs.
Proposal (not implemented): when the weighted sample vector is zero, rank that region with the unweighted cosine. On the windows above, the unweighted calls were both correct on 3,426, 4,574, 4,271, 4,271 and 2,538 bp (at most 0.0004 of the 12,081,325 scored bp), and AIS one correct on 221,007 bp; this estimate keeps the neighbouring mosaic windows fixed.

## Four cosine variants on yeast (`variants.sh`, prototype proto/syng-cn-edges)

| sample | 0 = sqrt-idf | a = copy-aware df | b = 0 + edges | ab |
|---|---|---|---|---|
| BBF 2X | 0.5612 | 0.5612 | 0.5471 | 0.5542 |
| BBF 5X | 0.5749 | 0.5749 | 0.5727 | 0.5727 |
| BBF 10X | 0.5818 | 0.5862 | 0.5709 | 0.5753 |
| BBF 30X | 0.5846 | 0.5855 | 0.5827 | 0.5867 |
| AIS 106X | 0.8147 | 0.8123 | 0.8173 | 0.8173 |

Variant 0 gives the 22ea631 sqrt-idf calls row for row (5 of 5 samples).

Scripts: `run.sh`, `variants.sh`, `rescore12nd.sh`, `nocall.py`, `tables.py`, `fig4_only.py`; tables in `data/`.

## impg PR #463: unweighted cosine when the weighted sample is zero (user 2026-12-21)

Problem: with `--node-weight sqrt-idf`, a region where the sample has no reads on any syncmer of weight > 0 (for example every candidate carries the same syncmers) was a NO_CALL.
PR pangenome/impg#463 (branch `genotype/sqrt-idf-zero-fallback`, head 07f94a0) ranks such a region with the unweighted cosine and logs a warning (SYNG path in `rank_syng_sqrt_idf`, graph path in `idf_weight_vectors`).
We ran it with the default weight on the Fig. 4 inputs of `run.sh` (`fallback.sh`, lambda01, cores 64-127, 32 threads) and scored it against the draft truth as `rescore12nd.sh` (`fallback.compare.tsv`, `data/fallback/`).

| sample | NO_CALL windows 22ea631 sqrt-idf / PR | both correct bp 22ea631 / PR | both correct fraction 22ea631 / PR |
|---|---|---|---|
| BBF 2X | 202 / 166 | 6,780,505 / 6,783,931 | 0.5612 / 0.5615 |
| BBF 5X | 184 / 150 | 6,945,715 / 6,950,289 | 0.5749 / 0.5753 |
| BBF 10X | 179 / 147 | 7,029,385 / 7,033,656 | 0.5818 / 0.5822 |
| BBF 30X | 175 / 142 | 7,062,837 / 7,067,108 | 0.5846 / 0.5850 |
| AIS 106X | 130 / 95 | 9,627,150 / 9,629,688 | 0.8147 / 0.8149 |

The PR has as many NO_CALL windows as `--node-weight none` in 5 of 5 samples, and its call rows differ from 22ea631 sqrt-idf in 39, 40, 38, 39 and 59 rows, the weight-caused NO_CALL windows of `nocall.py`. The gain in both-correct bp (3,426, 4,574, 4,271, 4,271, 2,538) equals the estimate above.
Fig. 4 drawn by `fig4_only.py` from `data/fallback` (PDF not committed, not copied to the draft until the PR is merged): panel a label 5X 0.57 -> 0.58, panel b "9 windows outside S288C#0 contigs not drawn" -> "30 windows", and fewer no-call bp in the AIS bar.

Human r461 inputs (`human-check.sh`, PR binary md5 23ab424f in the Ubuntu 24.04 sandbox): graph path `genotype cos` on every kept pack (pilot FastGA, wfmash, wfmash k101: 1,630 each; holdout FastGA, wfmash: 4,890 each; tux09) gives the r461 call rows in 14,670 of 14,670 sample-regions, with 0 fallback warnings.
SYNG path `genotype-infer` on every kept r461 holdout pack (22 chromosomes x 15 samples, tux07) gives the #462 default call rows in 330 of 330 chromosome-samples, with 0 fallback warnings (`data/fallback/human.graph.check.tsv`, `data/fallback/human.syng.check.tsv`).

Scripts: `fallback.sh`, `human-check.sh`; table `fallback.compare.tsv`.

## impg main 9d150ec: #463 and #464 merged, Fig. 4 with the defaults (user 2026-12-21)

impg main 9d150ec (pangenome/impg, 2026-12-21) has the sqrt-idf weight (#462), the unweighted-cosine fallback when the weighted sample is zero (#463) and edge features (adjacent syncmer pairs of the read walks) on by default when `--gaf` is given (#464, `--no-edge-features` turns them off).
We built it on lambda01 (`lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/impg-9d150ec`, binary md5 9581a200) and ran `fallback.sh` with `C=9d150ec OUT=r464` (same inputs and `genotype-infer` command, cores 64-127, 32 threads), scored as `rescore12nd.sh` (`data/r464/`).

| sample | both correct fraction: 22ea631 sqrt-idf / prototype b (edges, no fallback) / 9d150ec | both correct bp 9d150ec | NO_CALL windows: prototype b / 9d150ec | genotype-infer wall s |
|---|---|---|---|---|
| BBF 2X | 0.5612 / 0.5471 / 0.5473 | 6,612,524 | 202 / 166 | 8.28 |
| BBF 5X | 0.5749 / 0.5727 / 0.5730 | 6,922,991 | 183 / 150 | 9.80 |
| BBF 10X | 0.5818 / 0.5709 / 0.5713 | 6,901,648 | 178 / 147 | 10.61 |
| BBF 30X | 0.5846 / 0.5827 / 0.5830 | 7,043,623 | 174 / 142 | 14.56 |
| AIS 106X | 0.8147 / 0.8173 / 0.8175 | 9,661,066 | 130 / 95 | 29.97 |

Check against the prototype (`data/r464/protob.check.tsv`): the 9d150ec call rows differ from prototype variant b (`variants.sh`, 22ea631 + edges, without #463) in 39, 39, 37, 38 and 59 of 761 rows, and every differing row is a window with the #463 fallback warning (184, 162, 153, 149 and 117 warned windows, the others stay NO_CALL because the unweighted sample is zero too).
Peak RSS of genotype-infer 414 to 457 MB.
Fig. 4 (`fig4_only.py` on a mirror of `experiments/hapseeds/figures-run/data/yeast12nd` with `genotype/` from `data/r464`): panel a labels 0.55, 0.57, 0.57, 0.58 and 0.82, panel b 597 windows drawn on S288C#0 and 30 on other contigs. Text sizes in the PDF (7.0 x 3.05 in): 7.3, 7.5 and 10.5 pt (PyMuPDF), no overlapping labels in the 200 dpi render (`data/r464/fig4-genotype.png`).
Copied to `drafts/bioinformatics-2027-01/fig/fig4-genotype.pdf`.
