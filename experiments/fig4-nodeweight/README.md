# Fig. 4a-b with the SYNG node weight (impg #462)

Question (user, 2026-12-20): impg main 22ea631 (#462 merged) weights each syncmer node of the SYNG cosine by its rarity among the candidate haplotypes (`--node-weight sqrt-idf`, weight sqrt(ln(H/n)), H candidates, n candidates carrying the syncmer) by default. How do Fig. 4a (reads simulated from the left-out strain BBF) and Fig. 4b (public AIS reads) change, against the old unweighted cosine (`--node-weight none`) on the same build?

Example: at 30X, the fraction of window bp where both called haplotypes are correct goes from 0.5397 (unweighted) to 0.5846 (weighted).

## Inputs and commands

The draft Fig. 4 comes from `lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/analysis/yeast12nd/genotype` (impg a39d01a, `experiments/hapseeds/figures-run/data/yeast12nd`).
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
The new Fig. 4 (`drafts/bioinformatics-2027-01/fig/fig4-genotype.pdf`) is drawn by `fig4_only.py` (the Fig. 4 block of `experiments/figures/plot_figures.py`, unchanged) from `data/sqrt-idf`.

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
