# Can the filter of `impg align` keep more homologs near the chromosome ends? (2026-12-28)

`impg align` keeps an alignment only when it is the best one for its place on both sequences (`--num-mappings 1:1`), and then only in chains of at least 10 kb.
A gene near a chromosome end has copies on other chromosomes, so the alignment to a second copy is the best for that copy and not for the gene, and the filter drops it.
We filtered the same FastGA alignments (2,401,058, 48 haplotypes) in 21 ways and counted the homologs of Supplementary Figure S2 again.

Even chromosomes, `-d 25k`, homologs that we find and returned bases outside the best copy (`tables/summary.tsv` has all filters, both halves and every kind of region):

| filter | all homologs (157,922) | bases outside | subtelomere homologs (8,522) | bases outside | S288C bases in partitions that mix chromosomes |
|---|---|---|---|---|---|
| default, 1:1 | 154,430 (97.8%) | 1.1% | 5,917 (69.4%) | 4.1% | 2,858,426 (23.5%) |
| `--num-mappings 2:2` | 154,967 (98.1%) | 2.4% | 6,427 (75.4%) | 9.0% | 4,880,363 (40.1%) |
| best on at least one of the two sequences | 155,139 (98.2%) | 2.9% | 6,568 (77.1%) | 12.0% | 4,564,993 (37.5%) |
| `--num-mappings 3:3` | 155,200 (98.3%) | 3.0% | 6,636 (77.9%) | 12.3% | 5,588,850 (46.0%) |
| `--no-filter` | 155,851 (98.7%) | 14.6% | 7,169 (84.1%) | 38.8% | 6,431,293 (52.9%) |

The last column comes from `impg partition -w 100000 -d 25k` (`tables/partition.tsv`): the bases of S288C (12,157,149) in partitions with at least 10 kb of two or more of its chromosomes.

- Every filter that finds more subtelomere homologs also returns more bases outside and puts more of S288C into partitions that mix chromosomes.
- `1:many` and `many:1` depend on the names: the file holds each pair of haplotypes once, with the haplotype whose name sorts later as the query. "Best on at least one of the two sequences" is the union of the two and does not depend on the names. sweepga has no option for it.
- A filter does not bring back all of them. 1,080 of the 2,605 subtelomere homologs that we miss have no alignment before the filter either, because FastGA uses a seed only when it occurs once in the haplotype (`/home/guarracino/git/impg-paper/experiments/supp-correctness-cost/README.md`).
- Not measured: graphs, human genotypes and wfmash alignments with 2:2 on this panel.

Run again on lambda01: `run.sh def none n2 n3 n5 n10 many m5k m2k n2m5k n3m5k n5m5k ani matches ov1 n2ov1 q1 t1 q1m5k q2`, then `run.sh either`, then `partition.sh def n2 either n3 none`.
