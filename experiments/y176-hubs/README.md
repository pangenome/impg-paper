# y176 hubs: which graph stage collapses short sequence into 1-bp hub nodes

Problem: in the 176-haplotype chrV graph, the S288C path walks the same 1-bp node hundreds of times, and povu then makes one outermost (LV=0) site over almost all of chrV (experiments/indel-concordance/README.md, "y176 chromosome-wide site").
Example: in the 4c9ab4f final graph, S288C visits node 6273 (1 bp) 358 times; in yeast12 chrV the most-visited S288C node has 6 visits.

Hub metric (`hubs.py`): S288C max visits per node, number of S288C nodes visited at least 50 times (and their visits), length of the most-visited node, median and max over all paths of the per-path max visits.
`hubs.py` reproduces the numbers of the indel-concordance README on the old graphs: y176 impg 77172f9 max 388, 15 nodes with at least 50 visits (2,475 visits), 16,281 nodes revisited; yeast12nd impg a39d01a max 11.

## Method (2026-12-16, lambda01, impg 4c9ab4f = pangenome/impg main)

impg has no option to write the graph between stages (`--debug-dir` writes only the FASTA and the raw and filtered PAFs).
`stage_dump.rs` is a debug driver built as an example of an unmodified 4c9ab4f checkout (`00-build.sh`); it calls the same public functions as `impg graph` (pggb engine, `commands::graph::pggb_from_fasta`) at the CLI defaults and `--deterministic`, and writes a GFA after each stage.
Check: on yeast12 its final GFA is byte-identical to `impg graph` (md5 448c2dadd26a for both); on y176 the control of `04-fix-graphs.sh` (`impg graph --paf-file`) gives the same hub metric as the driver's final GFA (878,318 nodes, max 358).
Stages: 1-seqwish (alignment, filter, seqwish transitive closure, unchop), 1n-seqwish-norm (1 plus gfaffix and sort, a control), 2-sorted, 3-pass1 (POA smoothing 700 bp), 3-pass2 (1,100 bp), 4-final (gfaffix, sort).
Unchop merges only nodes that all paths cross together, so it does not change the visit count of a node: we measure after unchop.
Inputs: yeast12 = lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/analysis/yeast12nd/graph/chrV/chrV.fa.gz (21 contigs, 12 haplotypes); y176 = lambda01:/scratch/guarracino/tmp/impg-paper/indels/y176/chrV/chrV.fa.gz (260 contigs, 170 haplotypes, 96,616,436 bp).
Outputs: lambda01:/scratch/guarracino/tmp/impg-paper/y176-hubs/{yeast12,y176}/; tables in results/.

## Result 1: seqwish creates the hubs, smoothing only splits them (`01-stages.sh`, results/*/hubs.tsv)

| set | stage | nodes | S288C max visits | top node bp | S288C nodes >= 50 visits (visits) | path max visits median / max |
|---|---|---|---|---|---|---|
| yeast12 | 1-seqwish | 74,873 | 27 | 1 | 0 (0) | 19 / 27 |
| yeast12 | 1n-seqwish-norm | 75,339 | 21 | 1 | 0 (0) | 13 / 21 |
| yeast12 | 3-pass1 | 330,727 | 9 | 2 | 0 (0) | 5 / 9 |
| yeast12 | 3-pass2 | 317,066 | 6 | 4 | 0 (0) | 4 / 9 |
| yeast12 | 4-final | 316,448 | 6 | 1 | 0 (0) | 4 / 9 |
| y176 | 1-seqwish | 351,141 | 2,144 | 1 | 11 (3,805) | 1,206 / 4,019 |
| y176 | 1n-seqwish-norm | 340,788 | 1,263 | 1 | 18 (3,356) | 681 / 2,375 |
| y176 | 3-pass1 | 948,521 | 403 | 1 | 20 (2,585) | 218 / 730 |
| y176 | 3-pass2 | 880,558 | 358 | 1 | 17 (2,316) | 199 / 663 |
| y176 | 4-final | 878,318 | 358 | 1 | 17 (2,316) | 199 / 663 |

2-sorted has the same metric as 1-seqwish in both sets.
All 2,316 visits of the 17 final hubs lie within 100 bp of a visit of the 11 seqwish hubs (2,272 at the same base; `hubpos.py`).
The y176 driver run took 1,478 s and 35.6 GB (64 threads); `impg gfa2vcf` on its final GFA gives 116,442 records, 1,753 at LV=0, the longest 521,151 bp (S288C 61,677 to 582,827, 120 ALT), against 25,438 LV=0 records and longest 94,844 bp on yeast12.

## Result 2: the hubs are in the alignments, through chains of alignments (`pafhubs.py`)

`pafhubs.py` repeats seqwish's closure on the filtered PAF: exact-match runs ('=' runs of FastGA cigars) of at least 23 bp, as `--min-match-len 23` keeps them, followed base by base from the first S288C visit of a hub.
On yeast12 the S288C positions reached equal the seqwish visits for all 5 top hubs.
On y176 they equal them for 9 of 15 hubs; for the other 6 the alignment closure reaches more S288C positions than seqwish puts in one node (hub 15598: 2,309 positions against 2,144 visits; hubs 20600 and 20601 have the same closure of 105 positions, 49 + 56 visits), so seqwish splits some classes (not checked why; y176 has 96.6 Mbp of sequence, above the 10 Mbp `--transclose-batch`, yeast12 6.8 Mbp, below).
Hub 15598 (y176): its closure holds 309,156 bases of 247 sequences and 2,309 S288C positions in 29 groups more than 1 kb apart, spanning 513,148 bp; the longest chain from the first visit needs 34 alignment hops.
Short matches are not the cause: every S288C hub visit lies in an exact-match run of at least 23 bp, median 203 bp for hub 15598.
Far hops (`results/y176/records.run1.tsv`): we project both ends of every hop on S288C through the longest alignment of that sequence with S288C; 876 of the 5,703 records in the chains of the 15 hubs join bases whose projections are more than 10 kb apart (10,493 hops).
These 876 records are short and mostly inverted: median length 337 bp (quartiles 315 and 2,745), 571 shorter than 1 kb, 723 on the minus strand; the 4,827 records with only local hops have median length 2,274 bp.
The two records used most often are 323 and 335 bp long (695 and 692 hops); others are 5,927 to 5,971 bp long. Which repeat family these are is not checked.
So the mechanism: FastGA aligns dispersed repeat copies at different chrV positions of different haplotypes (an alignment to a copy at another position, kept by the filter), transitive closure chains these with the collinear alignments, and within each copy the many slightly shifted alignments of 170 haplotypes merge different bases into one class, which becomes a 1-bp node that S288C visits once per merged base.
On yeast12 the same happens at a smaller scale: hub 3958 joins S288C 81,441 and 143,171 through one 64-bp inverted record (S288C 81,404-81,468 to AIC 128,214-128,276, dv 0.078), and the other hubs are tandem repeats spanning 21 to 27 bp, merged by the reciprocal records of one pair (A to B and B to A) that place the gap at different repeat units.
`hubs_direct.tsv` of the first y176 run counted a partner base twice when two records aligned it to the same visit; the corrected rerun (`partner_bases_on_2plus_visits` = partner bases aligned directly to at least 2 different visits) was running at the end of this session; on yeast12 it gives 0 for the 3 tandem hubs and 16 for hubs 3958 and 3959.

## Result 3: candidate fixes (`02-fixes.sh` seqwish stage, `04-fix-graphs.sh` full graph)

Seqwish stage (`impg graph --gfa-engine seqwish --paf-file` the filtered PAF, gfaffix and sort; control equal to 1n-seqwish-norm in both sets):

| y176 variant | nodes | node bp | S288C max visits | nodes >= 50 visits (visits) | yeast12 max visits |
|---|---|---|---|---|---|
| control | 340,788 | 4,637,936 | 1,263 | 18 (3,356) | 21 |
| --min-match-len 47 | 241,227 | 6,041,206 | 613 | 6 (1,038) | 11 |
| --min-match-len 101 | 180,574 | 7,842,229 | 102 | 2 (191) | 12 |
| --min-map-length 1000 | 342,747 | 4,779,881 | 308 | 11 (1,188) | 15 |
| --min-map-length 5000 | 339,405 | 5,602,359 | 82 | 3 (192) | 15 |
| --repeat-max 1 | 385,109 | 4,895,809 | 3 | 0 (0) | 2 |
| --min-repeat-dist 10000 | 378,075 | 4,789,828 | 17 | 0 (0) | 4 |

Node bp is the sequence the graph keeps: more node bp means less sequence merged.
Full graph, y176 (two smoothing passes, gfaffix, sort, then `impg gfa2vcf`):

| variant | S288C max visits | nodes >= 50 visits | LV=0 records | longest LV=0 REF |
|---|---|---|---|---|
| control | 358 | 17 | 1,753 | 521,151 bp (61,677-582,827) |
| --min-map-length 5000 | 59 | 1 | 1,222 | 480,199 bp (59,088-539,286) |
| --repeat-max 1 | 28 | 0 | 1,353 | 521,415 bp (61,677-583,091) |
| --min-repeat-dist 10000 | 73 | 4 | 1,269 | 521,422 bp (61,668-583,089) |

None of the three options removes the chromosome-wide LV=0 site: with --repeat-max 1 S288C visits no node more than 28 times, yet the longest LV=0 site still spans 521,415 bp. So the hubs are not what makes povu close the outermost site only near the chromosome ends. yeast12 holdout (results/yeast12.fix-graphs.lv0.tsv): longest LV=0 site 94,844 bp (control), 117,274 (--min-map-length 5000), 105,466 (--repeat-max 1), 72,443 (--min-repeat-dist 10000).

So removing short alignments cuts the hubs from 358 to 59 visits but leaves a 480 kb outermost site: hubs are not the only cycles that make the site.
