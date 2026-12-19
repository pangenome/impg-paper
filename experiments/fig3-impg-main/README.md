# fig3-impg-main: Fig. 3 with impg main

The problem: the draft Fig. 3c-e came from the yeast12nd figure run with impg a39d01a (2026-12-12), and impg main has changed since then (povu 8178a33 via #449, syng-rs #452, panplexity #451/#453, deterministic sort by default #454).
We redid the Fig. 3c, 3d and 3e tables of yeast12nd (12 haplotypes) with impg 32933b8 and kept the commands, parameters and inputs (FASTA, PAFs, PGGB graph and VCF from lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235, checked by md5). Every other panel stays on /home/guarracino/git/impg-paper/experiments/hapseeds/figures-run/data/yeast12nd.

## Scripts
- `build.sh COMMIT` (octopus01): builds impg and copies it, with its helper binaries, to octopus01:/moosefs/guarracino/tools/impg-main-SHA7.
- `run.sh IMPGDIR SCRIPTS [THREADS]` (octopus07, 32 threads, STEPS chrV, laced, region, align). chrV runs `impg graph` and `gfa2vcf` on chrV, then `indel-concordance/strict-compare.sh` against PGGB. laced runs `impg index`, `partition -o gfa` and `lace` on wfmash giant:0.99, then `graph_var.py`. region runs `impg index` on the FastGA PAF, then `query -o gfa` and `gfa2vcf` on the 5 candidate regions. align runs `impg align` as a check against the a39d01a PAF.
- `partition.sh IMPGDIR SCRIPTS [THREADS]` (octopus07): Fig. 3b, `impg index` and `impg partition -w 100000 -d 20k -o bed` on the 3 wfmash PAFs (md5-checked), as yeast235/06-graph.sh. With 32933b8 (2026-12-19) the 3 partitions.bed files are byte-identical to a39d01a (md5 fefc4642036c, 3ba1b2bd0d3b, 572f13b9f168), so Fig. 3b does not change. Tables in results/partition/.
- `finish.sh SHA7` (laptop): copies the tables to `results/`, replaces the impg tables of Fig. 3c-e in a copy of the yeast12nd data, and draws Fig. 3 into `fig/` and the draft.

## Fig. 3b: agreement of the regions with all pairs
Fig. 3b shows, for each wfmash alignment set (all pairs, sparse 5 nearest = tree:5:2:0.05, sparse 2 nearest = giant:0.99), the bp-pair agreement with all pairs, computed from partitions.bed.
Definition: n_PQ is the bp of all sequences that lie in region P with all pairs and in region Q with the sparse set. The agreement is sum over P,Q of n_PQ^2 divided by sum over P of n_P^2, so it is the fraction of the pairs of bp that all pairs puts in one region that the sparse set also puts in one region.
yeast12nd (impg a39d01a partitions): all pairs 100%, sparse 5 nearest 96.7%, sparse 2 nearest 65.8% (the reverse direction, pairs the sparse set puts together that all pairs also puts together: 97.2% and 90.4%).
A stricter per-bp definition (the region of the bp holds the same set of contigs as with all pairs) gives 84.2% and 32.2%, because one extra short contig in a region (for example CBS432#0#chrXIV in the region of ABA#0#chrIV 0-100,013 with sparse 5 nearest) makes every bp of that region differ, so we did not use it.

## impg 69a9964 (2026-12-19)
We redid Fig. 3b-e with impg main 69a9964 (#457, smoothing keeps inversions; sweepga 81ee448, #72) on octopus07, 32 threads, same inputs and commands, `--deterministic` (6f7c8d3 made Hogwild the default again).
Commands: `W=/moosefs/guarracino/tmp/impg-paper/fig3-69a9964-build build.sh 69a9964758c1`, then octopus07:/scratch/guarracino/tmp/impg-paper/fig3-69a9964/chain.sh (partition.sh, run.sh STEPS=chrV, run.sh STEPS='laced region align', mem.sh for 69a9964 and 32933b8), then `finish.sh 69a9964`.
The 32933b8 tables stay in git (commits 3cec22f, 15b6aaa, 2704266). `mem.sh` measured wall time and peak memory of both builds in one session (results/mem/SHA7/mem.tsv).
The chrV graph is byte-identical to run AB of indel-concordance/results/invpr (md5 6086fd2f), and the 32933b8 one to run main (a17835e2): 66 of 70 SyRI inversions inverted (was 0), largest LV=0 site 108,235 bp at 386,530 (was 170,402 at 80,768).
Fig. 3b partitions.bed are byte-identical. With the smaller LV=0 sites, impg vcfwave took 30 min (32933b8: 11.6 h, 39 GB output).
New false negatives of impg against minimap2 (rtg vcfeval per haplotype, ti) sit in S288C 400-500 kb of CR85#0, IFO1802#0 and ZP591#0 (2,922, 2,743 and 3,130 in 450-500 kb), inside the 108,235 bp LV=0 site.
