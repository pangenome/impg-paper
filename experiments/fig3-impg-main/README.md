# fig3-impg-main: Fig. 3 with impg main

The problem: the draft Fig. 3c-e came from the yeast12nd figure run with impg a39d01a (2026-12-12), and impg main has changed since then (povu 8178a33 via #449, syng-rs #452, panplexity #451/#453, deterministic sort by default #454).
We redo the tables of yeast12nd (12 haplotypes) with impg main and keep the inputs (FASTA, PAFs, PGGB graph and VCF from lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235, checked by md5).
The tables that the figure reads are in /home/guarracino/git/impg-paper/experiments/figures/data/yeast12nd, one copy of each. `results/` holds only tables that no figure reads.

| Panel | Table in yeast12nd/ | impg | Merge distance | Script |
|---|---|---|---|---|
| 3b | graph/wfmash.{none,tree_5_2_0.05,giant_0.99}.paf/{partitions.bed,partition.stats.tsv} | 71b79f3 | 25 kb | partition.sh |
| 3c, laced | graph/var/laced.{windows,haplotypes}.tsv, graph/wfmash.giant_0.99.paf/laced.check.tsv | 71b79f3 | 25 kb | run.sh, step laced |
| 3c, impg | graph/var/impg.{windows,haplotypes}.tsv | 69a9964, same graph with 71b79f3 | none (`impg graph`) | run.sh, step chrV |
| 3c, PGGB | graph/var/pggb.{windows,haplotypes}.tsv | none (PGGB) | none | yeast235/06-graph.sh, figures/run.sh |
| 3d | graph/chrV/strict/strict.tsv | 69a9964, same VCF with 71b79f3 | none | strict-vcfbub.sh |
| 3e | region/regions.tsv | 71b79f3 | 25 kb | yeast235/05-region.sh |

## Scripts
- `build.sh COMMIT` (octopus01): builds impg and copies it, with its helper binaries, to octopus01:/moosefs/guarracino/tools/impg-main-SHA7.
- `run.sh IMPGDIR SCRIPTS [THREADS]` (octopus07, 32 threads, STEPS chrV, laced, region, align). `MERGE_D` sets the merge distance (25k), `W` the output folder. chrV runs `impg graph` and `gfa2vcf` on chrV, then `indel-concordance/strict-compare.sh` against PGGB. laced runs `impg index`, `partition -o gfa` and `lace` on the 4 PAF sets, then `gfa_check.py` and `graph_var.py`. region runs `impg index` on the FastGA PAF, then `query -o gfa` and `gfa2vcf` on the 5 candidate regions: it checks the counts of Fig. 3e on a second host and gives the VCFs of paper-placeholders/y4-run.sh. align runs `impg align` as a check against the a39d01a PAF.
- `partition.sh IMPGDIR SCRIPTS [THREADS]` (octopus07, same `MERGE_D` and `W`): Fig. 3b, `impg index` and `impg partition -w 100000 -d 25k -o bed` on the 3 wfmash PAFs (md5-checked), as yeast235/06-graph.sh.
- `finish.sh W OUT` (laptop): copies the tables from the folder W of octopus07 into yeast12nd/, and draws the figures into OUT.
- `mem.sh`: wall time and peak memory of the commands of run.sh and partition.sh. No sentence, table or figure of the draft uses its values (we searched drafts/bioinformatics-2027-01 on 2026-12-27), so we did not run it with 25 kb. `results/mem/` has 32933b8 and 69a9964 with 20 kb (partition) and 10 kb (regions).

## Fig. 3b: agreement of the regions with all pairs
Fig. 3b shows, for each wfmash alignment set (all pairs, sparse 5 nearest = tree:5:2:0.05, sparse 2 nearest = giant:0.99), the bp-pair agreement with all pairs, computed from partitions.bed.
Definition: n_PQ is the bp of all sequences that lie in region P with all pairs and in region Q with the sparse set. n_P is the sum of n_PQ over Q, so bp of P in no region of the sparse set do not count (0 bp for 5 nearest, 85,793 bp for 2 nearest). The agreement is sum over P,Q of n_PQ^2 divided by sum over P of n_P^2, so it is the fraction of the pairs of bp that all pairs puts in one region that the sparse set also puts in one region.
yeast12nd, the same with 20 kb and 25 kb: all pairs 100%, sparse 5 nearest 96.7%, sparse 2 nearest 65.8% (the reverse direction, pairs the sparse set puts together that all pairs also puts together: 97.2% and 90.4%).
A stricter per-bp definition (the region of the bp holds the same set of contigs as with all pairs) gives 84.2% and 32.2%, because one short contig more or less makes every bp of a region differ, so we did not use it. For example, the region of ABA#0#chrIV 0-100,013 holds 11,813 bp of CBS432#0#chrXIV with all pairs and none with sparse 5 nearest.

## impg 69a9964 (2026-12-19)
We redid Fig. 3b-e with impg main 69a9964 (#457, smoothing keeps inversions; sweepga 81ee448, #72) on octopus07, 32 threads, same inputs and commands, `--deterministic` (6f7c8d3 made Hogwild the default again).
Commands: `W=/moosefs/guarracino/tmp/impg-paper/fig3-69a9964-build build.sh 69a9964758c1`, then octopus07:/scratch/guarracino/tmp/impg-paper/fig3-69a9964/chain.sh (partition.sh, run.sh STEPS=chrV, run.sh STEPS='laced region align', mem.sh for 69a9964 and 32933b8), then `finish.sh 69a9964` (the finish.sh of commit e7af3b9).
The 32933b8 tables stay in git (commits 3cec22f, 15b6aaa, 2704266). `mem.sh` measured wall time and peak memory of both builds in one session (results/mem/SHA7/mem.tsv).
The chrV graph is byte-identical to run AB of indel-concordance/results/invpr (md5 6086fd2f), and the 32933b8 one to run main (a17835e2): 66 of 70 SyRI inversions inverted (was 0), largest LV=0 site 108,235 bp at 386,530 (was 170,402 at 80,768).
Fig. 3b partitions.bed are byte-identical. With the smaller LV=0 sites, impg vcfwave took 30 min (32933b8: 11.6 h, 39 GB output).
New false negatives of impg against minimap2 (rtg vcfeval per haplotype, ti) sit in S288C 400-500 kb of CR85#0, IFO1802#0 and ZP591#0 (2,922, 2,743 and 3,130 in 450-500 kb), inside the 108,235 bp LV=0 site.

## Fig. 3d with vcfbub -l 0 -a 10000 on both VCFs (2026-12-20)
The problem: the strict step kept only the LV=0 records of both VCFs, so one long top-level site hides its children, for example the impg 108,235 bp site at 386,530 (impg recall against minimap2 in S288C 380-500 kb 0.7095) and the PGGB 70,247 bp site at 386,134.
We now run `vcfbub -l 0 -a 10000` (vcfbub 0.1.0, 7728965) on both raw VCFs, as PGGB does for its decomposed VCF: `STRICT_POP=vcfbub` of indel-concordance/01-normalize.sh (default `lv0`, the old filter), run by `strict-vcfbub.sh` on octopus07 with the same inputs and vcfwave -t 24 as the LV=0 run, then `STRICT_POP=vcfbub finish.sh 69a9964` (the finish.sh of commit e7af3b9).
impg keeps 31,902 of 60,316 records (identical to impg PR #459 `--max-allele-length 10000`), PGGB 50,186 of 75,193 (LV=0 only: 43,673).
Tables: strict.tsv (Fig. 3d) in experiments/figures/data/yeast12nd/graph/chrV/strict/, and in results/strict-vcfbub/ hapwin.tsv (hapwin.py: rtg vcfeval per haplotype, pi/ti/tp, whole chrV and S288C windows, lv0 and vcfbub runs), vcfwave.tsv and vcfwave.lv0.tsv (seconds, max RSS kB per call); plot log results/plot.vcfbub.log.
| number | LV=0 | vcfbub |
|---|---|---|
| strict SNV impg / PGGB / shared | 84,194 / 88,311 / 82,185 | 90,600 / 91,306 / 87,837 |
| strict indel impg / PGGB / shared | 11,250 / 12,243 / 8,724 | 12,058 / 12,482 / 8,982 |
| indel precision vs minimap2 impg / PGGB (panel) | 0.9810 / 0.9770 | 0.9793 / 0.9749 |
| chrV all, impg vs minimap2 precision / recall | 0.9969 / 0.9458 | 0.9958 / 0.9918 |
| chrV all, PGGB vs minimap2 precision / recall | 0.9977 / 0.9894 | 0.9966 / 0.9965 |
| chrV all, impg vs PGGB precision / recall | 0.9890 / 0.9443 | 0.9927 / 0.9870 |
| 380-500 kb, impg vs minimap2 recall / precision | 0.7095 / 0.9972 | 0.9941 / 0.9904 |
| 380-500 kb, PGGB vs minimap2 recall / precision | 0.9694 / 0.9986 | 0.9961 / 0.9921 |
| vcfwave impg / PGGB (s, GiB) | 1,539.5, 38.6 / 888.3, 18.7 | 117.1, 1.42 / 154.0, 1.85 |
ABA#0 gets 168 (impg) and 172 (PGGB) false positives against minimap2 in S288C 444-449 kb (0 with LV=0), so ABA precision in 380-500 kb drops 0.9881 -> 0.7667 (impg) and 0.9898 -> 0.7540 (PGGB): both graphs, not only impg.
The PGGB 70,247 bp site (386,134-456,380) gets back its calls: PGGB recall against minimap2 there 0.0000 -> 1.0000 for CR85#0 (167 FN -> 0), IFO1802#0 (161 -> 0) and ZP591#0 (168 -> 0).

## `-d 25k`, impg 71b79f3 (2026-12-27)
The paper uses one merge distance, 25 kb (`-d`: impg joins two pieces of one sequence that lie closer than this). Before, Fig. 3b and 3c had 20 kb, and Fig. 2 and 3e had 10 kb.
We ran the old and the new distance with the same impg binary, the PORTABLE build of octopus01:/moosefs/guarracino/tools/impg-main-71b79f3/impg, so a difference between the two runs comes from the distance.
For the partitions and the laced graphs the two runs shared one host at the same time: octopus07 with 24 threads each, and lambda01 with 16 threads each for the laced graphs of sparse, 2 nearest. The two region runs followed each other on octopus07 with 8 threads.
The number of threads does not change a graph: `impg graph` gave the same files with 8, 24 and 32 threads for the 11 FastGA partitions that hold S288C chrV.
```
I=/moosefs/guarracino/tmp/impg-paper/d25k-fig2and3/impg-71b79f3; S=/moosefs/guarracino/tmp/impg-paper/d25k-fig2and3/scripts; O=/scratch/guarracino/tmp/impg-paper/d25k-fig2and3
MERGE_D=25k W=$O/d25k partition.sh $I $S 24; MERGE_D=25k W=$O/d25k STEPS=laced run.sh $I $S 24   # octopus07, and the same with 20k in $O/d20k
MERGE_D=25k W=$O/early25k STEPS=region run.sh $I $S 8                                            # octopus07, and the same with 10k in $O/early10k
STEPS='part laced' finish.sh $O/d25k OUT                                                         # laptop
```
Fig. 3b: with 20 kb the 3 partitions.bed are byte-identical to those of a39d01a and 69a9964, so every change comes from the distance. No base lies in two regions.
| set | regions, 20 and 25 kb | intervals | bp in no region | agreement with all pairs |
|---|---|---|---|---|
| all pairs | 277, 278 | 2,036, 2,028 | 57,377, 57,377 | |
| sparse, 5 nearest | 278, 279 | 2,018, 2,010 | 57,377, 57,377 | 96.74%, 96.75% |
| sparse, 2 nearest | 358, 358 | 2,001, 1,999 | 143,170, 143,170 | 65.81%, 65.80% |

Fig. 3c: results/laced.sets.tsv has the laced graphs of the 4 PAF sets at both distances. Every path of the 8 graphs spells its input sequence.
Mean number of haplotypes that share a base of S288C chrV:
| set | a39d01a, 20 kb | 71b79f3, 20 and 25 kb | POA scores before PR 440 | present POA scores |
|---|---|---|---|---|
| FastGA, all pairs | 8.74 | 8.61 | 8.772 | 8.604 |
| wfmash, all pairs | 7.85 | 7.80 | 7.845 | 7.802 |
| wfmash, sparse, 5 nearest | 7.95 | 7.88 | 7.911 | 7.871 |
| wfmash, sparse, 2 nearest (the figure) | 3.82 | 3.83 | 3.831 | 3.829 |

The distance changes no mean, the impg version does. impg PR 440 (4c9ab4f) changed the score of a match in the POA (partial order alignment, the step that smooths the graph) from 5 to 2.
With a score of 5, a pair of gaps that aligns one more base wins over two mismatches, so more bases are shared (measured in /home/guarracino/git/impg-paper/experiments/indel-concordance/README.md, section on the POA scoring default).
For the last two columns we ran `impg graph` 71b79f3 with `--poa-scoring 5,4,6,2,24,1` and `2,4,6,2,24,1` on the sequences of the partitions that hold S288C chrV (20 kb).
With the older scores we get back the older means of both sets of all pairs (8.772 against 8.74, 7.845 against 7.85), and half of the change of sparse, 5 nearest (7.954 before, 7.878 now, 7.911 with the older scores).
The other half comes with impg PR 457 (69a9964: the smoothing keeps inversions, and sweepga 81ee448 keeps 2,759 instead of 3,069 of the 6,268 alignments of the 8 partitions). In the same test with the older scores a39d01a, 5d53894, 4c9ab4f and 32933b8 give 7.95, and 69a9964 and 71b79f3 give 7.91.
For FastGA, all pairs, PR 457 changes this mean only from 8.769 (32933b8) to 8.772 (69a9964).
FastGA all pairs has 223 partitions with 20 kb and 216 with 25 kb, and at both distances no base lies in two partitions.
Fig. 3c impg and Fig. 3d have no `-d`. impg 71b79f3 gives the same chrV graph (md5 6086fd2f) and the same VCF (60,316 records, md5 a830df24) as 69a9964, so every impg panel of the figure holds for 71b79f3.
The laced graph of the figure until 2026-12-27 came from 69a9964. For sparse, 2 nearest with 20 kb 29 of the 358 partition graphs of 71b79f3 differ from those of 69a9964, and the mean is 3.83 with both. The change comes with impg PR 458 (831df81, impg keeps the edge that loops over a merged chain of nodes): `impg graph` gives the new graph from 9d150ec on for 24 of the 29 partitions, and the same graph with all versions for the other 5.
Fig. 3e: MAL1 changes, the other 4 regions do not (last section of /home/guarracino/git/impg-paper/experiments/yeast235/README.md).
