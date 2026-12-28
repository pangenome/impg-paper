# Yeast 235: every analysis of the paper from one FASTA file

Goal: run every analysis of Figures 2 to 5 and the supplement from one input, a yeast FASTA file, with every step profiled (wall time, CPU time, peak memory, disk). `run-subset.sh yeast12` runs all of it on 12 haplotypes (wall times below); `run-subset.sh scrap135-outgroups` is the paper run, the same command on the full input.

## Input

- `scrap135-outgroups.fa` (made by `01b-scrap135.sh`): the ScRAP strains and the outgroups, 176 haplotypes named `SAMPLE#HAP#contig` (PanSN), 2,091,237,845 bp, with the reference `S288C#0`. Its sha256 is in `input/scrap135-outgroups.fa.sha256`.
- `scrap135-outgroups-cer.fa` is a link to `scrap135.fa`, the S. cerevisiae haplotypes only, the SYNG input.
- `yeast12.fa` and `yeast12-cer.fa` (made by `01-input.sh`) are the quick-check subsets taken by name from `scrap135-outgroups.fa`.

## Settings

All paths, the impg commit and the thread count live in `config.sh`. Every step writes into `$ROOT` (`/mnt/nvme3n1/guarracino/impg-paper/yeast235` on lambda01).

## Profiling

Each command runs through `prof.sh NAME OUTDIR COMMAND...`, which writes to `OUTDIR/prof/`:

| File | Content |
|---|---|
| `NAME.time` | GNU `time -v` output: wall time, user and system CPU time, peak RSS of the largest process, I/O, page faults |
| `NAME.samples.tsv` | every 5 s: summed RSS (KiB), %CPU, threads and processes of the whole process tree |
| `NAME.log` | stdout and stderr of the command, with start and end timestamps |
| `NAME.summary.tsv` | one line: exit code, wall time, CPU time, peak RSS (single process and whole tree), bytes in OUTDIR |

## Steps

Run from the scripts directory on lambda01 (`$ROOT/scripts`, a copy of this directory).

### 0. Build impg

```
scripts/00-build.sh > logs/00-build.log 2>&1
```

Builds htslib and jemalloc from source into `deps/prefix` (lambda01 has neither), clones `pangenome/impg`, checks out `IMPG_COMMIT`, builds with `cargo build --release` and writes compiler, library, impg and machine versions to `logs/versions.txt`.

### 1. Input and quick-check subsets

```
scripts/01-input.sh > logs/01-input.log 2>&1
```

Takes the haplotypes by name from `scrap135-outgroups.fa`, writes `SUB.fa`, `.fai`, `.sha256`, the contig list and `SUB.species.tsv` (haplotype, species, from the manifests of `01b-scrap135.sh`); the analyses read the species file to tell S. cerevisiae haplotypes from outgroups.

| Subset | Haplotypes | Contigs | bp | Use |
|---|---|---|---|---|
| `yeast12` | S. cerevisiae S288C#0, ABA#0, AIC#0, CIH#1, CIH#2, AIS#1, AIS#2; S. kudriavzevii CR85#0, IFO1802#0, ZP591#0; S. paradoxus CBS432#0, YPS138#0 | 310 | 142,905,323 | quick check of every analysis; AIS#2 carries chrVI and most of chrVII from S. kudriavzevii (ScRAP), the positive control for introgression; S288C has 11 CUP1 copies, ABA 1, AIC 6 |
| `yeast12-cer` | the 7 S. cerevisiae haplotypes of yeast12 | 227 | 83,404,774 | SYNG input (SYNG with default settings does not reach the 87% identity of the outgroups) |
| `scrap135-outgroups` | 176 haplotypes | | 2,091,237,845 | the paper run |

### 2. Alignment: two aligners, three strategies

```
scripts/02-align.sh FASTA LABEL ALIGNER SPARSIFY FORMAT
```

`impg align` with two aligners:

| ALIGNER | SPARSIFY | FORMAT |
|---|---|---|
| `fastga` (default) | `none` only: FastGA aligns every pair in one run, and impg rejects `--sparsify` with FastGA | `paf`, `1aln`, `tpa` |
| `wfmash` | `none`, `giant:0.99`, `tree:5:2:0.05`: wfmash aligns only the selected pairs, so the strategies are compared here | `paf`, `1aln`, `tpa` |

| SPARSIFY | Pairs |
|---|---|
| `none` | all pairs |
| `giant:0.99` | at 0.99 impg turns this into `tree:2:1:0.01`, not an Erdős–Rényi graph (impg README) |
| `tree:5:2:0.05` | 5 nearest, 2 farthest and 5% random haplotype pairs by Mash distance (what `auto` picks above 50 samples) |

Pairs are chosen between haplotypes, then every contig pair of a chosen haplotype pair is aligned.

### 3. TPA

`impg align --format tpa` writes TPA from the same filtered alignments as PAF and 1ALN (impg #352), so no separate conversion step is needed.

### 4. Syncmer graph

```
scripts/04-syng.sh FASTA LABEL
```

`impg syng` builds the syncmer graph index directly from the FASTA. It needs no alignment and no sparsification.

### One command for everything

```
scripts/run-subset.sh yeast12 > logs/run-subset.yeast12.log 2>&1
scripts/run-subset.sh scrap135-outgroups > logs/run-subset.scrap135-outgroups.log 2>&1
```

`run-subset.sh SUB` runs steps 2 to 8 on `input/SUB.fa` (SYNG on `input/SUB-cer.fa`). The analyses write into `analysis/SUB/`; every impg call goes through `timed` (`config.sh`), which appends name, exit status, wall s, user s, sys s, peak RSS KiB and end time to `analysis/SUB/steps.tsv`; `analysis/SUB/scripts.tsv` has one line per analysis script. An analysis script that fails does not stop the next ones, and `run-subset.sh` exits 1 at the end.

Steps 3 and 5 to 8 run on the 12 alignment sets (FastGA all pairs; wfmash all pairs, `giant:0.99`, `tree:5:2:0.05`; each in PAF, 1ALN and TPA) and on the SYNG index where impg accepts it. The scripts run SYNG only in `query`, `partition` and the genotyping.

### Analyses

| Analysis | Figure | Command | Input | Output (`analysis/SUB/`) |
|---|---|---|---|---|
| index | Table S1 | `03-index.sh`: `impg index` | 12 alignment sets | `index/LABEL.impg`, `inputs.tsv` |
| copies of the candidate genes | Fig. 2a | `05-region.sh`: `place_genes.py` (SGD R64 genes on S288C#0), `count_copies.py` (identity >= 0.80), exact count of the CUP1 30-mer S288C#0#chrVIII:213043-213072 | `SUB.fa`, SGD GFF | `region/genes.tsv`, `region/copies.tsv`, `region/cup1.30mer.tsv` |
| region projection | Fig. 2a | `impg query -r REGION` at `-d 0`, `-d 25k`, `-d 25k -x`, `-o bed` and `-o paf`, for CUP1, ENA, ASP3, MAL1 and the single-copy ACT1 (gene span + 5 kb) | 12 sets + SYNG | `region/LABEL/NAME.{d0.bed,bed,x.bed,d0.paf}`, `region/regions.tsv`, `region/haplotypes.tsv` |
| region graph and variants | Fig. 2b, Fig. 3c | `impg query -o gfa`, `impg gfa2vcf -r S288C path` | 12 sets + SYNG | `region/LABEL/NAME.{gfa,vcf}` |
| similarity and PCA | Fig. 2c | `impg similarity --gfa-engine poa [--pca]` | 12 sets | `region/LABEL/NAME.{similarity,pca}.tsv` |
| refine | Fig. 2d | `impg refine --pansn-mode haplotype --support-output` | 12 sets | `region/LABEL/NAME.refine.{tsv,support.bed}` |
| recall of sparse sets and SYNG | Fig. S1c | `impg query -b tiles.bed -d 0 -x -m 1,2,3` (100 kb tiles of S288C#0), `region_summary.py` | 12 sets + SYNG | `region/LABEL/tiles.x.mN.bed`, `region/recall.tsv` |
| PAF vs 1ALN vs TPA | Supp. Note S2 | `region_summary.py` | query outputs | `region/formats.tsv` |
| partition | Fig. 3a | `06-graph.sh`: `impg partition -w 100000 -d 25k -o bed`, `partition_stats.py` | 4 PAF sets + SYNG | `graph/LABEL/partitions.bed`, `graph/LABEL/partition.stats.tsv` |
| partition graphs and lace | Fig. 3b, Fig. S1a | `impg partition -o gfa --separate-files`, `impg lace --fill-gaps 2`, `gfa_check.py` (every path spells its input sequence) | 4 PAF sets + SYNG | `graph/LABEL/laced.gfa`, `graph/LABEL/laced.check.tsv` |
| graph vs PGGB on chrV | Fig. 3b, Fig. S1b | `impg graph` and `pggb -V S288C` on chrV of every haplotype, `impg gfa2vcf`, `bcftools norm -m -any`, `vcf_compare.py`, `gfa_check.py` | chrV contigs of `SUB.fa` | `graph/chrV/` |
| genotyping, simulated reads | Fig. 4a | `08-genotype.sh`: `wgsim` from both haplotypes of the held-out strain BBF at 2, 5, 10, 30X, `impg map -o pack/gaf`, `impg partition --starting-sequences-file` (S288C rows first), `impg genotype-infer --ploidy 2 --stitch beam --switch-penalty 20`, `genotype_score.py` against a FastGA alignment of panel + BBF | SYNG panel of `SUB-cer.fa` without BBF | `genotype/sim.D.*`, `genotype/score/summary.tsv` |
| genotyping, public reads | Fig. 4b | same, on ENA ERR8603840 (AIS, Illumina HiSeq 2000, 2x150 bp) | SYNG panel | `genotype/sra.AIS.*`, `genotype/score/` |
| conservation | Fig. 5a | `07-fig5.sh`: `depth_classes.sh` (`impg depth -b` on every sequence) | 12 sets | `fig5/LABEL/depth.tsv` |
| pseudo-homolog regions | Fig. 5b,c | `impg untangle -w 5000 -n 0 -j 0 --min-result-identity 0.95 -l 3000 --cut-points-output`, `phr_count.py` on both chromosome ends | 12 sets | `fig5/LABEL/phr.{parm,qarm,}.tsv` |
| introgressions | Fig. 5 | `impg untangle -Q HAP -R others -w 1k -n 0` per S. cerevisiae haplotype, `introgression_call.py` (margin 0.1, bridge 5 kb, segments >= 10 kb) | 12 sets | `fig5/LABEL/untangle/`, `fig5/introgression/` |
| cost | Table S1, Fig. S1a | `timed` and `prof.sh` | every step | `steps.tsv`, `scripts.tsv`, `align/SUB/*/prof/` |

`fig/mockups.py` draws the figures; the human panels (Fig. 4c COSIGT, Fig. S1d HPRC) are outside this experiment.

## yeast12 run, 2026-12-22 (impg e6a5f90, octopus06, 32 threads)

Every one of the 766 impg, PGGB and scoring calls in `steps.tsv` exited 0, and all 65 region graphs and the chrV graph gave a VCF. Alignments and SYNG index: 47 min. Output: octopus06:/scratch/guarracino/tmp/impg-paper/quickcheck/analysis/yeast12. Wall time: 05-region 3,842 s, 06-graph 8,269 s (peak memory 35.8 GiB), 07-fig5 189 s, 08-genotype 160 s.
This run had the older merge distances: `-d 25k` for the regions on the alignments, `-d 10k` for the regions on SYNG and `-d 20k` for every partition.

- CUP1: the 30-mer S288C#0#chrVIII:213043-213072 occurs 11 times in S288C#0, 6 in AIC#0, 2 in CIH#1, 0 elsewhere. `count_copies.py` (identity >= 0.80) finds 33 copies: S288C#0 11, AIC#0 6, AIS#1 4, CIH#1 3, CIH#2 3, one each in ABA#0, AIS#2, CBS432#0, YPS138#0, CR85#0 and ZP591#0. The `impg query` interval holds 33 of 33 with FastGA, 31 with wfmash (not CR85#0 and ZP591#0) and 29 of the 29 S. cerevisiae copies with SYNG, whose index holds only S. cerevisiae.
- Recall of 100 kb S288C tiles: wfmash giant:0.99 finds 0.3878 of the bp of wfmash all pairs at `-x -m 1` and 0.9316 at `-m 3`, tree:5:2:0.05 1.0000 and 0.9914. SYNG finds 0.9810 of the FastGA bp on the S. cerevisiae haplotypes at `-m 1`, with 31,386,436 bp more than FastGA.
- Introgression positive control (FastGA PAF): AIS#2 chrVI 283,000 of 285,396 bp called S. kudriavzevii, chrVII 1,069,000 of 1,082,781 bp, AIS#1 chrIV left end 46,000 of 46,370 bp, 0 bp outside the expected contigs.
- Genotyping (SYNG panel of 7 S. cerevisiae haplotypes): windows with both haplotypes correct, by bp, 0.5479 (2X), 0.5737 (5X), 0.5719 (10X), 0.5836 (30X) for the held-out BBF, 0.8190 for the AIS reads ERR8603840.
- Partition + lace: every path of the five laced graphs spells its input.

| input | partitions | `partition -o gfa` s | paths | bp without a path |
|---|---|---|---|---|
| FastGA all pairs | 225 | 1,530 | 300 | 57,377 |
| wfmash all pairs | 282 | 1,078 | 300 | 57,377 |
| wfmash giant:0.99 | 362 | 909 | 299 | 143,170 |
| wfmash tree:5:2:0.05 | 283 | 973 | 300 | 57,377 |
| SYNG (S. cerevisiae) | 244 | 461 | 227 | 0 |

- chrV, 21 contigs of 12 haplotypes: `impg graph` 82 s, 2.77 GiB, PGGB 366 s, 2.72 GiB. Every path of both graphs spells its contig.
- Variants on chrV after `vcfbub -l 0 -a 10000` and vcfwave on both VCFs, scored per haplotype against minimap2 (`-x asm20`) with rtg vcfeval: impg recall 0.9918, precision 0.9958, PGGB 0.9964 and 0.9965. impg and PGGB share 109,104 variants, of 116,612 in impg and 118,017 in PGGB. Fig. 3d (impg 69a9964, same sequences) has 0.9918 and 0.9958 for impg.
- With only the top-level sites (LV=0) instead of vcfbub, impg recall is 0.9423 and PGGB recall 0.9893: impg keeps inversions since #457, and one top-level allele over 10 kb hides the sites inside it. `06-graph.sh` therefore runs vcfbub (`STRICT_POP=vcfbub`).

## yeast12nd regions with `-d 25k`, 2026-12-27 (impg 71b79f3, lambda01)

The problem: the regions of Fig. 2 and Fig. 3e had the merge distance 10 kb (`-d`: impg joins two pieces of one sequence that lie closer than this), and the paper now uses 25 kb everywhere.
We ran `03-index.sh` and `05-region.sh` with `MERGE_D=10k` and with `MERGE_D=25k` and the same impg binary, so a difference between the two runs comes from the distance. Each run made 736 impg calls without an error, and `steps.tsv` times 616 of them.
The tables of the 25 kb run are in /home/guarracino/git/impg-paper/experiments/figures/data/yeast12nd/region, the run is in lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/d25k/fig2and3/port25k.

- CUP1, ENA and ACT1 are the same at both distances with all 12 alignment sets and SYNG, so Fig. 2 does not depend on this choice.
- MAL1 changes. With FastGA the query returns 13 intervals and 269,111 bp instead of 20 and 161,046 bp, because 7 gaps between pieces of one haplotype are 11.5 to 21.2 kb long. The 108,065 bp more are the bases in these gaps. In 6 of the 7 gaps the two pieces are on opposite strands, and impg joins them too. `impg refine` counts 1 of the 11 other haplotypes that spans both ends of the region instead of 0. The graph goes from 73,004 to 117,958 bp, and its variants from 992 to 1,059. With wfmash 1ALN it returns 5 intervals instead of 6, now the same as wfmash PAF and TPA.
- MAL1 also needs more memory, because its homologs are longer: ABA#0 has one interval of 39,636 bp instead of two of 10,936 and 7,451 bp. `impg similarity` (FastGA PAF) needs 71.0 GB of memory instead of 11.8 GB, and with the native build of the same commit 38.9 GB instead of 8.0 GB. Plan the memory for this region before the run on all haplotypes.
- ASP3 changes with `-x` (FastGA 19 to 16 intervals) and on SYNG (13 to 11).
- The `-d 0` outputs (tiles, recall, identity) are the same.
- The older tables (impg a39d01a, `-d 10k`) also differ through the impg version. The intervals of the 12 alignment sets, refine and the recall of the sparse sets are the same. On SYNG the intervals of ACT1, ASP3 and MAL1 changed, and those of CUP1 and ENA did not. With FastGA the graph of CUP1 had 6,314 nodes and 38,759 bp and now has 5,091 and 39,691, that of ENA 8,402 and 27,600 and now 7,040 and 28,320, and the lowest identity between two haplotypes was 0.7507 (CUP1) and 0.7750 (ENA) and is now 0.7702 and 0.7713. We built the graphs at 10 kb with 6 versions of impg (a39d01a, 5d53894, 4c9ab4f, 32933b8, 69a9964, 71b79f3). The identities of CUP1 and ENA change only with PR 440 (4c9ab4f, match score of the POA from 5 to 2). Their bases and nodes change with it too, and their nodes fall again with PR 446 (7c48f7b, impg merges the chains of nodes after gfaffix): the 4c9ab4f graphs have 5,811 and 7,982 nodes, and when we merge every chain in them we get the 5,091 and 7,040 nodes of 32933b8.

We used the PORTABLE build (`/moosefs/guarracino/tools/impg-main-71b79f3/impg`), the build of the other Fig. 3 graphs. The graphs depend on the build, because spoa uses SIMD instructions only in a native build (measured on 2026-12-12). With the native build of the same commit ACT1 has 5,126 nodes and 1,765 variants instead of 5,103 and 1,750, and ENA 7,119 and 2,240 instead of 7,040 and 2,210.
The two runs shared 32 CPUs and ran 6 alignment sets at a time (lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/d25k/fig2and3/scripts/05-region.parallel.sh, the commands of `05-region.sh` with this loop), so their times in `steps.tsv` are not for comparisons.

Fig. 5a projects the centromeres of S288C on the sub48 set with `impg query -x -o bedpe` (experiments/figures/run-sub48.sh), before with `-d 1000`. With `-d 25k` we get the same 32,351 rows, so the panel and its table (experiments/figures/data/sub48/cen.projected.bedpe) stay.
