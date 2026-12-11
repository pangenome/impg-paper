# Yeast 235: every analysis of the paper from one FASTA file

Goal: run every analysis of Figures 2 to 5 and the supplement from one input, a yeast FASTA file, with every step profiled (wall time, CPU time, peak memory, disk). `run-subset.sh yeast12` runs all of it on 12 haplotypes (2026-12-11 wall times: alignments 49 min; analyses: region 48 min, graph 90 min of which 76 min were two hung `impg partition -o gfa` runs, Fig. 5 3.4 min, genotyping 3.1 min; see below); `run-subset.sh scrap135-outgroups` is the paper run, the same command on the full input.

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

Steps 3 and 5 to 8 run on the 12 alignment sets (FastGA all pairs; wfmash all pairs, `giant:0.99`, `tree:5:2:0.05`; each in PAF, 1ALN and TPA) and on the SYNG index where impg accepts it. With impg d98a430, `refine`, `similarity`, `depth` and `untangle` exit 1 on a `.syng` index ("Unsupported alignment format"), and `query -o paf` is rejected, so SYNG runs only `query`, `partition` and the genotyping.

### Analyses

| Analysis | Figure | Command | Input | Output (`analysis/SUB/`) |
|---|---|---|---|---|
| index | Table S1 | `03-index.sh`: `impg index` | 12 alignment sets | `index/LABEL.impg`, `inputs.tsv` |
| copies of the candidate genes | Fig. 2a | `05-region.sh`: `place_genes.py` (SGD R64 genes on S288C#0), `count_copies.py` (identity >= 0.80), exact count of the CUP1 30-mer S288C#0#chrVIII:213043-213072 | `SUB.fa`, SGD GFF | `region/genes.tsv`, `region/copies.tsv`, `region/cup1.30mer.tsv` |
| region projection | Fig. 2a | `impg query -r REGION` at `-d 0`, `-d 10k`, `-d 10k -x`, `-o bed` and `-o paf`, for CUP1, ENA, ASP3, MAL1 and the single-copy ACT1 (gene span + 5 kb) | 12 sets + SYNG | `region/LABEL/NAME.{d0.bed,bed,x.bed,d0.paf}`, `region/regions.tsv`, `region/haplotypes.tsv` |
| region graph and variants | Fig. 2b, Fig. 3c | `impg query -o gfa`, `impg gfa2vcf -r S288C path` | 12 sets + SYNG | `region/LABEL/NAME.{gfa,vcf}` |
| similarity and PCA | Fig. 2c | `impg similarity --gfa-engine poa [--pca]` | 12 sets | `region/LABEL/NAME.{similarity,pca}.tsv` |
| refine | Fig. 2d | `impg refine --pansn-mode haplotype --support-output` | 12 sets | `region/LABEL/NAME.refine.{tsv,support.bed}` |
| recall of sparse sets and SYNG | Fig. S1c | `impg query -b tiles.bed -d 0 -x -m 1,2,3` (100 kb tiles of S288C#0), `region_summary.py` | 12 sets + SYNG | `region/LABEL/tiles.x.mN.bed`, `region/recall.tsv` |
| PAF vs 1ALN vs TPA | Supp. Note S2 | `region_summary.py` | query outputs | `region/formats.tsv` |
| partition | Fig. 3a | `06-graph.sh`: `impg partition -w 100000 -d 20k -o bed`, `partition_stats.py` | 4 PAF sets + SYNG | `graph/LABEL/partitions.bed`, `graph/LABEL/partition.stats.tsv` |
| partition graphs and lace | Fig. 3b, Fig. S1a | `impg partition -o gfa --separate-files`, `impg lace --fill-gaps 2`, `gfa_check.py` (every path spells its input sequence) | 4 PAF sets + SYNG | `graph/LABEL/laced.gfa`, `graph/LABEL/laced.check.tsv` |
| graph vs PGGB on chrV | Fig. 3b, Fig. S1b | `impg graph` and `pggb -V S288C` on chrV of every haplotype, `impg gfa2vcf`, `bcftools norm -m -any`, `vcf_compare.py`, `gfa_check.py` | chrV contigs of `SUB.fa` | `graph/chrV/` |
| genotyping, simulated reads | Fig. 4a | `08-genotype.sh`: `wgsim` from both haplotypes of the held-out strain BBF at 2, 5, 10, 30X, `impg map -o pack/gaf`, `impg partition --starting-sequences-file` (S288C rows first), `impg genotype-infer --ploidy 2 --stitch beam --switch-penalty 20`, `genotype_score.py` against a FastGA alignment of panel + BBF | SYNG panel of `SUB-cer.fa` without BBF | `genotype/sim.D.*`, `genotype/score/summary.tsv` |
| genotyping, public reads | Fig. 4b | same, on ENA ERR8603840 (AIS, Illumina HiSeq 2000, 2x150 bp) | SYNG panel | `genotype/sra.AIS.*`, `genotype/score/` |
| conservation | Fig. 5a | `07-fig5.sh`: `impg depth --window-size 10000 --ref S288C --stats` | 12 sets | `fig5/LABEL/depth.*` |
| pseudo-homolog regions | Fig. 5b,c | `impg untangle -w 5000 -n 0 -j 0 --min-result-identity 0.95 -l 3000 --cut-points-output`, `phr_count.py` on both chromosome ends | 12 sets | `fig5/LABEL/phr.{parm,qarm,}.tsv` |
| introgressions | Fig. 5 | `impg untangle -Q HAP -R others -w 1k -n 0` per S. cerevisiae haplotype, `introgression_call.py` (margin 0.1, bridge 5 kb, segments >= 10 kb) | 12 sets | `fig5/LABEL/untangle/`, `fig5/introgression/` |
| cost | Table S1, Fig. S1a | `timed` and `prof.sh` | every step | `steps.tsv`, `scripts.tsv`, `align/SUB/*/prof/` |

`fig/mockups.py` draws the figures; the human panels (Fig. 4c COSIGT, Fig. S1d HPRC) are outside this experiment.

## yeast12 run, 2026-12-11 (impg d98a430, lambda01)

Alignments and SYNG came from `run-subset.sh yeast12` (logs/run-subset.yeast12.dev.log), the analyses from the same steps run after it (logs/analyses.yeast12.log, then reruns of 05, 06 part b, 07 and 08 after the script fixes listed in the commit). Costs per impg call are in `analysis/yeast12/steps.tsv` (764 rows).

What worked, with numbers:
- CUP1: the 30-mer S288C#0#chrVIII:213043-213072 occurs 11 times in S288C#0, 6 in AIC#0, 2 in CIH#1, 0 elsewhere; `count_copies.py` (identity >= 0.80) gives S288C#0 11, AIC#0 6, AIS#1 4, CIH#1 3, CIH#2 3, ABA#0 1, AIS#2 1, and every copy lies inside the `impg query -d 10k` interval of its haplotype (FastGA, wfmash and SYNG).
- Recall of 100 kb S288C tiles (`-x -m 1`): wfmash giant:0.99 0.388 of wfmash all pairs (0.921 at `-m 3`), tree:5:2:0.05 1.000; SYNG 0.987 of FastGA on the S. cerevisiae haplotypes, with 30,969,773 bp more than FastGA.
- Introgression positive control (FastGA PAF): AIS#2 chrVI 284,000 of 285,396 bp called S. kudriavzevii, chrVII 1,077,000 of 1,082,781 bp, AIS#1 chrIV left end 45,000 of 46,370 bp, 0 bp outside the expected contigs.
- Genotyping (SYNG panel of 7 S. cerevisiae haplotypes): windows with both haplotypes correct, by bp, 0.4735 (2X), 0.4778 (5X), 0.5278 (10X), 0.5050 (30X) for the held-out BBF; 0.6815 for the AIS reads ERR8603840 (107X).
- chrV, 21 contigs of 12 haplotypes: `impg graph` 157 s, 2.49 GB, PGGB 136 s, 2.67 GB; every path of both graphs spells its contig.
- Partition + lace on wfmash giant:0.99: 358 partitions, 514 partition graphs, laced graph with 299 paths all equal to their input, 143,170 bp (11 short contigs) without a path.

What failed in impg d98a430 (reported, not fixed here):
- `impg partition -o gfa` (and `impg graph`) exit 1 when a partition holds only an all-N sequence: FastGA `FAtoGDB: Missing sequence entry`, wfmash `reference sketch is empty`. Hit by FastGA PAF and SYNG. Reproduction in `analysis/yeast12/graph/allN-repro/` (AIS#2#chrIV:997514-1002513, 5,000 N).
- `impg partition -o gfa` hung on wfmash all pairs and tree:5:2:0.05: no log line for 54 and 19 min, 0% CPU, 3,489 and 7,393 threads all in `futex_wait_queue`; killed (exit 143). Peak RSS of the four runs 86 to 126 GB.
- `impg gfa2vcf` exits 1 with "native Rust VCF extraction does not yet emit mixed variant types at one site" on 53 of 65 region graphs and on the chrV graph, so Fig. 3b concordance with PGGB is not computed.
- On a `.syng` index `refine`, `similarity`, `depth` and `untangle` exit 1 ("Unsupported alignment format").
- Killed partition runs leave their temp files (`.tmp*.fa`, `.tmp*.paf`) in the working directory.
