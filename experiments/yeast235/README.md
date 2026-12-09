# Yeast 235: reproducible analyses of Fig. 1

Goal: reproduce every analysis shown in Fig. 1 from one input, the yeast pangenome FASTA, with every step profiled (wall time, CPU time, peak memory, disk).

## Input

- `yeast.fa`: 235 haplotypes named `SAMPLE#HAP#contig` (PanSN), 9,901 contigs, 3,336,976,858 bp. References `S288C#0` and `SGDref#0`.
- On lambda01 it is `/mnt/nvme3n1/erikg/sxgc-yeast/syng/yeast.fa`. Step 1 records its sha256 in `input/yeast.fa.sha256`.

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

### 1. Input and nested subsets

```
scripts/01-input.sh > logs/01-input.log 2>&1
```

Records checksum, size and the haplotype list, and makes two nested subsets, each with the reference S288C#0 (draws with seed 42):

| Subset | Haplotypes | Contigs | bp | Use |
|---|---|---|---|---|
| `yeast11` | S. cerevisiae S288C#0, ABA#0, AIC#0, CIH#1, AIS#1, AIS#2; S. kudriavzevii CR85#0, IFO1802#0, ZP591#0; S. paradoxus CBS432#0, YPS138#0 | 215 | 130,123,347 | quick checks; AIS carries chrVI and most of chrVII from S. kudriavzevii (ScRAP), the positive control for introgression |
| `yeast50` | S288C#0 + 49 random | 1,896 | 668,528,183 | realistic checks (the FastGA band-clip hang appeared only from 100 haplotypes) |
| `yeast142` | the 142 ScRAP strains (210 haplotypes, `scrap142.strains.txt` from ScRAP Supp. Table 1) + 23 outgroup Saccharomyces samples (`outgroups23.samples.txt`); 233 haplotypes, AAA and YGL3210 dropped | 9,867 | 3,312,610,753 | the paper dataset (user 2026-12-09) |
| `yeast235` | all | 9,901 | 3,336,976,858 | not used in the paper (user 2026-12-09: yeast142 instead) |

### 2. Alignment: two aligners, three strategies

```
scripts/02-align.sh FASTA LABEL ALIGNER SPARSIFY FORMAT
```

`impg align` with two aligners:

| ALIGNER | SPARSIFY | FORMAT |
|---|---|---|
| `fastga` (default) | `none` only: FastGA aligns every pair in one run, and impg rejects `--sparsify` with FastGA | `paf`, `1aln` |
| `wfmash` | `none`, `giant:0.99`, `tree:5:2:0.05`: wfmash aligns only the selected pairs, so the strategies are compared here | `paf` |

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

### Test subset

`scripts/run-subset.sh SUBSET` runs steps 2 to 4 for every aligner, strategy and format on `input/SUBSET.fa`: yeast11 for every change, yeast50 before results, `yeast` (all 235) only for the final run.

So each analysis below runs on FastGA (PAF, 1ALN, TPA), on wfmash with 3 strategies (PAF, 1ALN, TPA) and on the syncmer graph, and the comparison covers results and cost.

### 5 to 11. Analyses of Fig. 1

To be written after step 2 passes on the subsets:

| Fig. 1 tile | Commands |
|---|---|
| Graph building | `query` → `graph` → `gfa2vcf` |
| Partitioning | `partition` → `lace` |
| Genotyping | `map` → `genotype`, with reads simulated from a sample left out of the panel and with public reads |
| Similarity | `similarity --pca` |
| Conservation | `depth` (PR #125, not yet in main) |
| PHR calling | `phr` (in development) |
| Refinement | `refine` |
