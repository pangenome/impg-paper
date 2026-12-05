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

### 0. Build impg and cigzip

```
scripts/00-build.sh > logs/00-build.log 2>&1
```

Builds htslib and jemalloc from source into `deps/prefix` (lambda01 has neither), clones `pangenome/impg`, checks out `IMPG_COMMIT`, builds with `cargo build --release` and writes compiler, library, impg and machine versions to `logs/versions.txt`. `scripts/00b-build-cigzip.sh` does the same for cigzip.

### 1. Input and nested subsets

```
scripts/01-input.sh > logs/01-input.log 2>&1
```

Records checksum, size and the haplotype list, and makes three nested subsets, each with the reference S288C#0 (draws with seed 42):

| Subset | Haplotypes | Contigs | bp | Use |
|---|---|---|---|---|
| `yeast5` | S288C#0 + 4 of yeast9 | 84 | 60,407,595 | quickest checks |
| `yeast9` | S288C#0 + 8 random | 183 | 108,268,451 | quick checks; smallest set where the sparse strategies can select fewer pairs than all pairs |
| `yeast50` | yeast9 + 41 random | 1,896 | 668,528,183 | realistic checks (the FastGA band-clip hang appeared only from 100 haplotypes) |
| `yeast235` | all | 9,901 | 3,336,976,858 | final run only, when everything else is complete |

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

### 3. TPA from PAF

```
scripts/03-tpa.sh LABEL ALIGNER SPARSIFY
```

`cigzip compress` (commit in `config.sh`, built by `00b-build-cigzip.sh`) turns each PAF of step 2 into TPA, with standard tracepoints and default settings.

### 4. Syncmer graph

```
scripts/04-syng.sh FASTA LABEL
```

`impg syng` builds the syncmer graph index directly from the FASTA. It needs no alignment and no sparsification.

### Test subset

`scripts/run-subset.sh SUBSET` runs steps 2 to 4 for every aligner, strategy and format on `input/SUBSET.fa`: yeast5 or yeast9 for every change, yeast50 before results, `yeast` (all 235) only for the final run.

So each analysis below runs on FastGA (PAF, 1ALN, TPA), on wfmash with 3 strategies (PAF, TPA) and on the syncmer graph, and the comparison covers results and cost.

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
