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

### 1. Input and test subset

```
scripts/01-input.sh > logs/01-input.log 2>&1
```

Records checksum, size and the haplotype list, and makes `input/yeast3.fa` and `input/yeast9.fa` (S288C#0 and the first 2 or 8 other haplotypes by name; yeast9 is the smallest set where the sparse strategies can select fewer haplotype pairs than all pairs) to test every step before the full runs.

### 2. Alignment: three strategies, two formats

```
scripts/02-align.sh FASTA LABEL SPARSIFY FORMAT
```

`impg align` with FastGA (default aligner). Every strategy is run in both formats that `impg align` writes:

| SPARSIFY | Pairs |
|---|---|
| `none` | all pairs |
| `giant:0.99` | at 0.99 impg turns this into `tree:2:1:0.01`, not an Erdős–Rényi graph (impg README) |
| `tree:5:2:0.05` | 5 nearest, 2 farthest and 5% random pairs by Mash distance (what `auto` picks above 50 samples) |

| FORMAT | |
|---|---|
| `paf` | PAF with `cg:Z` CIGAR |
| `1aln` | FastGA native binary alignment |

### 3. TPA from PAF

```
scripts/03-tpa.sh LABEL SPARSIFY
```

`cigzip compress` (commit in `config.sh`, built by `00b-build-cigzip.sh`) turns each PAF of step 2 into TPA, with standard tracepoints and default settings.

### 4. Syncmer graph

```
scripts/04-syng.sh FASTA LABEL
```

`impg syng` builds the syncmer graph index directly from the FASTA. It needs no alignment and no sparsification.

### Test subset

`scripts/run-subset.sh yeast3` (and `yeast9`) runs steps 2 to 4 on that subset for every strategy and format before the full runs on `input/yeast.fa`.

So each analysis below runs on 3 strategies × 3 alignment formats (PAF, 1ALN, TPA) plus the syncmer graph, and the comparison covers results and cost.

### 5 to 11. Analyses of Fig. 1

To be written after step 2 passes on the test subset:

| Fig. 1 tile | Commands |
|---|---|
| Graph building | `query` → `graph` → `gfa2vcf` |
| Partitioning | `partition` → `lace` |
| Genotyping | `map` → `genotype`, with reads simulated from a sample left out of the panel and with public reads |
| Similarity | `similarity --pca` |
| Conservation | `depth` (PR #125, not yet in main) |
| PHR calling | `phr` (in development) |
| Refinement | `refine` |
