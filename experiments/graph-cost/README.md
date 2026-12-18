# graph-cost: impg region graphs against PGGB as COSIGT runs it

## Problem

In the CMRG pilot (experiments/genotype-human, `27-impg-graph-rebuild.sh`, impg 7eb8885) the impg region graphs looked more expensive than COSIGT's PGGB graphs: wall-sum 58,229 s against 30,318 s, and peak RSS (resident memory of the largest process) 19,181 MiB against 2,282 MiB (`29-graph-time.py`, KiB / 1024).
That comparison mixed thread counts: impg ran with `-t 1` (1 thread, 32 regions at once), PGGB with 24 threads.
On the 183 regions where COSIGT's Snakemake benchmark has CPU values, impg 7eb8885 used 46,173 CPU s and PGGB 93,829 CPU s, while wall-sum was 50,492 s (impg, 1 thread) against 22,837 s (PGGB, 24 threads).

## Example

chr16_70701860_71230722 (529 kb of GRCh38, 99 sequences, 40.75 Mbp), all on 24 threads pinned to cores 64-87 of lambda01:

| build | wall s | CPU s | peak RSS GiB |
|---|---|---|---|
| PGGB as COSIGT runs it | 204.2 | 1,816.9 | 1.69 |
| impg, wfmash with PGGB's parameters | 80.8 | 1,584.9 | 2.48 |
| impg, FastGA (default) | 93.4 | 1,591.8 | 6.09 |
| impg, FastGA, 1 thread (pilot setting, core 88) | 1,093.3 | 1,093.1 | 18.76 |

At 1 thread the process tree peaks at 18.83 GiB while FastGA runs, and at most 2.25 GiB in the rest of impg (seqwish).
RSS is in GiB (2^30 bytes) everywhere below.

## Why impg needs 18.8 GiB on 1 thread

FastGA (our fork, built by fastga-rs 12ebbcb, `deps/fastga/FastGA.c`) splits the source contigs into at most `-T` parts, each with at least `-T` contigs (lines 5234-5262), and holds every seed hit of the largest part in one sort array, `sarray = Malloc((nelmax+1)*swide)` (lines 4308-4340).
With `-T1` there is one part, so the array holds all 1,121,527,159 seeds of the region at once.
We ran FastGA alone on the chr16 input with impg's arguments (`-H -f2 -1:out.1aln`):

| FastGA threads | seed-sort parts (2 strands x parts) | wall s | CPU s | peak RSS GiB |
|---|---|---|---|---|
| 1 | 2 | 468.7 | 468.6 | 18.76 |
| 4 | 8 | 122.1 | 455.8 | 4.90 |
| 24 | 10 | 34.2 | 498.0 | 6.09 |

So the pilot's 19,181 MiB on this region comes from FastGA at `-t 1`, not from impg's graph code. This is FastGA's design (memory follows the number of parts, parts follow threads), not an impg defect.

## Method

- Regions: the largest (chr16_70701860_71230722), chr2_950849_1367613, chr17_1003102_1229887, and the 3 regions closest to the median region length of the 326 (32 kb): chr5_69415065_69446808, chr1_161649046_161681047, chr22_42617768_42649919.
- Input: the sequences impg aligns, from an untimed `impg query -o gfa --debug-dir` run with the pilot's query arguments (`01-input.sh`, `query-args.sh`), file `combined.fa`. All three builds read these sequences.
- impg: origin/main 3b0955b merged with fix/unchop-after-gfaffix 2f1e0cf (impg #446, not yet merged), local merge da541ef, not pushed (`00-build.sh`).
- PGGB: COSIGT 4b345e6 `pggb_construct` exactly, container `ghcr.io/pangenome/pggb:20250423145743e25486` (pggb e25486b, wfmash 0.13.1, seqwish 0.7.11, smoothxg 0.8.2, odgi 0.9.2), `-c 2 -k 101 -n <sequences> -x auto`, then `odgi paths` and `odgi sort -Y -H` on the GRCh38 path. COSIGT sets `-n` to the number of FASTA records, so `-n 99` on chr16 (77 haplotypes).
- impg wfmash: `--wfmash --map-pct-identity 90 --num-mappings 2:2 --min-aln-length 25000 --sparsify wfmash:auto --no-filter`, giving wfmash `-p90 -n2 -l25000 -s5000 -Y# -x<ln(h)/h*10>`. Two PGGB wfmash options have no impg flag: `-L` (lower triangular, so impg aligns each pair in both directions) and `--hg-filter-ani-diff 30` (impg's wfmash runs with 0).
- impg FastGA: impg defaults (`-o gfa`, FastGA `-H -f2`, sweepga filter 1:1, seqwish `--min-match-len 23`, POA 2,4,6,2,24,1, 2 smoothing passes 700 and 1100 bp).
- One build at a time, 24 threads, `taskset -c 64-87` (cores 0-63 were 100% busy on 2026-12-18). The 1-thread impg run used core 88 during the 24-thread runs.
- Measurements: GNU time per run (wall, CPU = user + system, peak RSS of the largest process), and `sample.py`, which samples the process tree every second (tree RSS, largest process, tree CPU). We map impg stages from timestamped log lines to the samples (1 s resolution, so stages under 2 s carry the neighbour's peak). PGGB stages come from the GNU time line PGGB writes after each tool.
- Path check (`04-tables.py`): we spell every path from its nodes and compare it to its input sequence.

## Totals, 24 threads

| region | PGGB wall s | impg wfmash wall s | impg FastGA wall s | PGGB CPU s | impg wfmash CPU s | impg FastGA CPU s | PGGB RSS GiB | impg wfmash RSS GiB | impg FastGA RSS GiB |
|---|---|---|---|---|---|---|---|---|---|
| chr16_70701860_71230722 | 204.2 | 80.8 | 93.4 | 1,816.9 | 1,584.9 | 1,591.8 | 1.69 | 2.48 | 6.09 |
| chr2_950849_1367613 | 370.5 | 107.3 | 99.2 | 3,047.1 | 2,206.7 | 1,532.6 | 1.44 | 2.19 | 4.58 |
| chr17_1003102_1229887 | 336.4 | 135.0 | 64.9 | 2,939.6 | 2,898.3 | 1,018.9 | 1.14 | 2.09 | 2.65 |
| chr5_69415065_69446808 | 40.9 | 7.2 | 7.7 | 146.7 | 114.4 | 107.9 | 1.01 | 1.65 | 1.62 |
| chr1_161649046_161681047 | 46.6 | 10.1 | 11.1 | 214.5 | 145.3 | 143.5 | 0.73 | 1.87 | 1.81 |
| chr22_42617768_42649919 | 62.5 | 7.7 | 7.5 | 570.5 | 115.8 | 103.2 | 0.95 | 1.56 | 1.48 |
| sum | 1,061.1 | 348.2 | 283.8 | 8,735.4 | 7,065.4 | 4,497.9 | | | |

PGGB's wall includes steps that build no graph: `odgi viz`, `odgi layout` and `odgi draw` (chr16 64.6 s, chr2 73.5 s, chr17 55.7 s) and COSIGT's own `odgi paths` + `odgi sort -Y` after PGGB (chr16 35.3 s, chr2 112.8 s, chr17 114.1 s). PGGB's graph steps alone (wfmash to odgi sort) took 104.3 s (chr16), 184.1 s (chr2) and 166.5 s (chr17).

## Stages, chr16_70701860_71230722 (all regions in `tables/stages.tsv`)

| stage | PGGB wall s / CPU s / RSS GiB | impg wfmash | impg FastGA | impg FastGA 1 thread |
|---|---|---|---|---|
| align (wfmash map + align, or FastGA) | 27.4 / 597.6 / 1.56 | 25.0 / 561.3 / 0.91 | 33.0 / 528.5 / 6.23 | 443.0 / 442.8 / 18.83 |
| filter (sweepga) | none | none (`--no-filter`) | 2.0 / 9.2 | 15.0 / 14.5 / 0.13 |
| seqwish (+ sort in impg) | 11.6 / 84.6 / 1.69 | 17.0 / 202.0 / 1.98 | 21.0 / 257.3 / 2.50 | 184.0 / 184.1 / 2.25 |
| smoothing (smoothxg, or impg's 2 passes) | 54.0 / 712.7 / 1.20 | 36.0 / 802.1 / 2.12 | 35.0 / 782.1 / 1.99 | 439.0 / 439.2 / 0.58 |
| gfaffix, unchop, sort | 11.1 / 59.1 / 0.09 | 3.1 / 8.6 / 2.04 | 3.2 / 14.2 / 1.76 | 13.0 / 12.0 / 0.59 |
| viz, layout, draw (PGGB only) | 64.6 / 319.6 / 0.09 | none | none | none |
| COSIGT odgi paths + sort -Y | 35.3 / 43.0 | none | none | none |

## Graphs

| region | PGGB nodes / bp | impg wfmash nodes / bp | impg FastGA nodes / bp |
|---|---|---|---|
| chr16_70701860_71230722 | 8,058 / 531,695 | 7,976 / 548,383 | 8,080 / 548,043 |
| chr2_950849_1367613 | 18,645 / 461,555 | 14,781 / 445,778 | 14,048 / 461,629 |
| chr17_1003102_1229887 | 11,865 / 241,847 | 9,623 / 230,460 | 9,255 / 221,995 |
| chr5_69415065_69446808 | 539 / 31,964 | 539 / 32,107 | 558 / 31,930 |
| chr1_161649046_161681047 | 1,538 / 139,879 | 2,957 / 86,638 | 2,020 / 113,939 |
| chr22_42617768_42649919 | 1,050 / 32,714 | 1,009 / 33,177 | 1,157 / 32,537 |

Every graph has one path per input sequence (99, 77, 78, 78, 78, 80), and every path spells its sequence.
In the impg graphs 7 paths (5 on chr16, 2 on chr22) spell the reverse complement of the aligned input: these are reverse-strand hits, and for all 7 we checked with `samtools faidx -i` that the aligned input is the reverse complement of the named range, so the impg path spells the named range forward. PGGB, given the reverse-complemented input, keeps that orientation under the same name.

## Commands (lambda01, work directory /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/graph-cost)

```
bash scripts/00-build.sh                       # impg main + fix/unchop-after-gfaffix
bash scripts/03-all.sh                         # 01-input.sh and 02-run.sh {pggb,impg-wfmash,impg-fastga} on the 6 regions, then 04-tables.py
bash scripts/02-run.sh chr16_70701860_71230722 impg-fastga-t1
bash scripts/05-fastga-threads.sh              # FastGA alone at 1, 4, 24 threads
```

Tables: `tables/totals.tsv`, `tables/stages.tsv`, `tables/graphs.tsv`, `tables/stages-chr16-t1.tsv`, `tables/fastga-threads.tsv`.
A first FastGA thread run on cores 90-113 (`tables/fastga-threads.cores90-113.tsv`, 1 thread: 454.4 s, 19,670,020 KiB) overlapped another timing run on cores 96-127, so we stopped it and repeated it on cores 64-87.
