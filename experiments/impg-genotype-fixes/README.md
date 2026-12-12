# impg-genotype-fixes

Question: do four impg defects found while genotyping gene regions (experiments/genotype-genes) go away with one fix each, on the same reproductions?
User approval: 2026-12-12.

Work directory: `lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/impg-genotype-fixes/` (scripts copied to `scripts/`, impg builds in `impg-<name>/`, ragc build in `ragc-v2/`).
Read only: `ci-tmp/genotype-genes` (region graphs `graph/<set>/<region>/g.gfa`, the 9 sample GAFs of each, projections, `regions/panel.contigs.txt`, the ragc archive `agc/yeast12-cer.agc`), COSIGT containers of `ci-tmp/genotype-check`.
Baseline: impg main e1aad21. Inputs: yeast12 FastGA alignment as PAF and TPA, the 7 S. cerevisiae panel haplotypes `input/yeast12-cer.fa` (227 contigs), all 12 haplotypes `input/yeast12.fa`.

## Scripts

| Script | What it does |
|---|---|
| `config.sh` | Paths shared by every script |
| `01-build.sh` | Builds impg at a commit or branch with the lambda01 build env |
| `02-tpa-subset.sh` | Defect (a): `impg query` on the TPA with the panel FASTA (bed, gfa) and the full FASTA (control) |
| `03-agc21.sh` | Defect (b): `impg query -o gfa --deterministic` with the panel as FASTA, ragc archive (format 3) and agc 2.1 archive (format 2) |
| `04-cos-target-path.sh` | Defect (c): `impg genotype cos --graph` on chrIV:647145-662145, pos.S288C.30, with `--target-path` as the P-line name, as name:0-15000, and without |
| `06-c-affected.sh`, `c_affected.py` | Defect (c) extent: region graphs with a P-line longer than the S288C#0 P-line |
| `07-weight-queries.sh`, `wq_compare.py` | Defect (d): `impg project` against gafpack 0.1.3 (COSIGT's container) `--weight-queries`, with and without `--len-scale`, on 9 regions x 9 samples |
| `05-ragc-build.sh`, `08-ragc-agc21.sh` | Defect (b), ragc side: build ragc-cli, `ragc listset`/`getset` on both archives compared with the FASTA |
| `09-ragc-fixture.sh`, `ragc_fixture.py` | The 4,955-byte agc 2.1 archive of two samples used by the ragc test |
| `10-ragc-ci.sh` | The ragc CI Test Suite job (test, fmt, clippy) on lambda01 |
| `11-impg-tests.sh` | Runs the impg test targets a fix touches, at a commit |
| `12-main-final.sh` | Reruns (a), (b), (c), (d) with one impg build |
| `13-zero-coverage.sh` | Zero-coverage sample: `genotype cos --graph` (raw and length-normalized) and `genotype-infer` on sim.30 at chrXI:649919-659919 |

Outputs: `results/before/` (impg main e1aad21, ragc ebfa5eb), `results/after/` (the fix branches), `results/main-final/` (impg main 3f941f2, after the merges of #420, #421, #422, by `12-main-final.sh`), `results/main-final/b.pr423-22059f6.tsv` (defect (b) with #423 rebased on 3f941f2).

## Pull requests

| defect | PR | state on 2026-12-12 | merge commit |
|---|---|---|---|
| (a) | https://github.com/pangenome/impg/pull/420 | merged 09:41 MST | 9a2a258074d68b25156fd9196da9362b4fd36ad3 |
| (b) ragc | https://github.com/AndreaGuarracino/ragc/pull/1 | merged 10:23 MST | 35284864e425678613f815c8a2edda9f5f06406b |
| (b) impg | https://github.com/pangenome/impg/pull/423 | merged 11:34 MST, pins ragc 3528486 | 51866e077480fd467029648292a98ebfac4744c6 |
| (c) | https://github.com/pangenome/impg/pull/421 | merged 08:53 MST | c3dc12126c78d87d7e6afa9d4b6d71d4c9d348f6 |
| (d) | https://github.com/pangenome/impg/pull/422 | merged 09:59 MST | 3f941f26275b5d176929c680d30d17f5acf66b5d |
| ragc CI | https://github.com/AndreaGuarracino/ragc/pull/2 | merged 10:20 MST | ab162bb781b77b7b815c0b70c75d679872c78007 |
| ragc getset | https://github.com/AndreaGuarracino/ragc/pull/3 | merged 10:32 MST | 606ab0df16e7502bcaf3c5951372d00a9ec6560b |
| (a) `--approximate` | https://github.com/pangenome/impg/pull/427 | merged 12:19 MST | c0955f478c4502ca3f1d0cdb2fd5a957fcfb9e0e |
| zero coverage | https://github.com/pangenome/impg/pull/431 | merged 12:44 MST | a39d01a000bffced6966bb7da03012fc42a28822 |

On main 3f941f2: (a) exits 1 with the error above, (c) gives S288C#0 + ABA#0 at 0.828083401 in all three runs, (d) differs from gafpack on 0 of 349,800 nonzero nodes, and (b) still fails (`collection-samples stream not found`) until #423 merges.
With #423 rebased on 3f941f2 (22059f6), FASTA, ragc archive and agc 2.1 archive give the same GFA, md5 7d93e5d5, the md5 of main's FASTA run (main changed the GFA since e1aad21, whose md5 was cf6cfea2).

## (a) TPA query with a subset FASTA

Problem: on tracepoint alignments impg rebuilds each CIGAR from both sequences of the record, so a sequence missing from `--sequence-files` stopped the query with a panic.
Example: `impg query -a alignments.tpa -r S288C#0#chrII:545000-555000 --sequence-files yeast12-cer.fa` (panel only) panicked at `src/impg.rs:1246` (`get_target_sequence_cached`, `fetch_sequence(...).unwrap_or_else(|e| panic!(...))`), exit 101: `Failed to fetch target sequence: Sequence 'YPS138#0#chrII' not found in any FASTA file`.
The query sequence fetch at `src/impg.rs:1720` (`fetch_tracepoint_sequences`) has the same panic.
Returning the error from those two fetches would change the five query methods of the `ImpgIndex` trait, their five implementations and 33 call sites outside `impg.rs`.
We check instead, once, in `initialize_index` (`src/main.rs`), which every command with `-a` passes through: with a `.tpa` or `.1aln` input and sequence files, every sequence of the alignment index must be in the sequence files.

| run | main e1aad21 | fix |
|---|---|---|
| panel FASTA, `-o bed` | exit 101, panic at impg.rs:1246 | exit 1: `83 of the 303 sequences of the tracepoint alignments are not in the sequence files (.../yeast12-cer.fa): CBS432#0#chrI, ... and 78 more` |
| panel FASTA, `-o gfa` | exit 101, same panic | exit 1, same error |
| full FASTA, `-o bed` | exit 0, 0.01 s | exit 0, 0.01 s |

A side effect: a tracepoint query in `--approximate` bed mode, which needs no sequences, also refused sequence files that miss sequences, when such files were given. https://github.com/pangenome/impg/pull/427 skips the check in that mode (see Follow-up).

## (b) AGC archives of agc 2.1

Problem: agc 2.1 writes archive format 2.0 and ragc read every archive as format 3.
Format 2 keeps the collection in `collection-main` and batched `collection-details` (agc `src/common/collection_v2.cpp`, `collection_v1.cpp`) and names segment streams `seg-N-ref`/`seg-N-delta`; format 3 has `collection-samples`, `collection-contigs`, `collection-details` and base64 names `xNr`/`xNd` (`src/common/utils.cpp`).
ragc failed in `CollectionV3::prepare_for_decompression` (`ragc-common/src/collection.rs:343`, ragc ebfa5eb, the revision impg pinned) and used its own constant version 3.0 for stream names (`ragc-core/src/decompressor.rs:499` and `:732` on ebfa5eb).
impg pins `AndreaGuarracino/ragc` (the user's fork of ekg/ragc), so the fix is a PR there, then a bump in impg.

| check | before | after |
|---|---|---|
| `ragc listset` + `getset` of the agc 2.1 archive | exit 1, `collection-samples stream not found in archive` | 1 sample, 227 contigs, same sequences as the FASTA |
| same on the ragc archive (control) | 7 samples, 227 contigs, same as the FASTA | same |
| `impg query -o gfa --deterministic`, agc 2.1 archive | exit 1, same error | exit 0, GFA md5 cf6cfea2 |
| same with FASTA and ragc archive | GFA md5 cf6cfea2 | GFA md5 cf6cfea2 |

`ragc getset` with several sample names wrote only the last sample, on ragc ebfa5eb and on ragc#1 alike, so `08-ragc-agc21.sh` calls it once per sample. AndreaGuarracino/ragc#3 fixes it (see Follow-up).

## (c) `impg genotype cos --graph`

Problem 1: `--target-path 'S288C#0#chrIV:647145-662145'`, a P-line name as `impg query -o gfa` writes it, was parsed as path `S288C#0#chrIV` plus an interval: `target path 'S288C#0#chrIV' is not present in graph` (`collect_graph_candidates`, `src/commands/genotype.rs:1985` on e1aad21).
Problem 2: with an interval, every candidate path was cut to the target's offsets (`src/commands/genotype.rs:2013-2018`): AIS#1#chrIV:630380-653480 (23,100 bp) and AIC#0#chrIV:626268-649349 (23,081 bp) were scored on 0-15000.
Fix: a spec that is a P-line name is that path; every candidate is scored on its whole path, and an interval only labels the region and sets the span-fraction denominator.
One PR, because graph_region.sh worked around problem 1 with `--target-path NAME:0-LEN`, and that is what triggers problem 2: 812 of 1,164 region graphs of genotype-genes (70 of 111 complex, 742 of 1,053 all) have a P-line longer than the first S288C#0 P-line (`results/before/c_affected.tsv`).

| run (pos.S288C.30, raw model) | main e1aad21 top call | fix top call |
|---|---|---|
| `--target-path` P-line name | exit 1 | S288C#0 + ABA#0, 0.828083401 |
| `--target-path` name:0-15000 | S288C#0 + AIC#0 (AIC#0 on 0-15000), 0.849767573 | S288C#0 + ABA#0, 0.828083401 |
| no `--target-path` | S288C#0 + ABA#0, 0.828083401 | S288C#0 + ABA#0, 0.828083401 |

## (d) gafpack `--weight-queries`

COSIGT 4b345e6 runs `gafpack --gfa <region>.gfa --gaf <sample>.gaf --len-scale --weight-queries` (`workflow/rules/gafpack.smk`, container `davidebolo1993/gafpack:0.1.3`, whose binary prints 0.1.2 and has the v0.1.3 help text).
In gafpack v0.1.3 (`src/main.rs`), a first pass counts the GAF records per key (query name, query start, query end); the second pass adds, for each record and each node of its walk, the aligned bases on the node (the first and last node clipped to the path interval) divided by that count; `--len-scale` divides each node's sum by the node length.
impg project counted one visit per record and node, with no weighting.
`impg project --gfa --gaf --weight-queries` (needs `--graph-contribution-model length-normalized`) writes a third pack column, `weighted_bp`, with gafpack's value; `genotype cos --graph` divides it by node length, which is gafpack `--len-scale --weight-queries`.
Data: the 9 regions of genotype-genes `12-input-check.sh` (first 5 of each set, PAU8 chrI:0-10000 in both), 9 samples each, GAFs of bwa-mem2 and gfainject `--alt-hits 10000` (in pos.AIS.30 at chrI:21423-31423, 1,808 of 1,956 query keys have more than one record).

| impg | nonzero nodes (81 region-sample pairs) | nodes differing from gafpack `-w` | from gafpack `-l -w` |
|---|---|---|---|
| main e1aad21, visit counts | 349,800 | 315,334 (max 201,471 bp) | 315,334 (max 1,451.05) |
| main e1aad21, `--weight-queries` | none: exit 2, unexpected argument | | |
| fix, `--weight-queries` | 349,800 | 0 (max 0) | 0 (max 0) |

End to end on chrIV:647145-662145, pos.S288C.30 (truth S288C#0,S288C#0), `--graph-contribution-model length-normalized` with the weighted pack calls S288C#0,S288C#0 with similarity 0.980961903.

## Follow-up (user decisions, 2026-12-12)

ragc CI: AndreaGuarracino/ragc had 0 Actions runs ever, and the head of ragc#1 had no check suite, although `ci.yml` was valid and triggered on `pull_request` to `main`, the default branch.
The same old workflow ran when we closed and reopened ragc#1 at 10:12 MST, so the workflow file was not the cause: GitHub started no runs on the fork until Actions was turned on, between 08:32 MST (ragc#1 opened, no run) and 10:12 MST (ragc#2 opened, run).
https://github.com/AndreaGuarracino/ragc/pull/2 replaces the workflow with one job (fmt, clippy, `cargo test --workspace`, 25 test binaries, 179 tests, about 50 s), formats the files main left unformatted, and drops 8 borrows that clippy of rust 1.100.1 refuses; merged 10:20 MST as ab162bb781b77b7b815c0b70c75d679872c78007.
ragc#1, rebased on it, passed CI (26 test binaries) and merged 10:23 MST as 35284864e425678613f815c8a2edda9f5f06406b.
impg #423 now pins ragc 3528486; with it, FASTA, ragc archive and agc 2.1 archive give the same GFA, md5 7d93e5d5 (`results/followup/b.pr423-8d8f2f6.tsv`).

`ragc getset` with several samples: the CLI called `write_sample_fasta` once per sample on one path, and each call truncates the file, so only the last sample remained.
https://github.com/AndreaGuarracino/ragc/pull/3 writes all samples through one writer; merged 10:32 MST as 606ab0df16e7502bcaf3c5951372d00a9ec6560b.

| `ragc getset agc21.agc s1 s2` | records | record md5 |
|---|---|---|
| before (ragc 3528486) | 2 | eac2c18d (= s2.fa) |
| after (ragc#3) | 4 | c288df6c (= s1.fa then s2.fa) |

`--approximate` and the sequence-file check of #420: query, partition and refine with `--approximate` read no sequences, so https://github.com/pangenome/impg/pull/427 skips the check there; similarity keeps it, because it reads sequences in every mode.

| `query -o bed --approximate`, yeast12 TPA, S288C#0#chrII:545000-555000 | main 3f941f2 | #427 |
|---|---|---|
| panel FASTA (7 haplotypes) | exit 1, 83 of 303 sequences missing | exit 0, 7 BED lines, md5 eca77fc3 |
| full FASTA | exit 0 | exit 0, md5 eca77fc3 |

Zero sample coverage: `genotype cos` stopped with "sample graph pack has zero coverage over candidate graph features" (`rank_candidates_with`, src/commands/genotype.rs:791 on 51866e0) when no read covers the candidates; genotype-genes has 7 such region-sample pairs, among them sim.30 at chrXI:649919-659919 (0 GAF records on the region graph).
`genotype-infer` already turned that error into a NO_CALL row, but then stopped at the stitch ("no PASS local calls available to stitch into a mosaic", src/commands/infer.rs:1642) when no target had a PASS call.
https://github.com/pangenome/impg/pull/431: `cos` writes `#no_call	zero coverage` and the row `1 cos 2 NA NA NA 0.000000 NA . . . .`, with one warning naming region and sample pack; `genotype-infer` keeps its NO_CALL row and writes an empty mosaic with a warning.

| sim.30, chrXI:649919-659919 | main 51866e0 | #431 |
|---|---|---|
| `genotype cos --graph`, raw | exit 1 | exit 0, NO_CALL row |
| `genotype cos --graph`, length-normalized | exit 1 | exit 0, NO_CALL row |
| `genotype-infer --target-bed` (one target) | exit 1 after the NO_CALL row | exit 0, same NO_CALL row, empty mosaic |

On impg main: (b) at 51866e0 gives GFA md5 7d93e5d5 from all three inputs (`results/followup/b.main-51866e0.tsv`); `--approximate` at c0955f4 exits 0 with the panel FASTA and the same BED as with the full FASTA (`results/followup/a.main-c0955f4.tsv`); zero coverage at a39d01a exits 0 for `cos` (both models) and `genotype-infer` (`results/followup/zero.main-a39d01a.cos.tsv`).
