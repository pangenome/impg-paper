# syncmer-k

Question: do shorter SYNG syncmers fix the impg genotyping errors on yeast without breaking the rest?
In the AIS positive control at 30X (pos.AIS.30), impg calls 40 windows homozygous (AIS#1/AIS#1 or AIS#2/AIS#2) where the truth is AIS#1/AIS#2, because the other AIS haplotype differs by 13 to 18% there, shares few intact syncmers with the reference window, and fails the 0.8 span minimum of genotype-infer (experiments/genotype-cosigt/README.md).
A syncmer anchors two sequences only if all its k bases match: at 15% divergence P(intact) = 0.85^k, 3.6e-5 for k=63 and 0.033 for k=21.
We rebuilt the yeast12 SYNG index (the 7 S. cerevisiae haplotypes S288C#0, ABA#0, AIC#0, AIS#1, AIS#2, CIH#1, CIH#2 of `input/yeast12-cer.fa`) with syncmer length k = 63 (default, control), 51, 41, 31 and 21, smer length s = 8, and re-ran the genotyping pipeline on the 9 samples of genotype-cosigt.
User approval: 2026-12-11. impg code was not changed.

Work directory: `lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/syncmer-k/` (one `k<K>/` per length, logs `k<K>.log`, `masked<K>.log`), pinned to cores 224-255 (03-masked.sh for k 51, 41, 31 on cores 32-55, so that it did not overlap the k=21 timings).
impg: main db9b71d (2026-12-11, contains a38babd, the #399 masking), built by `00-build.sh`.

## Scripts

| Script | What it does |
|---|---|
| `00-build.sh COMMIT` | Clones and builds impg at COMMIT, checks that it contains a38babd |
| `01-run.sh K IMPG` | `impg syng --syncmer-length K --smer-length 8`, then per sample `impg map -o pack`, `impg map -o gaf`, `impg genotype-infer` with the options of genotype-cosigt/07-impg-variants.sh (PR defaults: masking on, min span 0.8, min anchors 2) and the k=63 partitions `analysis/yeast12/genotype/partitions.ref-first.bed` (same windows for every K), score A with genotype_score.py, and the example window `S288C#0#chrVII:441094-500182` with `impg genotype cos --min-span-fraction 0 --emit-report` on pos.AIS.30. Its block of `genotype cos` on one row per partition (124 windows) is superseded by 03-masked.sh |
| `03-masked.sh K IMPG` | `impg genotype cos` (genotype-infer defaults) on the 305 windows genotype-infer typed for pos.AIS.30, sums `#shared_nodes_masked` |
| `02-summary.py SK K...` | The table below. The error set is taken from the first K (63) |

Smer length: s = 8 works for every k here. impg requires k odd and k > s (main.rs `resolve_syng_syncmer_params`).
syng selects closed syncmers, a k-mer whose smallest s-mer is at its first or last position, so the density is about 2/(k-s+1): 1 per 28 bp at k=63, 1 per 7 bp at k=21.
No length needed a different s, so we did not test one. The cost of the higher density shows up as more nodes (GBWT vertices below).

The k=63 control with db9b71d reproduces the PR column of genotype-cosigt (`variants/pr`): identical score A for all 9 samples and identical calls for pos.AIS.30, sra.AIS and sim.30.

## Results (2026-12-11 MST)

| metric | k=63 | k=51 | k=41 | k=31 | k=21 |
|---|---|---|---|---|---|
| A pos.S288C.10 | 0.9949 | 0.9941 | 0.9835 | 0.9620 | 0.7079 |
| NO_CALL pos.S288C.10 | 18 | 16 | 17 | 15 | 9 |
| A pos.S288C.30 | 0.9949 | 0.9941 | 0.9835 | 0.9655 | 0.6996 |
| NO_CALL pos.S288C.30 | 18 | 16 | 17 | 16 | 9 |
| A pos.AIS.10 | 0.8631 | 0.8743 | 0.8886 | 0.9216 | 0.7514 |
| NO_CALL pos.AIS.10 | 11 | 10 | 9 | 7 | 3 |
| A pos.AIS.30 | 0.8683 | 0.8788 | 0.8931 | 0.9134 | 0.7492 |
| NO_CALL pos.AIS.30 | 11 | 10 | 9 | 7 | 4 |
| A sim.2 | 0.5556 | 0.5644 | 0.5605 | 0.5818 | 0.4474 |
| NO_CALL sim.2 | 22 | 20 | 17 | 17 | 10 |
| A sim.5 | 0.5583 | 0.5404 | 0.5351 | 0.5215 | 0.4354 |
| NO_CALL sim.5 | 22 | 19 | 15 | 16 | 8 |
| A sim.10 | 0.5907 | 0.5743 | 0.5587 | 0.5513 | 0.4752 |
| NO_CALL sim.10 | 22 | 19 | 16 | 17 | 8 |
| A sim.30 | 0.5654 | 0.5682 | 0.5555 | 0.5539 | 0.4681 |
| NO_CALL sim.30 | 21 | 19 | 16 | 15 | 8 |
| A sra.AIS | 0.7834 | 0.7984 | 0.8021 | 0.8089 | 0.6122 |
| NO_CALL sra.AIS | 4 | 3 | 2 | 2 | 0 |
| example call | S288C#0#chrVII:441094-500182=AIS#1/AIS#1:one_correct | S288C#0#chrVII:441094-500182=AIS#1/AIS#1:one_correct | S288C#0#chrVII:441094-500182=AIS#1/AIS#1:one_correct | S288C#0#chrVII:441094-500182=AIS#1/AIS#2:both_correct | S288C#0#chrVII:441094-500182=AIS#1/AIS#2:both_correct |
| AIS err windows fixed (>=50% bp both_correct het) | 0 of 40 | 1 of 40 | 6 of 40 | 16 of 40 | 27 of 40 |
| AIS err bp fixed | 0.0000 | 0.0626 | 0.2375 | 0.5571 | 0.6937 |
| example AIS#2 candidates (no span minimum) | AIS#2#chrVII:495547-512921 anchors 104 span 0.294841 | AIS#2#chrVII:472818-512921 anchors 140 span 0.679620 | AIS#2#chrVII:472818-512921 anchors 202 span 0.679620; AIS#2#chrXVI:435188-435237 anchors 2 span 0.000829 | AIS#2#chrVII:463977-517836 anchors 316 span 0.904072; AIS#2#chrXVI:434497-435237 anchors 7 span 0.012524; AIS#2#chrV:150319-150354 anchors 4 span 0.000592; AIS#2#chrIV:1183567-1183604 anchors 5 span 0.000626; AIS#2#chrXII:1014895-1014929 anchors 3 span 0.000575 | AIS#2#chrVII:460760-517837 anchors 698 span 0.958213; AIS#2#chrXVI:433325-436192 anchors 25 span 0.048082; AIS#2#chrIX:78968-110850 anchors 3 span 0.026419; AIS#2#chrXII:1014891-1014929 anchors 8 span 0.000711; AIS#2#chrIV:1183566-1183605 anchors 9 span 0.000711; AIS#2#chrXIII:740091-740118 anchors 3 span 0.000711; AIS#2#chrXII:38917-38948 anchors 4 span 0.000711; AIS#2#chrXVI:600485-600560 anchors 15 span 0.000474; AIS#2#chrII:65526-65578 anchors 19 span 0.000525; AIS#2#chrXIII:532946-532970 anchors 2 span 0.000406; AIS#2#chrIV:395847-395901 anchors 11 span 0.000440; AIS#2#chrV:150300-150354 anchors 19 span 0.000660; AIS#2#chrXV:544946-544982 anchors 11 span 0.000372; AIS#2#chrIX:79454-79487 anchors 9 span 0.000372; AIS#2#chrIV:834555-834595 anchors 13 span 0.000423; AIS#2#chrVIII:379773-379836 anchors 11 span 0.000372; AIS#2#chrIV:861476-861500 anchors 2 span 0.000406; AIS#2#chrVII:195081-195103 anchors 2 span 0.000372; AIS#2#chrX:420736-420773 anchors 12 span 0.000372; AIS#2#chrXIII:63091-63155 anchors 30 span 0.000372; AIS#2#chrXV:909965-909999 anchors 9 span 0.000423; AIS#2#chrIV:775231-775268 anchors 12 span 0.000372; AIS#2#chrVII:360964-361003 anchors 13 span 0.000372; AIS#2#chrXV:29660-29702 anchors 15 span 0.000372; AIS#2#chrXIII:202733-202760 anchors 5 span 0.000372; AIS#2#chrIX:78988-79067 anchors 16 span 0.000525; AIS#2#chrVII:441759-441799 anchors 14 span 0.000372; AIS#2#chrVII:443554-443597 anchors 16 span 0.000372; AIS#2#chrVII:724983-725035 anchors 20 span 0.000474 |
| masked nodes (sum over windows, pos.AIS.30) | 107140 in 294 windows | 136551 in 295 windows | 188037 in 296 windows | 312084 in 298 windows | 4180481 in 301 windows |
| genotype cos exit codes | 0:294 1:11 | 0:295 1:10 | 0:296 1:9 | 0:298 1:7 | 0:301 1:4 |
| index bytes | 31640307 | 37184070 | 44593552 | 46442593 | 71441290 |
| GBWT vertices (2 per syncmer node) | 767333 | 906432 | 1094253 | 1435580 | 2246513 |
| syng wall s / peak RSS KiB | 3.48 / 158552 | 4.49 / 176236 | 5.12 / 199596 | 8.08 / 202592 | 5.84 / 260216 |
| map.pack wall s (sum 9 samples) / max RSS KiB | 17.2 / 138888 | 14.2 / 296500 | 19.2 / 280256 | 17.5 / 540680 | 24.6 / 821184 |
| map.gaf wall s (sum 9 samples) / max RSS KiB | 16.6 / 182576 | 14.2 / 160652 | 18.0 / 259496 | 17.2 / 329592 | 21.7 / 583468 |
| infer wall s (sum 9 samples) / max RSS KiB | 162.2 / 364816 | 167.3 / 419864 | 322.5 / 567732 | 434.1 / 769504 | 4210.5 / 2174136 |
| sra.AIS map.pack+map.gaf+infer wall s | 67.6 | 63.9 | 121.7 | 159.3 | 2327.5 |

Definitions:
- Score A: genotype_score.py, the fraction of window bp where both called haplotypes are within 0.001 identity of the best panel haplotype for each true haplotype.
- AIS error windows fixed: of the 40 pos.AIS.30 windows that k=63 calls AIS#1/AIS#1 or AIS#2/AIS#2 with status one_correct (1341478 bp), those where at least half of the bp now lie in windows scored both_correct with phases AIS#1 and AIS#2.
- Masked nodes: `#shared_nodes_masked` of `impg genotype cos` summed over the windows it typed (a node masked in two windows counts twice). Windows where cos stops ("sample pack has zero coverage over candidate graph features" or "no syng genotype candidates") report none.
- NO_CALL: rows with status NO_CALL in the genotype-infer calls.
- Times are wall seconds under `/usr/bin/time`, summed over the 9 samples. RSS is the largest peak among the 9.

Tuned samples (positive controls), mean score A of pos.S288C.10/30 and pos.AIS.10/30: k=63 0.9303, k=51 0.9353, k=41 0.9372, k=31 0.9406, k=21 0.7270.
Holdout sra.AIS (public AIS reads, never tuned on): k=63 0.7834, k=51 0.7984, k=41 0.8021, k=31 0.8089, k=21 0.6122.

What shorter syncmers fix: the AIS divergent windows.
Of the 40 AIS homozygous-error windows of k=63, 1 (k=51), 6 (k=41), 16 (k=31) and 27 (k=21) become correct heterozygous calls (bp fraction 0.0626, 0.2375, 0.5571, 0.6937).
Example S288C#0#chrVII:441094-500182 (59088 bp, AIS#2 aligns to S288C over only about 40 kb of it, in 4 FastGA blocks with 0.80 to 0.89 matches per aligned column): AIS#2 has 104 anchors and span 0.2948 at k=63, 140 and 0.6796 at k=51, 202 and 0.6796 at k=41, 316 and 0.9041 at k=31, 698 and 0.9582 at k=21.
From k=31 AIS#2 passes the 0.8 span minimum and the call changes from AIS#1/AIS#1 (one_correct) to AIS#1/AIS#2 (both_correct).

What shorter syncmers break: paralog candidates.
pos.S288C.30 drops from 0.9949 (k=63) to 0.9941, 0.9835, 0.9655 and 0.6996, and its wrong windows rise from 6 to 13 at k=31 and 61 (48 one_correct, 9 none_correct, 4 true haplotype absent) at k=21.
Example S288C#0#chrII:35932-100160 at k=31: impg calls S288C#0#chrII:35935-100186 + S288C#0#chrV:363329-436241, the chrV copy with 48 anchors against 5572 but span 0.834, above the 0.8 minimum. At k=63 the call is S288C/S288C and correct.
At k=21, 61 of the 74 wrong phase rows of pos.S288C.30 are S288C#0 intervals on another contig.
Short syncmers occur more often elsewhere in the panel: masked nodes per syncmer node (sum over windows / (GBWT vertices / 2)) are 0.279, 0.301, 0.344, 0.435 and 3.722 for k = 63, 51, 41, 31, 21.
The held-out BBF reads (sim.*) do not gain: sim.5 0.5583 (k=63) vs 0.5215 (k=31), sim.10 0.5907 vs 0.5513, sim.2 0.5556 vs 0.5818, sim.30 0.5654 vs 0.5539.

Costs: the index grows from 31640307 bytes (k=63) to 46442593 (k=31) and 71441290 (k=21). Summed over the 9 samples, genotype-infer time rises from 162.2 s to 434.1 s (k=31) and 4210.5 s (k=21), and its peak RSS from 364816 KiB to 769504 KiB and 2174136 KiB.
sra.AIS genotype-infer alone takes 49.3 s at k=63 and 2307.9 s at k=21.
The k=21 time is a serial dependency, not compute: about 130% CPU on 32 threads, spent in the read-walk evidence of the GAF, where linked candidate pairs for sim.30 rise from 1291722 (k=63) to 17366488 (k=31) and 93124659 (k=21).
impg map and syng build stay under 25 s and 9 s per length.
Timing caveat: 03-masked.sh for k=63 ran on the same cores from 14:36:07 to 14:36:19 MST, during the first k=51 steps.

Score B (QV): not computed.
The COSIGT-defined QV (genotype-cosigt cosigt_qv.sh/cosigt_qv.py, commit 75b2608) needs a COSIGT truth graph per region, which exists only for the 2 first-run regions (`cosigt-runs/truth-first`) while the all-region COSIGT run is still going.

### Attempt log

Target: score A. Tuned: pos.S288C.10/30 and pos.AIS.10/30 (mean). Holdout: sra.AIS.

| Attempt | What changed | Tuned mean | pos.S288C.30 | pos.AIS.30 | Holdout sra.AIS | Kept |
|---|---|---|---|---|---|---|
| k63 | control, impg db9b71d defaults | 0.9303 | 0.9949 | 0.8683 | 0.7834 | kept (default) |
| k51 | syncmer length 51 | 0.9353 | 0.9941 | 0.8788 | 0.7984 | candidate: small gain, S288C -0.0008, BBF sim.5 and sim.10 lower |
| k41 | syncmer length 41 | 0.9372 | 0.9835 | 0.8931 | 0.8021 | dropped: S288C -0.0114 |
| k31 | syncmer length 31 | 0.9406 | 0.9655 | 0.9134 | 0.8089 | dropped: S288C -0.0294 from paralog candidates, infer 2.7x time |
| k21 | syncmer length 21 | 0.7270 | 0.6996 | 0.7492 | 0.6122 | dropped: every sample lower, infer 26x time |
