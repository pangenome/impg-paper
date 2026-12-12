# genotype-candidates

Question: can impg genotype-infer find the divergent AIS haplotype without letting in paralog copies, by a lower span minimum together with a minimum anchor ratio?
In the AIS positive control at 30X, impg with the default span minimum 0.8 calls 40 windows homozygous where the truth is AIS#1/AIS#2: the other AIS haplotype differs by 13 to 18% there, so its anchors span less than 0.8 of the window (experiments/genotype-cosigt, experiments/syncmer-k).
Lowering the span minimum lets it in, but also lets in paralog copies that reach across the window with few anchors (experiments/syncmer-k: at k=31, S288C#0#chrII:35932-100160 got a chrV copy with 48 of 5572 anchors).
The anchor ratio drops a candidate whose anchors are less than a fraction of the best-anchored candidate of the window.
User approval of this test: 2026-12-11 (recommendation A of experiments/syncmer-k).

impg change: `--min-anchor-ratio` on `impg genotype cos` and `impg genotype-infer` (pangenome/impg#406, branch feat/genotype-anchor-ratio on main ef20c43, commit 6b5c036, merged 2026-12-11 17:40 MST as 0e25462 after green CI on ubuntu-latest, ubuntu-24.04-arm and macos-latest, `retain_anchor_ratio` in src/commands/genotype.rs, applied after the span and anchor minimums, in both candidate modes, error if outside 0 to 1).
The sweep ran this build with the old defaults (span 0.8, ratio 0) and set both options explicitly. The PR then sets the chosen defaults.

Work directory: `lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/syncmer-k/cand/` (one `s<SPAN>_r<RATIO>/` per setting), lanes of 8 cores on 224-255, 32-39 and 48-55, `-t 8`.
Inputs are those of experiments/syncmer-k k=63: SYNG index, packs and GAFs of the 9 samples (impg map and syng do not change between db9b71d and ef20c43: the 5 commits in between touch only src/commands/lace.rs and src/lib.rs), and the k=63 partitions `analysis/yeast12/genotype/partitions.ref-first.bed`.

## Scripts

| Script | What it does |
|---|---|
| `01-infer.sh SPAN RATIO IMPG THREADS [TAG]` | genotype-infer on the 9 samples with the options of genotype-cosigt/07-impg-variants.sh plus `--min-span-fraction SPAN --min-anchor-ratio RATIO`, score A, and `impg genotype cos --emit-report` on the two example windows |
| `02-sweep.sh IMPG SPANS RATIOS LANES` | Runs 01-infer.sh for every setting, spread over lanes of cores |
| `03-summary.py SK SETTING...` | The table below |

The sweep driver exited 1 at its final check because `grep -lv | wc -l` fails under pipefail when grep finds nothing. All 36 settings exited 0 (36 done-files with 0, and 03-summary.py asserts exit 0 for every step). The check now uses awk.

## Results (2026-12-11 MST)

Control: span 0.8 and ratio 0 with this build reproduce the k=63 calls of experiments/syncmer-k in all 9 samples (identical calls files) and the same score A.

| span | ratio | A pos.S288C.10 | A pos.S288C.30 | A pos.AIS.10 | A pos.AIS.30 | A sim.2 | A sim.5 | A sim.10 | A sim.30 | A sra.AIS | tuned mean | AIS err fixed | S288C.30 wrong | NO_CALL S288C.30/AIS.30/sra.AIS/sim.30 | infer s | AIS ex. call | AIS ex. AIS#2 anchors/span | paralog ex. call | paralog ex. S288C#0 anchors/span |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.8 | 0 | 0.9949 | 0.9949 | 0.8631 | 0.8683 | 0.5556 | 0.5583 | 0.5907 | 0.5654 | 0.7834 | 0.9303 | 0 | 6 | 18/11/4/21 | 171 | AIS#1/AIS#1 one_correct | none | S288C#0/S288C#0 both_correct | 2511/1.000 |
| 0.8 | 0.001 | 0.9949 | 0.9949 | 0.8631 | 0.8683 | 0.5556 | 0.5583 | 0.5907 | 0.5654 | 0.7834 | 0.9303 | 0 | 6 | 18/11/4/21 | 172 | AIS#1/AIS#1 one_correct | none | S288C#0/S288C#0 both_correct | 2511/1.000 |
| 0.8 | 0.005 | 0.9990 | 0.9990 | 0.8578 | 0.8630 | 0.5597 | 0.5624 | 0.5948 | 0.5696 | 0.7781 | 0.9297 | 0 | 5 | 18/11/4/21 | 181 | AIS#1/AIS#1 one_correct | none | S288C#0/S288C#0 both_correct | 2511/1.000 |
| 0.8 | 0.01 | 0.9990 | 0.9990 | 0.8578 | 0.8630 | 0.5597 | 0.5624 | 0.5948 | 0.5696 | 0.7781 | 0.9297 | 0 | 5 | 18/11/4/21 | 182 | AIS#1/AIS#1 one_correct | none | S288C#0/S288C#0 both_correct | 2511/1.000 |
| 0.8 | 0.02 | 0.9990 | 0.9990 | 0.8578 | 0.8630 | 0.5597 | 0.5624 | 0.5948 | 0.5696 | 0.7781 | 0.9297 | 0 | 5 | 18/11/4/21 | 136 | AIS#1/AIS#1 one_correct | none | S288C#0/S288C#0 both_correct | 2511/1.000 |
| 0.8 | 0.05 | 0.9990 | 0.9990 | 0.8578 | 0.8630 | 0.5597 | 0.5624 | 0.5948 | 0.5696 | 0.7781 | 0.9297 | 0 | 5 | 18/11/4/21 | 144 | AIS#1/AIS#1 one_correct | none | S288C#0/S288C#0 both_correct | 2511/1.000 |
| 0.5 | 0 | 0.9894 | 0.9894 | 0.9069 | 0.9120 | 0.5173 | 0.5247 | 0.5824 | 0.5498 | 0.8271 | 0.9494 | 9 | 10 | 18/7/2/17 | 211 | AIS#1/AIS#1 one_correct | none | S288C#0/S288C#0 both_correct | 2511/1.000 |
| 0.5 | 0.001 | 0.9894 | 0.9894 | 0.9069 | 0.9120 | 0.5173 | 0.5247 | 0.5824 | 0.5498 | 0.8271 | 0.9494 | 9 | 10 | 18/7/2/17 | 212 | AIS#1/AIS#1 one_correct | none | S288C#0/S288C#0 both_correct | 2511/1.000 |
| 0.5 | 0.005 | 0.9935 | 0.9935 | 0.9016 | 0.9067 | 0.5215 | 0.5288 | 0.5865 | 0.5539 | 0.8218 | 0.9488 | 9 | 9 | 18/7/2/17 | 198 | AIS#1/AIS#1 one_correct | none | S288C#0/S288C#0 both_correct | 2511/1.000 |
| 0.5 | 0.01 | 0.9935 | 0.9935 | 0.8971 | 0.9022 | 0.5215 | 0.5288 | 0.5910 | 0.5539 | 0.8174 | 0.9466 | 8 | 9 | 18/7/2/17 | 199 | AIS#1/AIS#1 one_correct | none | S288C#0/S288C#0 both_correct | 2511/1.000 |
| 0.5 | 0.02 | 0.9979 | 0.9979 | 0.8927 | 0.8978 | 0.5260 | 0.5333 | 0.5955 | 0.5584 | 0.8130 | 0.9466 | 7 | 8 | 18/7/2/17 | 197 | AIS#1/AIS#1 one_correct | none | S288C#0/S288C#0 both_correct | 2511/1.000 |
| 0.5 | 0.05 | 0.9987 | 0.9987 | 0.8673 | 0.8724 | 0.5260 | 0.5333 | 0.5955 | 0.5584 | 0.7876 | 0.9343 | 2 | 7 | 18/7/2/17 | 166 | AIS#1/AIS#1 one_correct | none | S288C#0/S288C#0 both_correct | 2511/1.000 |
| 0.3 | 0 | 0.9737 | 0.9737 | 0.9126 | 0.9183 | 0.5285 | 0.5119 | 0.5753 | 0.5306 | 0.8311 | 0.9446 | 16 | 13 | 18/7/2/16 | 214 | AIS#1/AIS#1 one_correct | none | S288C#0/S288C#0 one_correct | 2511/1.000 21/0.452 |
| 0.3 | 0.001 | 0.9737 | 0.9737 | 0.9126 | 0.9183 | 0.5285 | 0.5119 | 0.5753 | 0.5306 | 0.8311 | 0.9446 | 16 | 13 | 18/7/2/16 | 216 | AIS#1/AIS#1 one_correct | none | S288C#0/S288C#0 one_correct | 2511/1.000 21/0.452 |
| 0.3 | 0.005 | 0.9777 | 0.9777 | 0.9059 | 0.9117 | 0.5327 | 0.5160 | 0.5794 | 0.5347 | 0.8245 | 0.9433 | 15 | 12 | 18/7/2/16 | 176 | AIS#1/AIS#1 one_correct | none | S288C#0/S288C#0 one_correct | 2511/1.000 21/0.452 |
| 0.3 | 0.01 | 0.9837 | 0.9837 | 0.9082 | 0.9140 | 0.5486 | 0.5221 | 0.5953 | 0.5505 | 0.8268 | 0.9474 | 12 | 11 | 18/7/2/16 | 174 | AIS#1/AIS#1 one_correct | none | S288C#0/S288C#0 both_correct | 2511/1.000 |
| 0.3 | 0.02 | 0.9979 | 0.9979 | 0.8987 | 0.9045 | 0.5531 | 0.5248 | 0.5900 | 0.5550 | 0.8173 | 0.9497 | 9 | 9 | 18/7/2/16 | 184 | AIS#1/AIS#1 one_correct | none | S288C#0/S288C#0 both_correct | 2511/1.000 |
| 0.3 | 0.05 | 0.9987 | 0.9987 | 0.8666 | 0.8724 | 0.5531 | 0.5248 | 0.5900 | 0.5574 | 0.7875 | 0.9341 | 2 | 8 | 18/7/2/17 | 172 | AIS#1/AIS#1 one_correct | none | S288C#0/S288C#0 both_correct | 2511/1.000 |
| 0.2 | 0 | 0.9726 | 0.9726 | 0.9199 | 0.9257 | 0.5257 | 0.5110 | 0.5792 | 0.5345 | 0.8356 | 0.9477 | 18 | 14 | 18/7/2/15 | 203 | AIS#1/AIS#2 both_correct | 104/0.295 | S288C#0/S288C#0 one_correct | 2511/1.000 21/0.452 |
| 0.2 | 0.001 | 0.9726 | 0.9726 | 0.9199 | 0.9257 | 0.5257 | 0.5110 | 0.5792 | 0.5345 | 0.8356 | 0.9477 | 18 | 14 | 18/7/2/15 | 204 | AIS#1/AIS#2 both_correct | 104/0.295 | S288C#0/S288C#0 one_correct | 2511/1.000 21/0.452 |
| 0.2 | 0.005 | 0.9767 | 0.9767 | 0.9132 | 0.9190 | 0.5299 | 0.5151 | 0.5833 | 0.5386 | 0.8289 | 0.9464 | 17 | 13 | 18/7/2/15 | 378 | AIS#1/AIS#2 both_correct | 104/0.295 | S288C#0/S288C#0 one_correct | 2511/1.000 21/0.452 |
| 0.2 | 0.01 | 0.9827 | 0.9827 | 0.9057 | 0.9213 | 0.5457 | 0.5212 | 0.5894 | 0.5544 | 0.8312 | 0.9481 | 14 | 12 | 18/7/2/15 | 417 | AIS#1/AIS#2 both_correct | 104/0.295 | S288C#0/S288C#0 both_correct | 2511/1.000 |
| 0.2 | 0.02 | 0.9871 | 0.9871 | 0.8963 | 0.9118 | 0.5502 | 0.5239 | 0.5939 | 0.5589 | 0.8217 | 0.9456 | 11 | 11 | 18/7/2/15 | 265 | AIS#1/AIS#2 both_correct | 104/0.295 | S288C#0/S288C#0 both_correct | 2511/1.000 |
| 0.2 | 0.05 | 0.9987 | 0.9987 | 0.8666 | 0.8724 | 0.5512 | 0.5248 | 0.5949 | 0.5623 | 0.7864 | 0.9341 | 2 | 8 | 18/7/2/17 | 689 | AIS#1/AIS#1 one_correct | none | S288C#0/S288C#0 both_correct | 2511/1.000 |
| 0.1 | 0 | 0.9608 | 0.9632 | 0.9215 | 0.9273 | 0.5257 | 0.5040 | 0.5637 | 0.5223 | 0.8396 | 0.9432 | 19 | 15 | 18/7/2/15 | 156 | AIS#1/AIS#2 both_correct | 104/0.295 | S288C#0/S288C#0 one_correct | 2511/1.000 21/0.452 |
| 0.1 | 0.001 | 0.9608 | 0.9632 | 0.9215 | 0.9273 | 0.5257 | 0.5040 | 0.5637 | 0.5223 | 0.8396 | 0.9432 | 19 | 15 | 18/7/2/15 | 153 | AIS#1/AIS#2 both_correct | 104/0.295 | S288C#0/S288C#0 one_correct | 2511/1.000 21/0.452 |
| 0.1 | 0.005 | 0.9742 | 0.9767 | 0.9149 | 0.9207 | 0.5299 | 0.5176 | 0.5678 | 0.5358 | 0.8330 | 0.9466 | 18 | 13 | 18/7/2/15 | 440 | AIS#1/AIS#2 both_correct | 104/0.295 | S288C#0/S288C#0 one_correct | 2511/1.000 21/0.452 |
| 0.1 | 0.01 | 0.9802 | 0.9827 | 0.9074 | 0.9229 | 0.5457 | 0.5236 | 0.5739 | 0.5418 | 0.8353 | 0.9483 | 15 | 12 | 18/7/2/15 | 289 | AIS#1/AIS#2 both_correct | 104/0.295 | S288C#0/S288C#0 both_correct | 2511/1.000 |
| 0.1 | 0.02 | 0.9847 | 0.9871 | 0.8979 | 0.9135 | 0.5502 | 0.5263 | 0.5784 | 0.5561 | 0.8258 | 0.9458 | 12 | 11 | 18/7/2/15 | 201 | AIS#1/AIS#2 both_correct | 104/0.295 | S288C#0/S288C#0 both_correct | 2511/1.000 |
| 0.1 | 0.05 | 0.9987 | 0.9987 | 0.8666 | 0.8724 | 0.5512 | 0.5248 | 0.5769 | 0.5570 | 0.7889 | 0.9341 | 2 | 8 | 18/7/2/17 | 403 | AIS#1/AIS#1 one_correct | none | S288C#0/S288C#0 both_correct | 2511/1.000 |
| 0 | 0 | 0.7323 | 0.7271 | 0.8123 | 0.8319 | 0.4846 | 0.4960 | 0.5324 | 0.4934 | 0.6842 | 0.7759 | 28 | 62 | 18/6/2/13 | 194 | AIS#1/AIS#2 both_correct | 104/0.295 | S288C#0/S288C#0 one_correct | 2511/1.000 21/0.452 8/0.005 8/0.005 8/0.005 8/0.005 5/0.005 5/0.005 3/0.002 5/0.005 5/0.004 3/0.003 2/0.003 3/0.005 2/0.004 7/0.001 25/0.001 |
| 0 | 0.001 | 0.7817 | 0.7865 | 0.8394 | 0.8592 | 0.4940 | 0.4960 | 0.5324 | 0.4934 | 0.7178 | 0.8167 | 28 | 55 | 18/7/2/13 | 198 | AIS#1/AIS#2 both_correct | 104/0.295 | S288C#0/S288C#0 one_correct | 2511/1.000 21/0.452 8/0.005 5/0.005 5/0.005 8/0.005 5/0.005 8/0.005 8/0.005 5/0.004 7/0.001 25/0.001 3/0.005 3/0.002 3/0.003 |
| 0 | 0.005 | 0.8888 | 0.8913 | 0.8671 | 0.8893 | 0.5083 | 0.5210 | 0.5474 | 0.5214 | 0.7729 | 0.8841 | 25 | 32 | 18/7/2/15 | 389 | AIS#1/AIS#2 both_correct | 104/0.295 | S288C#0/S288C#0 one_correct | 2511/1.000 21/0.452 25/0.001 |
| 0 | 0.01 | 0.9235 | 0.9259 | 0.8927 | 0.8910 | 0.5144 | 0.5270 | 0.5554 | 0.5366 | 0.7997 | 0.9083 | 21 | 22 | 18/7/2/15 | 464 | AIS#1/AIS#2 both_correct | 104/0.295 | S288C#0/S288C#0 both_correct | 2511/1.000 |
| 0 | 0.02 | 0.9494 | 0.9518 | 0.8843 | 0.8837 | 0.5386 | 0.5297 | 0.5677 | 0.5411 | 0.8061 | 0.9173 | 15 | 17 | 18/7/2/15 | 230 | AIS#1/AIS#2 both_correct | 104/0.295 | S288C#0/S288C#0 both_correct | 2511/1.000 |
| 0 | 0.05 | 0.9890 | 0.9890 | 0.8666 | 0.8617 | 0.5472 | 0.5299 | 0.5769 | 0.5609 | 0.7889 | 0.9266 | 2 | 9 | 18/7/2/17 | 151 | AIS#1/AIS#1 one_correct | none | S288C#0/S288C#0 both_correct | 2511/1.000 |

Columns: A = score A (genotype_score.py, fraction of window bp with both haplotypes right). Tuned mean = mean of A on pos.S288C.10/30 and pos.AIS.10/30. AIS err fixed = of the 40 pos.AIS.30 windows called AIS#1/AIS#1 or AIS#2/AIS#2 (one_correct) by the old default, those with at least half of their bp now both_correct with phases AIS#1 and AIS#2. S288C.30 wrong = pos.S288C.30 windows not both_correct. NO_CALL = rows with status NO_CALL. Infer s = genotype-infer wall seconds summed over the 9 samples at `-t 8` on shared lanes (noisy: 136 to 689 s, see the 32-core timing below). Example windows: the call and the AIS#2 (or S288C#0) candidates as anchors/span from `genotype cos --emit-report` with the same span and ratio ("none" = filtered out).
Example AIS window: S288C#0#chrVII:441094-500182 in pos.AIS.30. Example paralog window: S288C#0#chrII:35932-100160 in pos.S288C.30. At k=63 its paralog is S288C#0#chrV with 21 anchors and span 0.452 against 2511 anchors for the chrII copy (the 48 of 5572 were at k=31).

Reading:
- The span minimum alone trades AIS for S288C: span 0.5 gives pos.AIS.30 0.9120 (0.8683 at 0.8) and pos.S288C.30 0.9894 (0.9949). Span 0 gives pos.S288C.30 0.7271 with 62 wrong windows.
- The ratio removes the paralog copies: at span 0, ratio 0.02 brings pos.S288C.30 from 0.7271 to 0.9518 and ratio 0.05 to 0.9890.
- The ratio also removes true divergent copies: at ratio 0.05 at most 2 of the 40 AIS windows are fixed, at any span. In the AIS example window AIS#2 has 104 anchors, 0.046 of the best candidate (S288C#0, 2254 anchors).
- The AIS example needs span at most 0.2 (AIS#2 span 0.295) and ratio at most 0.02. The paralog example needs ratio at least 0.01 when the span is 0.3 or lower.

Choice (tuned samples only): span 0.3, ratio 0.02, tuned mean 0.9497 (old default 0.9303). Next are span 0.5 with ratio 0 or 0.001 (0.9494), span 0.5 ratio 0.005 (0.9488), span 0.1 ratio 0.01 (0.9483), span 0.2 ratio 0.01 (0.9481).
The margin over span 0.5 ratio 0 is 0.0003: span 0.3 ratio 0.02 wins on S288C (0.9979 against 0.9894) and loses on AIS (0.8987/0.9045 against 0.9069/0.9120).
Holdout sra.AIS: 0.8173 with the new default, 0.7834 with the old one (span 0.5 ratio 0 would give 0.8271, span 0.2 ratio 0.01 0.8312, not used for the choice).
BBF reads (held out of the panel, not tuned): sim.2 0.5531 vs 0.5556, sim.5 0.5248 vs 0.5583, sim.10 0.5900 vs 0.5907, sim.30 0.5550 vs 0.5654 (new vs old).
With the new default, 9 of the 40 AIS error windows are fixed and pos.S288C.30 has 9 wrong windows (6 with the old default). The AIS example stays AIS#1/AIS#1 (AIS#2 span 0.295 < 0.3), the paralog example stays correct.

Timing on cores 224-255 alone, `-t 32` (`*_t32` directories, same score A as the 8-thread runs): genotype-infer summed over the 9 samples 97.8 s with the old default and 112.9 s with the new one, peak RSS 353648 and 367960 KiB. Sra.AIS 25.87 s and 35.28 s.

Score B (QV): not computed. The COSIGT-defined QV (genotype-cosigt cosigt_qv.*, commit 75b2608) needs a COSIGT truth graph per region. On 2026-12-11 16:20 MST only the 2 first-run regions had one (`cosigt-runs/truth-first`).

### Attempt log

Target: score A. Tuned: pos.S288C.10/30, pos.AIS.10/30. Holdout: sra.AIS.

| Attempt | What changed | Tuned mean | Holdout sra.AIS | Kept |
|---|---|---|---|---|
| old default | span 0.8, ratio 0 | 0.9303 | 0.7834 | replaced |
| span only | span 0.5 / 0.3 / 0.2 / 0.1 / 0, ratio 0 | 0.9494 / 0.9446 / 0.9477 / 0.9432 / 0.7759 | 0.8271 / 0.8311 / 0.8356 / 0.8396 / 0.6842 | dropped: S288C falls (0.9894 to 0.7271) |
| ratio only | span 0.8, ratio 0.005 to 0.05 | 0.9297 | 0.7781 | dropped: no AIS window fixed |
| ratio 0.05 | any span | 0.9266 to 0.9343 | 0.7781 to 0.7889 | dropped: removes the true divergent AIS#2 copies |
| span 0.3, ratio 0.02 | both | 0.9497 | 0.8173 | kept: new default |
| span 0.2 or 0.1, ratio 0.01 | both | 0.9481 / 0.9483 | 0.8312 / 0.8353 | close second, fixes the AIS example window too |

## Old against new default, window by window (BBF sim.5 and sim.30)

`04-changes.py` intersects each old window (span 0.8, ratio 0) with each new window (impg 0e25462 defaults, span 0.3, ratio 0.02) on the same contig and compares the score A status of the two calls. We checked that 0e25462 with its defaults gives byte-identical calls and mosaics to the sweep's `s0.3_r0.02` run for sim.5 and sim.30. Classes are new_error (status falls), fixed (status rises) and different_but_equal (same status, different haplotypes). For each changed segment we re-ran `impg genotype cos --emit-report` with both settings to list the candidates added and removed. Outputs are in `results/changes.*`.

| Sample | new_error | fixed | different_but_equal | unchanged | unscored |
|---|---|---|---|---|---|
| sim.5 | 11 segments, 576,093 bp | 7, 257,046 bp | 15, 733,835 bp | 241, 9,008,589 bp | 9, 210,020 bp |
| sim.30 | 6, 299,632 bp | 6, 247,098 bp | 13, 621,442 bp | 249, 9,407,391 bp | 10, 213,261 bp |

Causes. In all 11 + 7 (sim.5) and 6 + 6 (sim.30) new-error and fixed segments, the new settings added candidates (lower span) and removed none. In 4 of 11 sim.5 new errors (2 of 6 in sim.30) impg calls a newly admitted candidate, for example CIH#1#chrI_1:93555-170131 (2,184 anchors, span 0.791) at chrI:100174-204079. In the other new errors the call uses candidates that were already there: the added candidates change which syncmer nodes are masked as shared (chrXV:900134-970224 in sim.5 goes from 3,291 masked nodes to 369, chrXII:100181-167869 from 2,490 to 1), and this changes the cosine ranking. Only 1 new error per sample is a near-tie (wrong phase within 0.002 identity of the true haplotype): chrIV:1359827-1360019 (192 bp), where the new settings admit 86 candidates with 2 anchors each, including the paralog CIH#2#chrX_3. In every other new error, the wrong phase is 0.00278 to 0.01860 identity away from the missed true haplotype.

## COSIGT on the two regions it could not build

COSIGT keeps an assembly for a region only if, after impg 0.3.3 projection onto S288C and merging of blocks within 200 kb, one block covers both 1 kb flanks (`bedpe_merge_filter.sh`). We reproduced this test with COSIGT's own container, PAF, impg index and blacklist (`05-flanks.sh`, outputs `results/flanks.*`).

- chrII:347893-348196 (303 bp, label p2_part3): all 6 haplotypes (ABA#0, AIC#0, AIS#1, AIS#2, CIH#1, CIH#2) project exactly onto the region (303 bp blocks), so no block can contain a 1 kb flank: the region is shorter than its two flanks. Extending 1 kb on each side (chrII:346893-349196, 2,303 bp, +2,000 bp) passes all 6.
- chrIX:9787-100178 (90,391 bp, label p50): the right flank passes in 6 of 6 haplotypes, the left fails in all 6. The panel assemblies align to S288C only from chrIX:13139 (ABA#0), 24266 (AIC#0, AIS#1), 26462 (AIS#2), 29631 (CIH#1) and 39744 (CIH#2, a contig that starts there). The first 13 to 40 kb of S288C chrIX (subtelomere) have no alignment. Moving the left edge inward: +1 kb and +2 kb pass 0 haplotypes, +5 kb and +10 kb pass 1 (ABA#0), +20 kb passes 5, +30 kb (chrIX:39787-100178, 60,391 bp, -30,000 bp) passes all 6.

We ran COSIGT (`07-cosigt-regions.sh`, own clone and output directory, 157 of 157 steps, 1 min 59 s) and impg old and new (`06-regions.sh`, `-r` per region) on `adjusted.bed` for all 9 samples, and scored all three with genotype_score.py (`08-score-adjusted.sh`, `results/adjusted.*`).

| Tool | both_correct | one_correct | none_correct | no call |
|---|---|---|---|---|
| COSIGT | 17 of 18 | 1 (sim.2 p50_adj) | 0 | 0 |
| impg old | 16 of 18 | 2 (sim.2 p50_adj, sim.5 p2_part3_adj) | 0 | 0 |
| impg new | 16 of 18 | 2 (same windows) | 0 | 0 |

impg old and new give the same calls on both adjusted regions in all 9 samples. On sim.5 p2_part3_adj (2,303 bp), impg calls CIH#1/AIC#0 and COSIGT calls AIC#0/AIC#0. On sim.2 p50_adj, impg and COSIGT both call AIS#1 plus CIH#1 and are one_correct.
