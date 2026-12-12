# Introgression test with impg untangle

Question: does `impg untangle` find introgressed segments, pieces of an S. cerevisiae haplotype whose closest homolog is another Saccharomyces species?
Example: in the strain MC9 (code AIS), ScRAP haplotype HP2 carries chromosome VI and most of chromosome VII from S. kudriavzevii (O'Donnell et al. 2023, Nat Genet, doi 10.1038/s41588-023-01459-y).

## Data

We used yeast11 (11 haplotypes, 215 contigs, 130,123,347 bp) and the two all-pairs PAFs of impg 3976203 (FastGA 36,917 records, wfmash 2,404 records), copied from lambda01.
S. cerevisiae (queries): S288C#0, ABA#0, AIC#0, CIH#1, AIS#1, AIS#2.
S. kudriavzevii (Sk): CR85#0, IFO1802#0, ZP591#0.
S. paradoxus (Sp): CBS432#0, YPS138#0.
We ran everything on octopus01 in /tmp/impg-paper/introgression with impg a4ea770 (PR #357, untangle), 16 threads on cores 32-47.

## Method

For each S. cerevisiae haplotype we ran `impg untangle -w 1k -n 0` with its contigs as queries (-Q) and every contig of the other 10 haplotypes as targets (-R).
We gave only contigs that have at least one PAF record, because untangle stops on a -Q or -R name that is not in the index (FastGA: CIH#1#chrXII_4 has no record, wfmash: CIH#1#chrXII_4 and CIH#1#chrI_2).
`04-call.py` reads the BEDPE and, per 1 kb window, takes the best Jaccard score per species and the rank-1 target.
We call a window Sk or Sp when its rank-1 target belongs to that species and its score beats the best S. cerevisiae score by at least 0.1 (S. cerevisiae score 0 when no S. cerevisiae target aligns).
We call a window S. cerevisiae when the best S. cerevisiae score beats the best non-cerevisiae score by at least 0.1, and ambiguous otherwise.
We join consecutive windows of one donor species on one contig into a segment, across ambiguous or unaligned windows up to 5 kb, never across a window called S. cerevisiae or the other donor species.
We keep segments of at least 10 kb.

Why margin 0.1: the per-window difference (best non-cerevisiae minus best S. cerevisiae Jaccard) is bimodal.
In the five haplotypes other than AIS#2, 97.8-98.5% of windows are below -0.1 and 1.4-1.8% fall between -0.1 and 0.1 (both PAFs), while in AIS#2 11.6% (FastGA) and 11.7% (wfmash) are at least 0.1.
Why 10 kb: the segments shorter than 10 kb outside AIS#2 (FastGA 24, wfmash 52) are 936 bp to 9 kb long, 8 of them in chrMT (each PAF), 7 (FastGA) and 18 (wfmash) within 20 kb of a contig end, and the rest 1-6 kb inside chromosomes, while the shortest positive-control segment is 44 kb.
`results/sensitivity.tsv` shows the calls for margins 0.05, 0.1, 0.2 and minimum lengths 5, 10, 20 kb.

## Which AIS haplotype is HP2

AIS#2 is ScRAP HP2.
AIS#2 is 11,443,056 bp and AIS#1 is 12,022,902 bp, exactly the assembly_size of AIS_HP2 and AIS_HP1 in ScRAP Supplementary Table 1.
AIS#1 has 1 N run (Supplementary Table 1: HP1 has 1 gap), AIS#2 has 12 N runs (Supplementary Table 1: HP2 has 7 gaps), so the gap count matches for HP1 only.
Independently, untangle calls S. kudriavzevii on AIS#2 chrVI and chrVII, the chromosomes that the ScRAP text places on HP2.

## Results (margin 0.1, bridge 5 kb, minimum 10 kb)

Positive control (`results/positive_control.tsv`), with expected regions read from ScRAP Fig. 4e and projected onto AIS coordinates through the S288C#0 intervals of the untangle output:

| region | expected bp | FastGA called bp | wfmash called bp |
|---|---|---|---|
| AIS#2 chrVI, whole contig | 285,396 | 284,000 (99.5%), 1 segment | 275,000 (96.4%), 1 segment |
| AIS#2 chrVII, from S288C chrVII 24,056 (AIS#2 36,030 FastGA, 36,129 wfmash) to the end | 1,082,781 / 1,082,682 | 1,077,000 (99.5%), 3 segments | 1,058,000 (97.7%), 3 segments |
| AIS#1 chrIV, start to S288C chrIV 44,295 (AIS#1 46,370 FastGA, 46,353 wfmash) | 46,370 / 46,353 | 45,000 (97.1%), 1 segment | 44,000 (94.9%), 1 segment |

No call falls outside the expected regions on AIS#1 or AIS#2 with either PAF.
On AIS#2 chrVII the rank-1 target changes from AIS#1 (Jaccard 1.000) to CR85#0 (0.998) at position 37,000 with both PAFs, about 1 kb from the projected ScRAP breakpoint.
Two single 1 kb windows (530,000-531,000 and 1,008,000-1,009,000) score higher on S. cerevisiae targets, so chrVII is split into 3 segments.
ScRAP Fig. 4e also draws S. kudriavzevii rDNA blocks inside chrXII on both haplotypes: we call 0 Sk windows on either AIS chrXII and did not investigate why.

Other calls of at least 10 kb (`results/top10.tsv`): FastGA CIH#1#chrVI_1 4,000-14,000 (Sp, CBS432#0) and wfmash ABA#0#chrXIII 910,000-925,000 (Sp, CBS432#0).
Both lie within 10 kb of a contig end, have mean best score 0.65-0.68 (AIS calls: 0.98-0.99) and no S. cerevisiae target alignment, and each is found by one aligner only.
ScRAP has no supplementary table of Saccharomyces introgressions, only Supplementary Table 12 of horizontal transfers from non-Saccharomyces donors.
Its only row for a yeast11 strain is AIC chrXV 1,080,008-1,109,825 (T. microellipsoides): untangle reports no target interval for AIC#0 chrXV 1,047,000-1,119,371 with either PAF, so it gives no donor because the donor is not in yeast11.

FastGA vs wfmash (`results/fastga_vs_wfmash.tsv`): FastGA 1,416,000 bp, wfmash 1,392,000 bp, 1,376,000 bp in common, 40,000 bp FastGA only, 16,000 bp wfmash only.

Timings (`results/timings.tsv`, GNU time -v): untangle per query haplotype 0.36-0.53 s and 31-34 MB peak with FastGA, 2.42-3.82 s and 50-56 MB with wfmash, index 0.36 s and 0.09 s.

## Files

- `config.sh`: paths and settings (octopus01 only).
- `01-build.sh`: impg a4ea770 build, reusing the octopus01 dependencies of experiments/fig2-region.
- `02-input.sh`: copy FASTA and PAFs from lambda01.
- `03-untangle.sh`: index and untangle runs.
- `04-call.py`: window classes, segments, summary, top 10, positive control, FastGA vs wfmash.
- `05-tables.sh`: final calls, sensitivity grid, timings.
- `06-hp-check.sh`: AIS haplotype sizes and N runs.
- `scrap_expected.tsv`: what we took from ScRAP (Supplementary Tables 1 and 12, main text, Fig. 4e).
- `results/`: small tables, `logs/`: run logs (01 and 02 in UTC, the rest in MST).

On octopus01 we kept /tmp/impg-paper/introgression/untangle (BEDPE and GNU time files, 93 MB), calls, sens, scripts, logs and input/yeast11.fa.fai.
We deleted the impg build, its dependencies and the input copies, so `01-build.sh` and `02-input.sh` must run again before `03-untangle.sh`.

## Positive controls on known Alpechin introgressions (lambda01, 2026-12-11)

Question: does the untangle caller find introgressions that other studies already mapped, and what does it call where nothing is known?
Example: D'Angiolo et al. 2020 (Nature, Supp. Table 3) list 114 S. paradoxus segments in the Alpechin clade, such as A001 on chrI, and we ask whether our calls on the 4 ScRAP Alpechin haplotypes (AHL#0, AIE#0, AVB#0, CPG_1a#0) overlap them.

Scripts (run on lambda01 in /mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/introgression-ctl, impg d98a430 unchanged):
- `07-ctl-config.sh`: paths, tools, `TZ=MST7` (the guix `date` has no tzdata, so the 08 and 09 logs print UTC times labelled "America").
- `08-ctl-input.sh`: the 21 haplotypes of `ctl.haplotypes.txt` (7 S. cerevisiae, 11 S. paradoxus, 3 S. kudriavzevii) from scrap135-outgroups.fa, 358 contigs, 251,390,624 bp.
- `09-ctl-untangle.sh`: FastGA all pairs (`impg align --sparsify none`, 179,114 PAF records), then `impg untangle -w 1k -n 0` per S. cerevisiae query, with two target sets: `all` (every other haplotype) and `noalp` (an Alpechin query does not see the other 3 Alpechin haplotypes).
- `10-ctl-calls.sh`: `experiments/yeast235/introgression_call.py` (margin 0.1, bridge 5 kb) at minimum segment 2, 3, 5 and 10 kb, then `11-ctl-recall.py`.
- `11-ctl-recall.py`: projects each Table 3 segment from DBVPG6765#0 onto each Alpechin haplotype through the DBVPG6765#0 untangle windows, and counts a segment as found when a kept S. paradoxus call overlaps its projection.
- `alpechin_dangiolo2020_table3.tsv`: the 114 segments (902,805 bp, 107 interstitial and 7 terminal, subtelomeres excluded by the authors).
- `12-endcalls.sh`, `12-endcalls.py`: identity of three yeast12 end calls and their 10 kb flanks to every haplotype of scrap135-outgroups.fa (minimap2 asm20), and overlap with SGD R64 X and Y' elements.
- `13-rdna.sh`, `13-rdna.py`: rDNA unit copies (SGD R64 chrXII 451,575-460,711, 9,137 bp) in AIS and the outgroups, and what untangle and the yeast12 FastGA PAF give there.
- We take R64 sequence from the `##FASTA` part of the SGD GFF, because S288C#0 (Yue 2017 assembly) has other coordinates (16 of 16 chromosome lengths differ) and an N gap at the rDNA.

Results, tables in `results/ctl/`, logs in `logs/ctl/`:
- Projection: 114 of 114 segments project onto each of the 4 haplotypes (996,120 to 1,020,525 bp of projected span for 902,805 bp in Table 3, because windows are 1 kb).
- Target set matters: at minimum 2 kb, 69 of 114 segments are found in at least one Alpechin haplotype with `noalp` and 29 of 114 with `all`, because with `all` another Alpechin strain carries the same segment and wins rank 1.
- Recall with `noalp`, in at least one of 4 haplotypes, by minimum length 2, 3, 5, 10 kb: 69, 59, 49, 32 of 114 segments, 0.647, 0.628, 0.593, 0.485 of projected bp (`results/ctl/recall.summary.tsv`).
- By size at minimum 2 kb: <2 kb 3 of 30, 2-5 kb 18 of 28, 5-10 kb 14 of 18, >=10 kb 34 of 38. At minimum 10 kb: 0 of 30, 1 of 28, 2 of 18, 29 of 38.
- Terminal segments: 7 of 7 found at every minimum length. Interstitial: 62 of 107 at 2 kb, 25 of 107 at 10 kb.
- Calls outside the projected segments (`results/ctl/recall.outside.tsv`), `noalp`, per Alpechin haplotype: 91,634 to 156,429 bp at 2 kb, of which 84,802 to 137,794 bp lie within 30 kb of a contig end, a region Table 3 does not cover. Interior: 5,485 to 18,971 bp at 2 kb, 0 to 11,089 bp at 10 kb.
- Non-Alpechin queries: S288C#0 has 5 S. paradoxus and 1 S. kudriavzevii calls (27,000 bp, 3 on chrMT) at 2 kb and 0 at 10 kb. DBVPG6765#0 has 1 call at 10 kb, on chrMT. CPI_1c#0 (Mexican agave, 1.95% S. paradoxus in Tellini 2024) has 8 calls, 159,000 bp, at 10 kb.
- End calls (`results/ctl/endcalls/summary.tsv`): CIH#1#chrVI_1:4000-14000 is 0.9987 identical to CIC#1 over 10,000 bp (61 S. cerevisiae haplotypes hit) and at most 0.8901 to S. paradoxus over 4,004 bp. ABA#0#chrXIII:910000-925000 is 0.9992 to ACH#0 over 14,993 bp and at most 0.8534 to S. paradoxus over 4,799 bp. Both have 0 bp of X or Y' elements. ABA#0#chrVII:0-12000 is 11,567 of 12,000 bp Y' element.
- rDNA (`results/ctl/rdna/`): AIS#1 chrXII has 256,713 bp aligned to the unit (28 unit lengths) and AIS#2 chrXII 305,035 bp (33 unit lengths), while each S. kudriavzevii assembly has a collapsed array of 10,578 to 28,762 bp. In AIS#2 chrXII 505-592 kb, 27 windows in 9 units (the intergenic spacer, which does not align to the R64 spacer) have IFO1802#0 as best target (Jaccard 0.930-0.986) over the best S. cerevisiae target (0.641-0.839, AIS#1 in 26), but the 6 kb of 35S rRNA between spacers is ambiguous, so the caller makes 3 kb S. kudriavzevii segments 9 kb apart that the 5 kb bridge cannot join, and drops them below 10 kb. In AIS#2 690-782 kb, 9 to 10 more units with the same spacer type have AIS#1 as best target in 90 of 92 windows (Jaccard >= 0.990), so the caller calls them S. cerevisiae.

## Optimizing the caller (lambda01, 2026-12-11)

Question: which impg untangle options and caller rules find the known Alpechin segments, including those shared by several Alpechin strains, keep the AIS S. kudriavzevii regions, and make no false end calls?
Example: D'Angiolo segment A002 (14,472 bp) in AHL#0 chrI 83,000-84,000: the rank-1 target is AIE#0 (Jaccard 1.000), the best S. paradoxus is CBS432#0 at rank 4 (0.998), the best S. cerevisiae outside Alpechin is CPI_1c#0 (0.727), so the default caller calls the window S. cerevisiae.

Split, written before the first run:
- Tuned: AHL#0 and AIE#0 in panel ctl (the 21 haplotypes of `ctl.haplotypes.txt`).
- Holdout, never used to choose: AVB#0 and CPG_1a#0 (panel ctl), AIS (#2 chrVI and chrVII, #1 chrIV, `ais_expected.tsv`) in panel ais (ctl + AIS#1 + AIS#2), the end calls of `endcalls.tsv` in panel end (ctl + CIH#1 + ABA#0), and yeast12 as is (panel y12).

The number we tune and the command that prints it: `21-opt-summary.py GRID_DIR OUT_DIR` prints tune_found, the D'Angiolo segments (of 114) found in AHL#0 or AIE#0, for the best configuration among those with at most 40,000 bp of interior false calls in AHL#0 + AIE#0.

Score columns (`17-opt-grid.py`, bp of kept segment spans):
- found: a kept S. paradoxus segment overlaps the projection of the D'Angiolo segment on the haplotype, counted once per set (tune: AHL#0 or AIE#0, hold: AVB#0 or CPG_1a#0), also by size bin (<2, 2-5, 5-10, >=10 kb) and by terminal or interstitial position.
- bp_recall: per segment the larger overlap of the two haplotypes, summed, over the larger projection, summed.
- false_int_bp and false_end_bp: kept bp that is not S. paradoxus inside a projection, more than 30 kb from a contig end or within 30 kb.
- AIS_recall: S. kudriavzevii bp inside `ais_expected.tsv` over its 1,414,547 bp. AIS_false: every other kept bp of AIS.
- endcall_bp: kept bp overlapping the three end calls. other_int and other_end: kept bp elsewhere on those queries.

Scripts:
- `14-clades.py`: `clades.tsv`, ScRAP Supp. Table 2 clade per strain (Alpechin: AHL AIE AVB CPG_1a, Wine European 2: AIS AIC, NA for ABA, S288C and the outgroups).
- `experiments/yeast235/introgression_call.py`: new options `--metric jaccard|identity`, `--sc-ref best|median|kN`, `--min-donor jaccard:X|identity:X`, `--exclude-clade TSV`. Defaults give the old output (14 of 14 segment files identical on the ctl run), and `--exclude-clade` gives the same segments as untangle with the other Alpechin strains removed by `-R` (7 of 7 files identical).
- `15-opt-panels.sh`: panels ais and end (FastGA all pairs, 54 s and 52 s, 1.97 GB).
- `16-opt-untangle.sh` with `untangle_configs.tsv`: 20 untangle configurations, about 1 s and 25 MB per query.
- `17-opt-grid.py`: every caller configuration (mode all|clade, metric jaccard|identity, sc-ref best|median|k2|k5|k10, min-donor none|jaccard or identity 0.90, 0.95, 0.98, margin 0.02|0.05|0.1|0.2, bridge 0|2|5|10 kb, minimum 1|2|3|5|10 kb: 11,200) on one panel and one untangle configuration, with numpy.
- `18-opt-verify.sh`: 40 configurations on 4 panel and untangle pairs, kept segments of `17-opt-grid.py` and of `introgression_call.py` identical in 40 of 40.
- `19-opt-grid-run.sh`, `21-opt-summary.py`: 80 grid files, 224,000 configurations, `results/opt/allpairs/` (grid.tsv.gz, pareto.tune.tsv, pareto.hold.tsv, one_knob.tsv).
- `20-opt-targeted.sh`: targeted alignments and their grid, `results/opt/targeted/`.
- `22-opt-distributions.py`: donor similarity per window group, `results/opt/distributions.tsv`.

Measured before choosing (`results/opt/distributions.tsv`, 1 kb windows with a donor rank-1 target):
- Inside the AHL#0 and AIE#0 projections (991 windows, same clade excluded): rank-1 identity median 0.998, 5th percentile 0.930.
- The yeast12 end calls (21 windows): rank-1 identity median 0.843, 95th percentile 0.914. Example: CIH#1 chrVI_1 6,000-7,000 has one row, CBS432#0 at Jaccard 0.766 and identity 0.852, and no S. cerevisiae row, so the margin is 0.766.
- AIS (1,391 windows): rank-1 identity median 0.998, 5th percentile 0.973.

One knob at a time from the default (w1k, all, jaccard, best, none, margin 0.1, bridge 5 kb, minimum 10 kb), from `results/opt/allpairs/one_knob.tsv`:

| change | tune found | tune bp recall | tune false int bp | hold found | AIS recall (ais) | end calls bp (end, y12) |
|---|---|---|---|---|---|---|
| default | 6 | 0.094 | 17,041 | 1 | 0.9947 | 10,000, 10,000 |
| mode clade | 26 | 0.408 | 49,628 | 23 | 0.9974 | 10,000, 10,000 |
| sc-ref median | 6 | 0.095 | 27,041 | 1 | 0.9954 | 10,000, 10,000 |
| min-donor identity 0.90 | 6 | 0.094 | 17,041 | 1 | 0.9897 | 0, 0 |
| min-donor identity 0.95 | 6 | 0.094 | 17,041 | 1 | 0.9883 | 0, 0 |
| minimum 2 kb | 17 | 0.150 | 17,041 | 12 | 0.9947 | 21,000, 21,000 |
| margin 0.2 | 5 | 0.066 | 15,041 | 0 | 0.9940 | 25,000, 25,000 |
| bridge 0 | 6 | 0.094 | 15,041 | 1 | 0.9374 | 0, 0 |
| metric identity | 6 | 0.088 | 15,041 | 0 | 0.9862 | 10,000, 10,000 |
| untangle -w 250 | 6 | 0.096 | 16,791 | 1 | 0.9388 | 0, 0 |
| untangle -w 2k | 7 | 0.100 | 15,041 | 1 | 0.9935 | 10,000, 10,000 |
| untangle -w 5k | 7 | 0.099 | 19,924 | 2 | 0.9862 | 9,000, 24,000 |
| untangle -w auto -m 1k | 3 | 0.043 | 17,400 | 2 | 0.9903 | 0, 0 |
| untangle --min-result-identity 0.90 | 6 | 0.094 | 17,041 | 1 | 0.9918 | 0, 0 |
| untangle -l 1000 | 6 | 0.092 | 17,041 | 1 | 0.9727 | 0, 0 |
| untangle --unidirectional | 6 | 0.094 | 17,041 | 1 | 0.9947 | 10,000, 10,000 |
| untangle -s 1.5 or 2 (query also a target) | 6 | 0.094 | 17,041 | 1 | 0.9947 | 10,000, 10,000 |

Attempt log (target: tune found with tune false int <= 40,000 bp; holdout: hold found, AIS recall in panel ais, end calls in panels end and y12):

| attempt | tune found, false int bp | hold found, false int bp | AIS recall | end calls bp | kept or dropped |
|---|---|---|---|---|---|
| default | 6, 17,041 | 1, 0 | 0.9947 | 10,000, 10,000 | baseline |
| clade exclusion (A002 window: CBS432#0 becomes rank 1, margin 0.27) | 26, 49,628 | 23, 23,460 | 0.9974 | 10,000, 10,000 | kept, over the cap alone |
| clade + min-donor identity 0.95 + minimum 2 kb | 59, 56,006 | 56, 32,131 | 0.9897 | 0, 0 | kept as the recommended rule, over the cap |
| best under the cap: untangle --unidirectional, clade, min-donor identity 0.90, margin 0.2, bridge 0, minimum 1 kb | 58, 39,881 | 50, 19,675 | 0.9472 | 4,000, 3,000 | the tuned number; dropped: bp recall 0.298 and 0.211, AIS and end calls worse |
| without clade labels: all, sc-ref median, min-donor jaccard 0.90, margin 0.02, bridge 0, minimum 1 kb, -l 1000 | 33, 23,041 | 25, 3,362 | 0.8886 | 0, 0 | kept as the label-free option |
| targeted FastGA, same rule as the recommended one | 59, 56,006 | 56, 30,131 | 0.9904 | 0 | dropped: equal to all pairs |
| targeted wfmash -p 70, same rule | 59, 58,006 | 56, 31,439 | 0.9883 | 0 | dropped: 0.556 vs 0.548 tune bp recall for 2,000 more false bp |
| targeted minimap2 asm20, same rule | 30, 47,806 | 23, 21,726 | 0.9848 | 0 | dropped |

Targeted alignments (`results/opt/times.tsv`; pieces = known regions +-20 kb: 270 pieces, 16,996,713 bp for the Alpechin set; 3 pieces, 1,454,547 bp for AIS; 3 pieces, 110,841 bp for the end calls):
- Alpechin pieces: FastGA 18 s, 0.78 GB; FastGA -f50 -c50 -i.6 18 s, 0.79 GB; wfmash 2 min 19 s, 7.9 GB; minimap2 30 s, 15.4 GB. All pairs FastGA of the whole ctl panel: 71 s, 1.70 GB.
- With the recommended rule and scoring only windows inside the pieces, all pairs finds 59 and 56 segments, targeted FastGA 59 and 56, wfmash 59 and 56, minimap2 30 and 23 (`results/opt/targeted/grid.tsv.gz`).

impg findings (impg d98a430, not changed):
- `untangle -l` applies to the records after they are cut to the segment, so `-l` at or above the window size drops every record: with `-w 1k -l 5000` the log reports "217496 shorter than --min-output-length ... 0 kept" (`results/opt/issues/untangle.l5000.AHL-0.log`).
- `untangle --unidirectional` refuses a bidirectional index ("Rebuild it with --force-reindex"), so it needs its own index (`results/opt/issues/untangle.unidirectional.AHL-0.log`).
- The BEDPE prints Jaccard with 6 decimals while ranks use the unrounded value, so two rows can print the same score in either order (2 windows of ABA#0 with `-w 2k` in yeast12); the caller now takes the BEDPE rank 1 when it is not excluded.
- The bundled FastGA calls FAtoGDB, GIXmake and ALNtoPAF through PATH: with the guix profile first in PATH it ran another FAtoGDB, which crashed with a segmentation fault ("Call to FAtoGDB failed"). `20-opt-targeted.sh` puts the impg release directory first.

## Maximizing detection on the four Alpechin haplotypes (lambda01, 2026-12-11)

Question: how many of the 114 D'Angiolo segments can we find in AHL#0, AIE#0, AVB#0 and CPG_1a#0 together, with no tuned and held-out split (user decision, 2026-12-11)?
Number to move: all4_found and all4_bp_recall of `17-opt-grid.py` (found: a kept S. paradoxus segment overlaps the segment projection on any of the four haplotypes, bp_recall: largest overlap over the four, summed, over the largest projection, summed), printed by `24-detect-summary.py GRID_TSV OUT_DIR`.
We report false bp (interior, end) on the four haplotypes, AIS recall and end calls for every configuration, as checks, not as caps.

Scripts:
- `24-detect-summary.py`: top 100 configurations by bp recall and the two Pareto fronts (bp recall or segments found against all4 false bp), `results/detect/detect.{top,pareto.bp,pareto.found}.tsv`.
- `23-opt-missed.py` and `28-detect-missed.sh`: the cause of each missed segment from the kept segments of one configuration, `results/detect/missed/*.tsv`.
- `25-detect-align.sh`: all pairs alignment variants of panel ctl (`--fastga-haplotype-seeds`, `--no-filter`, wfmash `--map-pct-identity 70`), then untangle (w1k, w500, w2k) and the grid.
- `26-twopass.py` and `27-twopass.sh`: two-pass exclusion, we drop the S. cerevisiae target rows whose target interval was itself called S. paradoxus in the previous pass, re-rank, and call again (3 passes, the first with clade exclusion or without, min-donor identity 0.95, margin 0.1, bridge 5 kb, minimum 2 kb).
- `29-detect-compare.py`: the best configuration of each variant and five fixed configurations, `results/detect/compare.tsv`.

Best configurations from the existing grid (224,000 configurations, panel ctl for Alpechin, ais for AIS, end and y12 for the end calls):

| configuration | found of 114 | bp recall | false int bp | false end bp | AIS recall (ais) | end calls bp (end, y12) |
|---|---|---|---|---|---|---|
| default: w1k all jaccard best none 0.1 5 kb 10 kb | 7 | 0.1009 | 17,041 | 10,000 | 0.9947 | 10,000, 10,000 |
| earlier recommendation: w1k clade jaccard best identity:0.95 0.1 5 kb 2 kb | 68 | 0.6154 | 88,137 | 318,924 | 0.9897 | 0, 0 |
| w1k clade jaccard best identity:0.90 0.1 10 kb 1 kb | 77 | 0.6607 | 90,137 | 354,406 | 0.9931 | 4,000, 3,000 |
| highest bp recall: w1k_id80 clade identity k5 none 0.2 10 kb 1 kb | 84 | 0.7405 | 305,332 | 392,069 | 0.9967 | 24,000, 24,000 |
| most found: w1k_l1k clade identity k5 none 0.1 2 kb 1 kb | 89 | 0.7060 | 783,334 | 346,174 | 0.9763 | 10,000, 10,000 |
| w500 clade jaccard best identity:0.90 0.02 10 kb 1 kb | 82 | 0.7036 | 93,019 | 356,323 | 0.9843 | 3,500, 5,500 |

The bp recall Pareto front has 138 configurations and the found front 49 (`results/detect/detect.pareto.*.tsv`).
From 0.7036 to 0.7405 bp recall the interior false bp grows from 93,019 to 305,332, and from 84 to 89 segments found it grows from 305,332 to 783,334.
Every configuration with more than 60 found uses clade exclusion, and the best without it (all, sc-ref median, min-donor identity 0.90, margin 0.02, bridge 0, minimum 1 kb, untangle -l 1000) finds 57 with bp recall 0.2364.

Why segments are missed (`results/detect/missed/best_bp.tsv`, the highest bp recall configuration: 30 missed of 114, 61,266 + 15,340 = 76,606 bp of the 902,805 bp):
- 28 segments (61,266 bp, median length 581 bp, median 53 markers in D'Angiolo Table 3, none terminal): sc_like, every window has its best S. paradoxus identity below 0.95.
  In the 10 longest checked on all four haplotypes, the best S. paradoxus identity per 1 kb window has a median of 0.859 to 0.912 and the best S. cerevisiae outside Alpechin 0.992 to 1.000.
  Example: A017 (5,325 bp) in AHL#0, 8 windows, best S. paradoxus identity median 0.886 (max 0.927), best S. cerevisiae outside Alpechin median 0.999, the same in AIE#0, AVB#0 and CPG_1a#0.
  So the four ScRAP assemblies carry S. cerevisiae sequence there, and no caller on these assemblies can find them: the segment is absent from these four strains, or D'Angiolo called it from markers that the assemblies do not reproduce, we cannot tell which from our data.
- 2 segments (15,340 bp): masked, one window has S. paradoxus identity of at least 0.95 but an S. cerevisiae target (S288C#0) is as good. Example: A111 (2,446 bp) in AHL#0 chrXVI 360,000-361,000, rank 1 S288C#0 identity 0.953, best S. paradoxus LL2012_001#0 0.951.
- 0 segments: no S. paradoxus alignment, donor below the identity threshold, too short, or within 30 kb of a contig end.
For the found segments the median length is 6,902 bp and the median marker count 626.
With the w500 configuration of the table (`balanced.tsv`, 32 missed): 21 sc_like, 6 short, 3 masked, 1 margin, 1 identity.
With 250 bp windows (`w250_j90.tsv`, 37 missed): 13 sc_like, 15 short (S. paradoxus windows found but the segment shorter than the 1 kb minimum), 8 masked, 1 identity, so smaller windows turn sc_like into short, not into found.

Attempt log (number: all4 bp recall and found, best configuration of each variant, `results/detect/compare.tsv`):

| attempt | best found, bp recall | false int, end bp | same configuration as the best all pairs one (w1k clade identity k5 none 0.2 10 kb 1 kb) | kept or dropped |
|---|---|---|---|---|
| all pairs FastGA, existing grid | 84, 0.7405 | 305,332, 392,069 | 84, 0.7405, 314,332, 403,069 | baseline |
| larger S. paradoxus panel | not run | | | all 11 S. paradoxus haplotypes of `scrap135-outgroups.fa` are already in ctl, including CBS432 (the D'Angiolo donor), and the sc_like segments are S. cerevisiae in the assemblies, so a new donor cannot help them |
| `--fastga-haplotype-seeds` (5 min 19 s, 6.39 GB, 733,533 PAF records against 179,114) | 83, 0.7126 | 406,966, 874,998 | 83, 0.7126, 406,966, 874,998 | dropped: 1 fewer found, 2.2 times the end false bp |
| `--no-filter` (1 min 17 s, 1.67 GB, 280,167 records) | 84, 0.7235 | 308,332, 424,069 | 84, 0.7235, 308,332, 424,069 | dropped |
| two-pass exclusion, first pass with clade exclusion | 84, 0.7405 | 314,332, 403,069 | 84, 0.7405, 314,332, 403,069 | dropped for the best rule: the gain is for the rule that uses no clade labels after the first pass (w1k all jaccard median identity:0.90 0.02 0 1 kb) goes from 51 found, 0.2335 to 75 found, 0.6353, false int from 23,403 to 88,662 bp, but the first pass still needs the clade labels |
| two-pass exclusion, first pass without clade exclusion | 84, 0.7405 | 314,332, 403,069 | 84, 0.7405, 314,332, 403,069 | dropped: no change for the label-free rule (51 found, 0.2335) |
| untangle `-w 100` (10 s, 133 MB for AHL#0), every caller configuration | 78, 0.7090 | 365,079, 483,706 | 78, 0.7090, 365,079, 483,706 | dropped: 6 fewer found, more false bp |
| wfmash all pairs `--map-pct-identity 70` | running on lambda01 since 15:31 MST, wfmash at 13.5% after 32 min | | | |

Extra AIS calls (task 4), recommended rule in panel ais (`$W/opt/aischeck/`): 32 calls of 2 to 3 kb at a 9 kb period, 91,000 bp, lie in the rDNA arrays (AIS#1 chrXII 593 to 696 kb, AIS#2 chrXII 507 to 591 kb and 697 to 782 kb), and 4 calls of 7 to 8 kb (31,000 bp) lie within 9 kb of a contig end (AIS#1 chrVIII, chrXIII, chrXIV, AIS#2 chrII).

### Why the 30 missed segments are missed (2026-12-11)

Question: are the missed segments absent from our four assemblies, misplaced by the coordinate transfer, or present but not called?
Example: A017 (5,325 bp, chrIV) is carried, per D'Angiolo, only by CGD and CGE, two Alpechin strains that ScRAP did not assemble, and at its 551 markers AHL#0 has the S. paradoxus base at 3 and the S. cerevisiae base at 547.

How D'Angiolo et al. 2020 built Table 3 (accepted manuscript HAL hal-03430153, Methods, "Mapping LOH and introgressions' boundaries", pages 18 to 20, and "Natural and experimental yeast strains", page 13):
- Data: Illumina short reads of 17 Alpechin strains (ABM, AHL, AHM, AID, AIE, AQA, AQD, ATQ, AVB, BRK, CDT, CGD, CGE, CPG, YAE, YBR, YDM, Supplementary Table 1), "previously reported" in Peter et al. 2018 or newly sequenced (page 13).
- Reference and markers: "a defined set of single nucleotide markers derived from the alignment of DBVPG6765 (Wine/European S. cerevisiae) and CBS432 (European S. paradoxus) genome assemblies. We generated a list of 1059399 reliable markers between the two assemblies using the software nucmer" (page 18 to 19), "We mapped Illumina reads on the S. cerevisiae DBVPG6765 assembly using BWA", "We used the software freebayes (v0.9.5) to call markers" (page 19).
- Genotype per marker: "If the allelic fraction equals 0 or 1 the marker is in homozygosity for the S. cerevisiae or the S. paradoxus subgenome", "Markers with a coverage <20 were considered unassigned", "<50" for the Alpechins except YAE and YDM (page 19).
- Minimum per segment: "regions containing at least 10 consecutive markers in homozygosity (interspaced by less than 10 markers with a different state)", applied to the Alpechins as "homozygous introgressions" (page 19).
- Validation: "we tested the reliability of LOH and introgression predictions by manually inspecting recombinant reads spanning their boundaries using IGV (v2.3.68). LOH and introgressions for which we could not find recombinant reads were excluded" (page 19).
- Per strain, then merged: "For each of the introgressed clades (including Alpechin), we separately summed up the introgressions in their isolates in order to build a pan-introgression reference collection. In case multiple isolates within the same clade had different boundaries for an overlapping introgression, the largest event was kept" (page 19), and "902805 bp (with a range of 467265 – 583627 bp in individual strains)" (page 20).
- So Table 3 is the union over 17 strains, and the per-strain carriers are in the Fig. 1b source data (`MOESM4`, columns "#strains carrying the introgression" and "Strains carrying the introgression"), copied to `results/detect/dangiolo2020_fig1b_carriers.tsv`.

ScRAP and D'Angiolo name the same strains: AHL is CBS3081, AIE CBS2910, AVB CECT10266 and CPG 1560 (AQ1560) in both supplements (ScRAP Supp. Table 1, D'Angiolo Supp. Table 1), and ScRAP CPG_1a is a monosporic derivative of 1560.
The other 13 Alpechin strains are not in the 142 ScRAP strains.
ScRAP DBVPG6765 is the public Yue et al. assembly (GCA_002057805.1) that D'Angiolo used.

Checks (`30-markers.sh`, `30-markers.py`, `results/detect/markers.tsv`, `results/detect/missed30.tsv`): we mapped each Table 3 segment +-5 kb of DBVPG6765#0 with minimap2 asm20 to CBS432#0 and to each Alpechin haplotype, rebuilt the markers as the DBVPG6765#0 to CBS432#0 mismatches inside the segment, and read the base each Alpechin haplotype carries there.
- Coordinates: our marker count over D'Angiolo's is 0.71 to 1.44 (median 1.03) over the 114 segments, and the segment start mapped to CBS432#0 lies a median of 9 bp (maximum 207 bp, 112 of 114 mapped) from the CBS432 start in Table 3, so the Table 3 coordinates fit our DBVPG6765#0 and CBS432#0.
- Placement: for 29 of the 30 missed segments, segment and both 5 kb flanks map collinearly to the same contig of all four haplotypes and overlap our projection by 1.00. A060 has one extra 566 bp record inside its left flank, outside the segment. A102 maps across two contigs in AIE#0 (right flank on another contig), and AIE does not carry A102.
- DBVPG6765 itself: the markers are by definition DBVPG6765#0 against CBS432#0 differences, and DBVPG6765#0 has 0 kept S. paradoxus calls at 10 kb outside chrMT (section above), so DBVPG6765 is S. cerevisiae there.

Verdict for the 30 segments missed by the highest bp recall configuration:
- 19 absent (58,677 bp): D'Angiolo lists none of AHL, AIE, AVB, CPG among the carriers, and at the rebuilt markers all four haplotypes carry the S. cerevisiae base (at most 9 S. paradoxus bases of 18 to 1,163 markers). Example: A103 (11,489 bp, 1,186 markers) is carried by AID only, AHL#0 has 7 S. paradoxus and 1,154 S. cerevisiae bases.
- 8 present but short (135 to 582 bp): the D'Angiolo carriers among our four carry the S. paradoxus base at most markers, the non-carriers the S. cerevisiae base. Example: A041 (210 bp) is carried by AIE, AVB, CPG, which have 19 S. paradoxus of 20 markers, and AHL, not a carrier, has 1 of 20. These are below the 1 kb windows of untangle and the 1 kb minimum segment.
- 1 partial and short: A050 (580 bp) is carried by AVB and CPG, which have the S. paradoxus base at 8 of 34 markers.
- 2 masked (15,340 bp): A102 (12,894 bp) is carried by AHL, AVB, CPG, which have the S. paradoxus base at 16, 128 and 349 of 1,188 markers (the Table 3 span is the largest event over the 8 carriers), and A111 (2,446 bp) by AHL with 107 of 290.
- Over all 114, 95 segments are carried by at least one of our four strains: 67 name AHL, AIE, AVB or CPG in the carrier column and 28 have the value "ALL" (17 of 17 strains, column "#strains carrying the introgression" = 17), and the 84 found are all among them (57 named, 27 "ALL").
So with these four assemblies the ceiling is 95 of 114, we find 84 of 95, and of the 11 carried but missed, 9 are 135 to 582 bp long and 2 are carried only in part.

### Per-assembly truth from markers (2026-12-11)

Question: which S. paradoxus segments does each of our four assemblies really carry, independent of our caller and of the D'Angiolo carrier list?
Example: D'Angiolo list 15 strain names for A040 (chrV, 13,315 bp) but give 16 carriers, CPG is not among the names, and CPG_1a#0 has the S. paradoxus base at 1,281 of 1,393 markers there, in two runs (521,213-527,240 and 527,853-534,492) that match the two CPG intervals of their per-strain data (521,213-527,255 and 527,854-534,528).

Method (`31-pertruth.sh`, `31-pertruth.py`, `32-strain-compare.py`, `results/detect/pertruth/`):
- Markers: DBVPG6765#0 (16 nuclear contigs) mapped with minimap2 asm20 to CBS432#0, mismatches in primary records with mapq >= 5: 1,140,295 markers on 10,331,415 aligned bp (D'Angiolo: 1,059,399 markers on 11,210,867 bp with nucmer).
- The base of each Alpechin haplotype at each marker, from DBVPG6765#0 mapped the same way to the haplotype: S. paradoxus 45,124 (CPG_1a) to 53,288 (AHL), S. cerevisiae 1,080,921 to 1,090,820, no base 3,107 to 6,119.
- Runs, D'Angiolo's rule, along the haplotype: S. paradoxus markers joined across fewer than 10 S. cerevisiae markers, kept with at least 10 S. paradoxus markers, split where consecutive markers are more than 5 kb apart in the haplotype (unaligned sequence such as the rDNA array).
- Result: 117 runs (580,108 bp in DBVPG6765#0 coordinates) in AHL#0, 111 (529,429 bp) in AIE#0, 118 (507,973 bp) in AVB#0, 111 (513,347 bp) in CPG_1a#0, 457 in total, `runs.tsv`.
- Coordinate fix (2026-12-11, evening): the first version placed markers of reverse-strand records at wrong haplotype positions (the target position started at the record end instead of its start). Primary records with mapq >= 5 on the reverse strand cover 86,425 bp of AHL#0, 63,583 of AIE#0, 496,030 of AVB#0 (the chrVII_chrXII fusion) and 88,913 of CPG_1a#0. The fix changed 468 runs into 457. Every run-based number in this file comes from the fixed runs (`42-rescore.sh`). Marker states and segment classes did not change, because they live in DBVPG6765#0 coordinates.
- D'Angiolo per-strain intervals: Extended Data Fig. 1a source data (MOESM7, FigS1a), 1,453 intervals in 17 strains and the living ancestor, `dangiolo2020_figS1a_perstrain.tsv`.

Per-assembly truth against D'Angiolo (`strain_compare.tsv`):
- Their homozygous S. paradoxus intervals with a run of ours: AHL 77 of 77, AIE 70 of 71, AVB 78 of 79, CPG 72 of 73. The three without a run: A050 (580 bp) in AVB and CPG, 8 S. paradoxus of 34 markers in both assemblies, and AIE chrXII 1,004,103-1,005,635 (1,532 bp), 16.5 kb from the contig end, where 169 of 2,751 A091 markers have no base in AIE#0.
- Table 3 segment by haplotype (456 pairs) against the Fig. 1b carrier list (`segments.tsv`): 252 carrier and present, 198 non-carrier and absent, 6 disagree.
  - Non-carrier but present, 2: A020 in AIE (300 S. paradoxus markers, run 511,020-517,224) and A040 in CPG_1a (1,281 markers). Both carrier lists name 15 strains for 16 carriers, and the per-strain data has AIE 511,021-514,571 and CPG 521,213-527,255 plus 527,854-534,528: the Fig. 1b list misses one name in each.
  - Carrier but absent, 4: A050 in AVB and CPG_1a (8 of 34 markers, below 10), and A102 in AHL (16 of 1,188) and AVB (10 of 1,188, 384 markers without a base). The per-strain data gives A102 as heterozygous S. cerevisiae/S. paradoxus in AHL, AVB and CPG (AHL and AVB 736,323-737,789, CPG 736,323-749,217), and ScRAP assembled one haplotype per strain (AHL, AVB haploid, CPG_1a a spore), which here carries mostly the S. cerevisiae copy (CPG_1a 349 S. paradoxus markers).
- Table 3 segments present by markers in at least one of our four assemblies: 94 of 114 (the 95 carried minus A050). The 20 others are the 19 absent segments of the section above and A050.
- The 27 segments found although no name of ours is in the carrier column are 27 of the 28 "ALL" segments, and markers show each of the 28 present in all four haplotypes.

Callers against the per-assembly truth (`score.tsv`, `strain_compare.log.txt`; the highest bp recall configuration, then w500 clade jaccard best identity:0.90 0.02 10 kb 1 kb):
- Table 3 segments present by markers and found by a kept S. paradoxus call: AHL 62 of 66, AIE 50 of 57, AVB 61 of 67, CPG_1a 57 of 64, union 85 of 94 (highest bp recall), and AHL 62, AIE 50, AVB 58, CPG_1a 55, union 82 of 94 (w500).
- Present but not found by the highest bp recall configuration: the 8 short segments A011, A035, A041, A071, A075, A085, A088, A113 (135 to 582 bp) and A111 (AHL, 107 of 290 markers).
- bp recall of the runs inside Table 3 segments, per haplotype: 0.9547, 0.9679, 0.9698, 0.9654 (highest bp recall), 0.9652, 0.9690, 0.9633, 0.9574 (w500).
- Call bp outside every run, four haplotypes: 787,535 bp (highest bp recall) and 427,119 bp (w500), `score.tsv`. At 100 bp steps for the highest bp recall configuration (788,100 bp), within 5 kb of a run 487,700 bp (segment ends extended by the 1 kb windows and the 10 kb bridge), 5 to 20 kb from a run 200,700 bp, far from a run but within 30 kb of a contig end 26,200 bp, and far from a run in the interior 73,500 bp.
- The interior calls far from any run, highest bp recall configuration: 10 calls, 77,000 bp, of which AHL#0 chrXII 453,000-508,000 (55,000 bp) and AVB#0 chrXII_chrVII 483,000-492,000 (9,000 bp) have no DBVPG6765#0 alignment (rDNA array), and 8 calls of 1 to 3 kb.

Runs outside the D'Angiolo per-strain intervals (task 4, `strain_compare.tsv`, kind "run, dangiolo none"):
- 140 runs over the four haplotypes, 161,936 bp, median 469 bp (36 to 12,188 bp): 93 under 1 kb, 30 of 1 to 2 kb, 9 of 2 to 5 kb, 8 of 5 kb or more.
- 115 of 140 (150,399 bp) lie within 30 kb of a DBVPG6765#0 contig end, the subtelomeres D'Angiolo excluded, for example chrX 19,092-26,492 (7,400 bp, 546 S. paradoxus markers) in AHL#0 and AVB#0. The other 25 runs are 11,537 bp in total.
- The highest bp recall configuration overlaps 25 of the 140 (18 of the 47 of 1 kb or more), w500 overlaps 18 (15 of 47).

### Finding every marker run with impg untangle (2026-12-11)

Question: does impg untangle find all 457 S. paradoxus marker runs of AHL#0, AIE#0, AVB#0 and CPG_1a#0 (`results/detect/pertruth/runs.tsv`, the per-assembly truth chosen by the user on 2026-12-11)?
Example: the run AHL#0 chrI 209,578-210,068 (490 bp, 26 S. paradoxus markers) is never called, because in every 100 bp window untangle finds DBVPG6765#0 at identity 0.99 to 1.00 and the best S. paradoxus at 0.80 to 0.86, and its markers come from DBVPG6765#0 chrVIII, a subtelomeric paralog mapped onto chrI.
Scores: runs found (a kept S. paradoxus call overlaps the run), bp recall (S. paradoxus call bp inside runs over 2,138,269 run bp), false bp (call bp of any donor outside every run, interior or within 30 kb of a contig end).
All numbers below come from the runs after the coordinate fix (`42-rescore.sh`). The numbers of the first version are in commit 91b1fff.

Scripts:
- `17-opt-grid.py --runs runs.tsv --minlens 0,250,500,1000,2000,3000`: the grid also scores the runs (columns runs_*). The baseline configuration gives the same numbers in the grid and in `33-runscore.py` (314 of 457, 0.9030, 470,299 and 317,236 bp).
- `33-runscore.py`: per haplotype runs found, bp recall, false bp, for one set of kept segments or the union of several.
- `34-run-missed.py`: the cause of each missed run from the BEDPE windows over it and the all-pairs PAF (not_aligned, no_rows, no_sp, short, masked, margin) with the flags shorter_than_window and end30kb.
- `35-runs-grid.sh`, `36-runs-summary.py`: the run-scored grid on the four Alpechin queries (13,440 configurations per untangle set) and its summary. `RUNS=FILE` scores against another truth.
- `37-variant-untangle.sh`: untangle -w 500, 250 and 100 on an alignment variant of `25-detect-align.sh`.
- `38-union.sh`: kept segments of chosen configurations and the score of their union.
- `41-variant-runs.sh VARIANT`: one alignment variant end to end (alignment, untangle at -w 1k, 500, 250, 100, grids on both truths).
- `42-rescore.sh`: rebuilds both truths and rescores every untangle set, the union 2 kept segments, the causes and the identities (`results/detect/pertruth/`, `results/detect/pertruth_strict/`, `results/runs/rsummary_pertruth*`).

Attempt log on the 457 runs (best configuration of each untangle set by runs found, then bp recall, `results/runs/rsummary_pertruth.txt`):

| attempt | best configuration | runs found | bp recall | false int bp | false end bp | kept or dropped |
|---|---|---|---|---|---|---|
| baseline, FastGA, -w 1k (id80) | clade identity k5 none 0.2 10 kb 1 kb | 314 | 0.9030 | 470,299 | 317,236 | baseline |
| FastGA -w 1k, -w 2k | | 315, 290 | 0.9030, 0.8741 | 472,037, 477,988 | 327,459, 349,316 | dropped |
| FastGA -w 500 | clade identity k5 none 0.2 10 kb 500 | 333 | 0.9293 | 452,890 | 348,307 | kept |
| FastGA -w 250 | clade identity k5 none 0.2 10 kb 0 | 343 | 0.9413 | 334,157 | 352,088 | kept |
| FastGA -w 100 | clade identity k5 none 0.2 5 kb 0 | 365 | 0.9524 | 468,627 | 348,320 | kept |
| `--no-filter`, -w 1k / 500 / 250 / 100 | | 316 / 338 / 346 / 366 | 0.9033 / 0.9322 / 0.9430 / 0.9528 | 453,034 / 439,517 / 315,392 / 475,264 | 340,868 / 365,933 / 371,490 / 395,373 | dropped (1 more run than FastGA at -w 100) |
| `--fastga-haplotype-seeds` (hs), -w 1k / 500 / 250 | | 338 / 360 / 373 | 0.9257 / 0.9577 / 0.9704 | 541,605 / 493,305 / 443,163 | 745,433 / 828,417 / 838,882 | kept |
| hs, -w 100 | clade identity k5 none 0.2 5 kb 0 | 400 | 0.9812 | 612,930 | 884,954 | best single configuration |
| hs + `--num-mappings 1:1` (hs11), -w 1k / 500 / 250 | | 326 / 339 / 349 | 0.9090 / 0.9347 / 0.9455 | 620,091 / 595,898 / 461,140 | 540,815 / 538,020 / 527,911 | see below |
| hs11, -w 100 | clade identity k5 none 0.2 10 kb 0 | 375 | 0.9559 | 649,869 | 536,563 | see below |
| union 2: hs -w 100, 250, 500, 1k, FastGA -w 100, `--no-filter` -w 100 | the 6 best of the first version | 406 | 0.9857 | 1,098,163 | 960,893 | highest recall |

Not rescored after the fix, all dropped in the first version: other untangle options at -w 1k (-l, -j 0.5, -s, --unidirectional, --min-result-identity), -w auto, -w 5k, two-pass exclusion, every S. cerevisiae target excluded, union 1 and the union with the min-donor rule.

Per haplotype, best single configuration (hs -w 100): AHL 105 of 117 (bp recall 0.9850), AIE 96 of 111 (0.9807), AVB 103 of 118 (0.9784), CPG_1a 96 of 111 (0.9802), against the baseline 84, 73, 83, 74 of the same totals. Union 2: 107, 97, 104, 98.

Causes of the 143 runs missed by the baseline (`results/detect/pertruth/baseline.causes.tsv`):
- masked, 78: a S. cerevisiae target is rank 1 in every window over the run, most often DBVPG6765#0 in 46, S288C#0 in 25, CPI_1c#0 in 7 (in clade mode the other Alpechin strains are excluded, and k5 has no fifth S. cerevisiae target, so the reference is 0). 68 of the 78 runs are shorter than the 1 kb window, 34 lie within 30 kb of a contig end.
- no_sp, 65: windows exist but no S. paradoxus target, 64 of 65 within 30 kb of a contig end. With the hs alignment and -w 100 only 1 run of the 51 union-2 misses remains no_sp.
- not_aligned, short and margin, 0.
- 108 of the 143 runs are shorter than 1 kb (median 444 bp), and 42 of the 143 come from markers of another DBVPG6765#0 chromosome (paralogous subtelomeric mapping).

The 51 runs that union 2 still misses (`results/detect/pertruth/union2.causes.tsv`, causes from the hs -w 100 windows and the hs PAF):
- masked, 50, 44 of them within 30 kb of a contig end. The most frequent rank-1 target over the run is S288C#0 in 29, DBVPG6765#0 in 16, CPI_1c#0 in 5.
- no_sp, 1, within 30 kb of a contig end.
- 24 of the 51 runs come from markers of another DBVPG6765#0 chromosome.
- The 6 interior masked runs are 166 to 583 bp with 10 to 61 markers. Example: AHL#0 chrXIV 738,653-738,968 (315 bp, 11 markers), where S288C#0 has identity 1.000 in the first three 100 bp windows and the best S. paradoxus 0.891 to 0.921, so S288C carries the same sequence and untangle has no S. paradoxus-specific signal there.
- All 51 lose their support under strict markers (next section).
- impg: no untangle behaviour causes a miss.

### Are the marker runs truth artefacts? Strict markers (2026-12-11)

Question: are the runs that impg misses real S. paradoxus sequence, or positions where only DBVPG6765 differs (a DBVPG6765-private allele that the D'Angiolo marker definition counts as S. paradoxus)?
Example: AHL#0 chrXIV 738,653-738,968 (11 D'Angiolo markers) has S288C#0 at identity 1.000 against the best S. paradoxus at 0.89 to 0.92, so the "S. paradoxus" bases there are shared with S288C, and no strict marker supports the run.

Method (`39-strict.sh`, `31-pertruth.py ... strict`, `40-run-identity.py`, `43-strict-lost.py`, `results/detect/pertruth_strict/`):
- Strict marker: a DBVPG6765#0 position where all 11 S. paradoxus haplotypes (CBS432, LL2011_012, LL2012_001, LL2012_016, MSH604, N44, R23, UFRJ50816, UWOPS919171, WX20, YPS138, each mapped like CBS432) have the same base, and DBVPG6765#0, S288C#0 and CPI_1c#0 (the only non-Alpechin S. cerevisiae of the panel) each have another base.
- Runs with the same D'Angiolo rule as above.
- Limit: with 3 non-Alpechin S. cerevisiae, a real introgression shared by S288C or CPI_1c loses its markers, and a region that one of the 11 S. paradoxus assemblies does not cover loses them too.

Result:
- 775,071 strict markers, against 1,140,295 D'Angiolo markers.
- Runs: AHL 78 (496,526 bp in DBVPG6765#0 coordinates), AIE 72 (454,577), AVB 78 (438,139), CPG_1a 70 (426,620), 298 in total, against 457.
- D'Angiolo-marker runs overlapped by a strict run (so with at least 10 strict S. paradoxus markers): 308 of 457. The other 149 runs (193,849 bp) lie within 30 kb of a contig end in 106 cases and come from another DBVPG6765#0 chromosome in 36.
- Misses without strict support: 117 of the 143 baseline misses, 57 of the 57 hs -w 100 misses, 51 of the 51 union-2 misses.

D'Angiolo per-strain intervals under strict markers (`strain_compare.tsv`):
- Homozygous S. paradoxus intervals with a strict run: AHL 72 of 77, AIE 66 of 71, AVB 71 of 79, CPG 65 of 73 (D'Angiolo markers: 77, 70, 78, 72).
- Strict runs outside their intervals: 14 runs, 23,017 bp (D'Angiolo markers: 140 runs, 161,936 bp).
- Table 3 segment by haplotype: carrier and absent 21 (D'Angiolo markers: 4), for example A006 in AIE (0 strict S. paradoxus, 359 strict S. cerevisiae markers).
- Why the 26 interval-haplotype pairs (11 distinct intervals) lose strict support (`strict_lost.tsv`, 2,172 D'Angiolo markers inside them): one of the other 10 S. paradoxus haplotypes has no base 1,322, the 11 S. paradoxus disagree 293, S288C#0 or CPI_1c#0 has no base 186, CPI_1c#0 has the S. paradoxus base 207, S288C#0 has it 57, strict 107. So the strict truth loses these intervals mostly because a S. paradoxus assembly does not align there, not because S. cerevisiae shares the allele.

Callers against the strict runs (`results/runs/rsummary_pertruth_strict.txt`, best configuration per set; `results/detect/pertruth_strict/*.score.tsv` for the baseline and union 2):

| set | runs found of 298 | bp recall | false int bp | false end bp |
|---|---|---|---|---|
| baseline (FastGA -w 1k id80) | 274 | 0.9693 | 565,646 | 411,435 |
| FastGA -w 100 | 298 | 0.9976 | 552,958 | 468,614 |
| `--no-filter` -w 100 | 298 | 0.9976 | 518,473 | 502,581 |
| hs -w 100 | 298 | 0.9970 | 728,248 | 1,076,676 |
| hs11 -w 100 | 298 | 0.9974 | 641,045 | 558,242 |
| union 2 | 298 | 0.9995 | 1,217,003 | 1,154,166 |

At -w 250 every set finds 294 of 298, at -w 500 286, at -w 1k 272 to 274.
False bp grow against the strict truth because 149 runs no longer count as truth.

Identity per run (`40-run-identity.py`, `identity.tsv`): the median over the 100 bp windows of the hs -w 100 untangle of the best non-Alpechin S. cerevisiae identity against the best S. paradoxus identity.
- D'Angiolo-marker runs: closer to S. paradoxus 330, closer to S. cerevisiae 104, tie 23, of 457.
- Strict runs: closer to S. paradoxus 293, closer to S. cerevisiae 5, of 298.
- D'Angiolo-marker runs by identity class and strict support: S. cerevisiae closer 104 (95 without strict support), S. paradoxus closer 330 (295 with strict support), tie 23 (19 without).

### One-to-one filter on the all-pairs alignment (2026-12-11)

Question: does `--num-mappings 1:1` remove the false calls near contig ends of the hs alignment without losing true runs?
Example: hs -w 100 calls 884,954 bp within 30 kb of a contig end outside every run, hs11 -w 100 calls 536,563 bp.

Variants in `25-detect-align.sh`: hs11 (`--aligner fastga --fastga-haplotype-seeds --num-mappings 1:1`) and wfmash70_11 (`--aligner wfmash --map-pct-identity 70 --num-mappings 1:1`), each through `41-variant-runs.sh`.

hs11 against hs:
- Alignment: 5 min 39.66 s and 6.44 GB for hs11, 5 min 18.82 s and 6.39 GB for hs, 324,834 and 733,533 PAF records. No crash.
- D'Angiolo-marker runs, -w 100: 375 against 400 of 457 found, false end bp 536,563 against 884,954, false interior bp 649,869 against 612,930.
- The 36 runs that hs -w 100 finds and hs11 -w 100 misses: 0 with strict support, 35 within 30 kb of a contig end, closer to S. cerevisiae 24, tie 10, closer to S. paradoxus 2 (`38-union.sh` dump in opt/runs/hs11cmp on lambda01). hs11 finds 11 runs that hs misses.
- Strict runs, -w 100: 298 of 298 for both, false end bp 558,242 against 1,076,676, false interior bp 641,045 against 728,248.
- So the 1:1 filter removes 518,434 false end bp against the strict truth and loses no strict run. The runs it loses are the ones without strict support.

wfmash70 (`--aligner wfmash --map-pct-identity 70`) and wfmash70_11 (plus `--num-mappings 1:1`), finished 2026-12-12, with the hs11 -w 100 call rule (clade identity k5 identity:0.9 0.2 5 kb 0) at -w 100 (`45-default-check.sh`, `results/runs/final/`):

| alignment | align time | RSS | PAF records | strict: runs found | bp recall | false int bp | false end bp | D'Angiolo markers: runs found | bp recall | false int bp | false end bp |
|---|---|---|---|---|---|---|---|---|---|---|---|
| hs11 | 5 min 39.66 s | 6.44 GB | 324,834 | 298 of 298 | 0.9974 | 641,045 | 558,242 | 371 of 457 | 0.9544 | 526,260 | 422,782 |
| wfmash70 | 4 h 47 min 29 s | 18.66 GB | 12,905 | 298 of 298 | 0.9967 | 628,902 | 796,922 | 395 of 457 | 0.9736 | 514,617 | 619,477 |
| wfmash70_11 | 3 h 51 min 29 s | 18.99 GB | 12,047 | 298 of 298 | 0.9967 | 652,714 | 778,752 | 390 of 457 | 0.9690 | 538,429 | 611,246 |

- Against the strict runs all three find 298 of 298. wfmash70 and wfmash70_11 call 238,680 and 220,510 bp more within 30 kb of a contig end than hs11, and take 51 and 41 times as long to align.
- Against the D'Angiolo-marker runs wfmash70 finds 28 runs that hs11 misses and misses 4 that hs11 finds (`wfmash70_w100.pertruth.diff.tsv`). None of the 28 has strict support; by identity 18 are closer to S. cerevisiae, 9 tie, 1 closer to S. paradoxus. wfmash70_11: 26 and 7, of the 26 17 closer to S. cerevisiae, 8 tie, 1 closer to S. paradoxus.
- So wfmash does not find any strict run that hs11 misses, and hs11 stays the paper setting against these two.
- The first wfmash70 run (2026-12-11 15:31 MST) died at the end because 25-detect-align.sh was replaced on lambda01 while it ran. The numbers above come from the clean re-run (`41-variant-runs.sh wfmash70`, finished 2026-12-12 02:52 MST); `47-chain-wfmash.sh` then started wfmash70_11 only after checking that wfmash70 ended.

### Paper choices (user, 2026-12-11)

Current choices (user, 2026-12-12), which replace the truth and call rule below:
- Truth (truth A): the AIS S. kudriavzevii regions of ScRAP (positive control) plus the 173 D'Angiolo 2020 homozygous S. paradoxus intervals confirmed by Peter et al. 2018 (section "Confirmed truth"). Caption limits: Peter confirms on the same reads, not independent data; full containment of an ORF confirms long intervals (0 of 45 under 1 kb, 68 of 72 at 10 kb and over).
- Call rule: rule (c), nearest species (section "Rule (c), nearest species, and the rule ladder"): each 100 bp untangle window takes the species of its rank-1 haplotype outside the query's clade, adjacent windows of one species merge, no threshold, no minimum length, no bridging, no margin.
- Alignment: the impg align default (impg 6546e0a), with hs11 and wfmash70 as comparisons; untangle -w 100.
- Main table: `results/final/main_confirmed.tsv` (`64-final-rulec.py`). Supplement: rules (a) and (b) on truth A `results/final/supp_rules_ab_confirmed.tsv`, the rule ladder `results/final/supp_rule_ladder.tsv`, the 300 D'Angiolo intervals `results/final/supp_dangiolo300_*.tsv` (scored with rules (a) and (b)), and the truths we built `results/final/supp_built_by_us_*.tsv`.

Earlier choices (2026-12-11 and 2026-12-12 morning, replaced by the block above):

- Truth: the main text uses the strict-marker runs (298 runs, `results/detect/pertruth_strict/runs.tsv`). The supplement gives the D'Angiolo-marker runs (457 runs, `results/detect/pertruth/runs.tsv`) and the 26 D'Angiolo interval-haplotype pairs without a strict run, with the reason for each.
- Detection (2026-12-11): hs11 -w 100, that is `impg align --aligner fastga --fastga-haplotype-seeds --num-mappings 1:1` (FastGA -H -f10), untangle -w 100, call rule clade identity k5 identity:0.9 0.2 5 kb 0 (the best configuration of hs11 -w 100 against the strict runs).
- Detection (2026-12-12): plain `impg align` of impg 6546e0a, whose default is FastGA -H -f2 plus 1:1, with the same untangle and call rule. The user's rule was to switch if the new default matches or beats hs11 -w 100 on the strict truth; it finds the same 298 of 298 strict runs with 47,358 fewer false bp (next section).

Final tables (`44-final-tables.py results`, `results/final/`):
- `main_detection_strict.tsv`: the impg align default (default_w100), hs11 -w 100 and the baseline (FastGA -w 1k id80) per haplotype against the strict runs. The default finds 298 of 298 runs, bp recall 0.9973, false bp 663,380 interior and 488,549 within 30 kb of a contig end. hs11 -w 100 finds 298 of 298 runs (AHL 78 of 78, AIE 72 of 72, AVB 78 of 78, CPG_1a 70 of 70), bp recall 0.9974, false bp 641,045 interior and 558,242 within 30 kb of a contig end. The baseline finds 274 of 298, bp recall 0.9693, false bp 565,646 and 411,435.
- `supp_detection_dangiolo.tsv`: the same three callers against the D'Angiolo-marker runs. The default finds 371 of 457, bp recall 0.9525, false bp 549,062 and 357,806. hs11 -w 100 with the call rule above finds 371 of 457, bp recall 0.9544, false bp 526,260 and 422,782. The baseline finds 314 of 457.
- `supp_truths.tsv`: the two truths per haplotype: runs, run bp, D'Angiolo-marker runs with a strict run, D'Angiolo homozygous S. paradoxus intervals with a run, runs outside the intervals.
- `supp_lost_intervals.tsv`: the 26 interval-haplotype pairs (11 distinct intervals), the Table 3 segments they overlap, the D'Angiolo markers inside split by the first strict condition that fails, and the main reason: an S. paradoxus haplotype has no aligned base 15, fewer than 10 strict S. paradoxus markers in the haplotype 5, the 11 S. paradoxus haplotypes disagree 4, CPI_1c has the S. paradoxus base 2.
- `supp_all_sets.tsv`: every alignment variant and window, best configuration per untangle set, against both truths.
- The kept segments and per-run misses of the chosen configuration: `results/runs/final/`.

### New impg align default against hs11 -w 100 (2026-12-12)

Question: does plain `impg align` of impg 6546e0a (FastGA haplotype seeds with -f2, then 1:1, the default merged in impg PR #413) detect the strict runs as well as hs11 -w 100 (FastGA -H -f10, 1:1)?
Example: the run CPG_1a#0 chrXV 12,095-13,295 (1,200 bp, 55 D'Angiolo markers, no strict support, closer to S. cerevisiae) is called by the default and not by hs11; no strict run differs between the two.

Method (`45-default-check.sh def def_f10`): alignment with impg 6546e0a (built with `ci-tmp/env.sh` on lambda01), `--sparsify none` as for every variant; index and untangle -w 100 with impg d98a430 as for hs11 (its untangle code is the same in 6546e0a); the hs11 call rule; `33-runscore.py` on both truths; `46-run-diff.py` for the runs found by one and not the other. def_f10 adds `--fastga-frequency 10` to separate the -f2 change from the FastGA and sweepga version change between d98a430 and 6546e0a.

| alignment | FastGA options | align time | RSS | PAF records | strict: runs found | bp recall | false int bp | false end bp | D'Angiolo markers: runs found | bp recall | false int bp | false end bp |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| hs11 (impg d98a430) | -H | 5 min 39.66 s | 6.44 GB | 324,834 | 298 of 298 | 0.9974 | 641,045 | 558,242 | 371 of 457 | 0.9544 | 526,260 | 422,782 |
| def_f10 (impg 6546e0a, -f 10) | -H | 3 min 18.95 s | 6.42 GB | 324,834 | 298 of 298 | 0.9974 | 641,045 | 558,242 | 371 of 457 | 0.9544 | 526,260 | 422,782 |
| def (impg 6546e0a default) | -H -f2 | 2 min 18.50 s | 4.08 GB | 300,573 | 298 of 298 | 0.9973 | 663,380 | 488,549 | 371 of 457 | 0.9525 | 549,062 | 357,806 |

- def_f10 gives the same PAF record count and the same scores as hs11, so the FastGA and sweepga update changes nothing here; every difference of def comes from -f2. The align times were measured on a shared lambda01 at different loads (hs11 on 2026-12-11, def and def_f10 on 2026-12-12 07:26 to 07:43 MST).
- Strict truth: def and hs11 find the same 298 runs. def calls 69,693 fewer false bp near contig ends and 22,335 more in the interior, 47,358 fewer in total. Its bp recall is 0.0001 lower (AVB 0.9962 against 0.9967, AHL 0.9971 against 0.9969).
- D'Angiolo-marker truth: both find 371 of 457. hs11 alone finds 3 runs, all at the start of AVB#0 chrVII_chrXII (102-749, 1,143-1,635, 2,424-3,611, markers from DBVPG6765#0 chrXVI and chrIX, 1 closer to S. cerevisiae, 2 ties). def alone finds 3 runs in CPG_1a#0 (chrI 2,049-2,296, chrXII 1,122,749-1,124,057, chrXV 12,095-13,295, all closer to S. cerevisiae). None of the 6 has strict support (`def_w100.pertruth.diff.tsv`).
- Decision under the user's rule: the default matches hs11 on the strict runs and has fewer false bp, so the paper uses the default (`results/final/`, caller default_w100).

### Published truth: the D'Angiolo per-strain intervals, rules fixed before scoring (2026-12-12)

Goal set by the user on 2026-12-12: the truth is the introgressions published by another group, used as published, and impg untangle must find them. The strict-marker runs and the D'Angiolo-marker runs above are built by us and stay only as supplementary context.

Truth (`48-lift-published.py`, written and run before any scoring on it):
- D'Angiolo et al. 2020, Extended Data Fig. 1a source data (MOESM7, `dangiolo2020_figS1a_perstrain.tsv`), every "Homozygous S. paradoxus" interval of AHL, AIE, AVB and CPG, no filtering, merging or dropping. Recounted from the file: AHL 77, AIE 71, AVB 79, CPG 73, 300 in total. Their "Heterozygous S. cerevisiae/S. paradoxus" intervals (AHL 1, AVB 1, CPG 1) are scored separately.
- The intervals are in DBVPG6765 coordinates. We lift them to AHL#0, AIE#0, AVB#0 and CPG_1a#0 with the minimap2 asm20 alignments of DBVPG6765#0 to each haplotype (as in `30-markers.sh`, independent of impg and FastGA): primary records with mapq >= 5, the longest record where primary records overlap, the haplotype contig that receives most interval bases, from the lowest to the highest projected position. An interval that does not lift would count as missed; all 300 lift, each to one haplotype contig.
- Limit: D'Angiolo called the intervals from Illumina reads of their isolates, ScRAP assembled possibly different isolates of the same strains (CPG against the spore CPG_1a). We measure, by identity, how many intervals have no S. paradoxus-like sequence in our assemblies, and keep them in the truth.

Rule (a), fixed a priori from a principle:
- Input: the impg untangle BEDPE of each Alpechin haplotype (-w 100, -n 0, every row).
- A 100 bp window is S. paradoxus when its best identity to a S. paradoxus haplotype exceeds its best identity to a S. cerevisiae haplotype outside the Alpechin clade (S288C#0, DBVPG6765#0, CPI_1c#0). A missing class counts as identity 0, a tie is not S. paradoxus.
- Merging and length from D'Angiolo's own run rule (at least 10 S. paradoxus markers, joined across fewer than 10 S. cerevisiae markers) translated with their own marker density (1,059,399 markers on 11,210,867 bp, one marker per 10.6 bp): 10 markers are about 106 bp, so one 100 bp window, and fewer than 10 contrary markers are less than one window. So adjacent S. paradoxus windows are merged, no gap is bridged, and every call of one window or more is kept. No other filter.
- Script: `49-rule-a.py`.

Rule (b), cross-strain split:
- Grid: the 13,440 configurations of `17-opt-grid.py` (mode, metric, reference, min-donor, margin, bridge, minimum length) on the untangle -w 100 of the impg align default.
- Objective, fixed before tuning: bp F1 = 2 TP / (2 TP + FN + FP), with TP the S. paradoxus call bp inside the lifted intervals, FN the interval bp without a S. paradoxus call, FP the call bp of any donor outside every interval (interior and contig ends together). Ties: more intervals found, then fewer FP.
- Split 1: tune on AHL#0 and AIE#0, freeze the best configuration, test once on AVB#0 and CPG_1a#0. Split 2: tune on AVB#0 and CPG_1a#0, test once on AHL#0 and AIE#0. The full grids are in `results/published/`.

Alignments: the impg align default (impg 6546e0a, FastGA -H -f2, 1:1) for tuning and as the paper setting, hs11 and wfmash70 under the same frozen rules for comparison, all at untangle -w 100.

Results on the published truth (run 2026-12-12 08:24 to 08:41 MST, after the rules above were committed in 3f85782; `50-published.sh`, `53-ruleb-apply.sh`, `52-published-report.py`; tables in `results/final/`, everything else in `results/published/`):

Lift: all 300 homozygous and all 3 heterozygous intervals lift to one haplotype contig each, so no interval is missed for lack of a lift. Median share of interval bases with an aligned haplotype base is below 1 because S. paradoxus sequence aligns to DBVPG6765 with gaps (`intervals_hom.tsv`, column mapped_frac).

Rule (b) selection (`ruleb_selected.tsv`, full grid with the F1 of every configuration on both pairs: `published/grid_def_w100.f1.tsv.gz`, raw grid `published/grid/def_w100.tsv.gz`):
- Split 1, tuned on AHL+AIE: clade jaccard best jaccard:0.98 0.05 10 kb 0, F1 0.8846 on AHL+AIE (141 of 148 found), then once on AVB+CPG_1a: F1 0.8795, 145 of 152 found.
- Split 2, tuned on AVB+CPG_1a: clade jaccard best identity:0.98 0.05 10 kb 250, F1 0.8851 on AVB+CPG_1a (139 of 152), then once on AHL+AIE: F1 0.8791, 140 of 148.
- Each best configuration is the only one at its F1. "b_heldout" below scores AHL and AIE with the split 2 configuration and AVB and CPG_1a with the split 1 configuration, so every haplotype is scored with a rule tuned on the other two.

Main table (`results/final/supp_dangiolo300_main.tsv`, untangle -w 100, published intervals found of 300, bp recall, call bp outside the intervals interior and within 30 kb of a contig end; totals recomputed from the per-haplotype values):

| alignment | rule | AHL | AIE | AVB | CPG_1a | total | bp recall | false int bp | false end bp |
|---|---|---|---|---|---|---|---|---|---|
| impg align default | (a) a priori | 77 of 77 | 69 of 71 | 78 of 79 | 72 of 73 | 296 of 300 | 0.9545 | 201,944 | 371,798 |
| impg align default | (b) held-out | 74 of 77 | 66 of 71 | 76 of 79 | 69 of 73 | 285 of 300 | 0.9449 | 116,807 | 281,273 |
| hs11 | (a) | 77 | 69 | 78 | 72 | 296 of 300 | 0.9554 | 232,244 | 453,494 |
| hs11 | (b) held-out | 74 | 66 | 76 | 69 | 285 of 300 | 0.9421 | 113,307 | 282,673 |
| wfmash70 | (a) | 77 | 70 | 78 | 72 | 297 of 300 | 0.9609 | 304,090 | 662,000 |
| wfmash70 | (b) held-out | 74 | 66 | 75 | 69 | 284 of 300 | 0.9370 | 107,651 | 415,735 |

For context only, not neutral: the hs11 call rule that we tuned on our strict-marker truth (clade identity k5 identity:0.9 0.2 5 kb 0) finds 298 of 300 with hs11 -w 100 (`published/hs11rule_hs11.hom.score.tsv`).

Missed intervals (`results/final/supp_dangiolo300_missed.tsv`, each with its length, untangle windows, median best S. cerevisiae and S. paradoxus identity, and reason):
- Rule (a), impg align default, 4: AIE DBVPG6765 chrXIV 25,504-30,245 (4,741 bp, tie: median identity 1.000 to a non-Alpechin S. cerevisiae and 1.000 to a S. paradoxus haplotype), AIE chrX 37,249-37,415 (166 bp, S. cerevisiae closer, 0.990 against 0.940), AVB and CPG_1a chrVII 39,787-40,368 (581 bp, S. cerevisiae closer, 1.000 against 0.960).
- Rule (b) held-out, impg align default, 15: the 4 above plus chrXIV 25,504-30,245 in AHL, AVB and CPG_1a (tie), AIE chrXII 249,731-249,867 (136 bp, S. cerevisiae closer), and 7 intervals where S. paradoxus is closer but the tuned rule keeps no call (min-donor 0.98): AHL chrVII 455,688-455,774 (86 bp) and chrXIII 869,440-870,644 (1,204 bp), AIE chrVI 42,698-42,909 (211 bp) and chrXVI 795,073-795,296 (223 bp), AVB chrVII 455,688-455,774 (86 bp), CPG_1a chrXIII 869,440-872,636 (3,196 bp) and chrXII 385,842-386,425 (583 bp).

Limit of the published truth on these assemblies (`results/final/supp_dangiolo300_limit.tsv`, median over the 100 bp windows of the impg align default untangle): 291 of 300 intervals have S. paradoxus-like sequence (S. paradoxus closer), 5 have S. cerevisiae closer (AIE chrX 37,249-37,415 and chrXII 249,731-249,867, AVB and CPG_1a chrVII 39,787-40,368, CPG_1a chrVII 455,688-455,774), and 4 are ties at identity 1.000 (chrXIV 25,504-30,245 in all four haplotypes). Same counts with hs11 and wfmash70. These 9 stay in the truth. Possible causes, not tested: different isolates (D'Angiolo sequenced their isolates with Illumina, ScRAP assembled possibly different ones, CPG against the spore CPG_1a), and S. paradoxus-like sequence shared with a non-Alpechin S. cerevisiae haplotype (identity 1.000 to both).

Heterozygous intervals (`results/final/supp_dangiolo300_heterozygous.tsv`, scored apart): DBVPG6765 chrXIV 736,322-737,789 in AHL and AVB and 736,322-749,217 in CPG. With every alignment and rule, AHL and AVB are not found (S. cerevisiae closer, 1.000 against 0.945 and 0.940) and CPG_1a is found (3,496 bp of S. paradoxus calls), consistent with haploid assemblies that carry one of the two copies.

Note: `lift.log.txt`, `identity.log.txt` and `rulea.log.txt` hold the lines of a first run that stopped at the heterozygous scoring (division by zero in `33-runscore.py` for a haplotype without intervals) and of the complete run.

The strict-marker runs and the D'Angiolo-marker runs are built by us. Their tables are now labelled `supp_built_by_us_*` in `results/final/`.

### Confirmed truth: D'Angiolo intervals confirmed by Peter et al. 2018, plus the AIS S. kudriavzevii introgressions (2026-12-12)

Goal set by the user on 2026-12-12: the truth holds only introgressions already confirmed in other published works, so that we are sure they are in the assemblies.

Part 1: the AIS S. kudriavzevii introgressions confirmed by ScRAP (O'Donnell et al. 2023, text and Fig. 4e) on the same assemblies: chrVI whole and chrVII nearly whole on one homolog, the left end of chrIV on the other (the positive control of the section "Positive controls on known Alpechin introgressions").

Part 2: the D'Angiolo 2020 per-strain homozygous S. paradoxus intervals (MOESM7, the 300 intervals of the section above) that Peter et al. 2018 (Nature, doi 10.1038/s41586-018-0030-5) confirm in the same strain.

Peter et al. 2018 data (read 2026-12-12; Methods "Detection of non-reference material", "Pangenome definition", "Pangenome CNVs", "Inference of pangenome origin", and Data availability):
- Supplementary Table 3 (MOESM3, "Variable ORFs overview"): 2,855 variable pangenome ORFs with "Origin assignment" (Introgression 913) and "Origin (closest hit)"; 885 introgressed ORFs have S. paradoxus as closest hit.
- genesMatrix_PresenceAbsence.tab.gz (Data availability, http://1002genomes.u-strasbg.fr/files/): presence (1) or absence (0) of each of the 7,796 pangenome ORFs in each of the 1,011 isolates, from read mapping (BWA, samtools -q 20 -F 260). Joined to Table S3 by pangenome ORF ID (all 2,855 rows found).
- allORFs_pangenome.fasta.gz (Data availability): the ORF sequences.
- Definition: introgressed ORFs are non-reference ORFs (assembly sequence not aligned to S288C R64-1-1 at more than 95% identity, annotated, collapsed at 95% identity over 75% of the shorter ORF) whose BLASTN best hits trace them to another species.
- Strain names: Table S1 standardized names AHL (CBS3081), AIE (CBS2910), AVB (CECT10266), CPG (1560), all "2. Alpechin".
- Introgressed S. paradoxus ORFs present: AHL 279, AIE 256, AVB 249, CPG 241 (11 of the 885 are NA in each strain).

Confirmation rule (one rule, no threshold of ours), committed before any scoring:
- A D'Angiolo homozygous S. paradoxus interval of strain X is confirmed when at least one ORF that Peter lists as introgressed from S. paradoxus (Table S3) and present in X (matrix value 1) lies fully inside the interval.
- ORF position: the primary alignment of Peter's ORF sequence (allORFs_pangenome.fasta) to DBVPG6765#0 by minimap2 -cx asm20 (the coordinates of the D'Angiolo intervals). We use the sequence and not the S288C ortholog name because 241 of the 885 ORFs have no S288C ortholog name in Table S3.
- For information only, we also count the intervals that such an ORF overlaps by at least 1 bp; scoring uses full containment.
- The confirmed intervals keep their D'Angiolo coordinates and their lift to the haplotypes (section above); nothing else changes.

Scoring on the confirmed set: impg untangle -w 100 of the impg align default, rule (a) and the frozen rule (b) configurations of the section above (not re-tuned), next to hs11 and wfmash70.

Independence (checked 2026-12-12, before scoring): D'Angiolo et al. 2020 write "Genome sequences of the Alpechins used in this study were previously reported" (their reference 5, Peter et al. 2018), and their Data availability gives "Re-analysed sequencing data are available as part of the project ERP014555", which is Peter's project. Their new BioProject PRJNA594913 (72 runs, ENA) holds only living ancestor derivatives and AQA spore pools, no AHL, AIE, AVB or CPG. In ERP014555 the four strains have one Illumina HiSeq 2000 run each: AHL (CBS3081) ERR1309499, AIE (CBS2910) ERR1308671, AVB (CECT10266) ERR1308690, CPG (1560) ERR1309075 (`results/confirmed/peter2018_runs_4strains.tsv`). D'Angiolo's supplementary tables at hand do not list per-strain run accessions, so we infer from their text and their new BioProject that they used these same runs. Therefore Peter's ORFs confirm the D'Angiolo intervals with a different method (non-reference ORF annotation of short-read assemblies and BLAST origin, against marker runs from reads mapped to DBVPG6765) on the same reads, not with independent data. Neither confirms that the ScRAP assemblies (possibly different isolates, CPG_1a a spore of CPG) carry the introgression.

ORF placement (`54-peter-confirm.py`, minimap2 2.28-r1209 -cx asm20, `results/confirmed/`):
- 728 of the 885 introgressed S. paradoxus ORFs have a primary alignment to DBVPG6765#0, 157 have none (they cannot confirm any interval). 25 have a secondary or supplementary alignment.
- Primary mapq: median 60, 5th percentile 47, 685 at 60, 16 below 5, 10 at 0. Identity (matches over block length): median 0.902, 5th percentile 0.854, range 0.683 to 1.000. Query coverage: median 0.996, 5th percentile 0.812.
- Chromosome of the primary alignment against the S288C ortholog's (from the systematic name): same 571, different 12, no systematic name 145.
- No threshold is applied to these values (the rule has none).

Confirmed intervals (`results/confirmed/confirmed.tsv`):

| strain | confirmed | confirmed bp | unconfirmed | unconfirmed bp | no placed ORF overlaps | overlapped, no ORF fully inside | shorter than the shortest ORF (87 bp) |
|---|---|---|---|---|---|---|---|
| AHL | 49 of 77 | 485,363 of 542,653 | 28 | 57,290 | 13 | 14 | 1 |
| AIE | 41 of 71 | 432,134 of 486,029 | 30 | 53,895 | 18 | 12 | 0 |
| AVB | 42 of 79 | 401,355 of 490,951 | 37 | 89,596 | 18 | 18 | 1 |
| CPG | 41 of 73 | 389,816 of 463,480 | 32 | 73,664 | 16 | 15 | 1 |
| total | 173 of 300 | 1,708,668 of 1,983,113 | 127 | 274,445 | 65 | 59 | 3 |

Part 1, AIS, set before scoring (2026-12-12):
- Regions from ScRAP Fig. 4e and text: AIS#2 (ScRAP HP2, section "Which AIS haplotype is HP2") chrVI whole and chrVII from the chrVII breakpoint to the end; AIS#1 chrIV from the start to the chrIV breakpoint. Fig. 4e gives each breakpoint only as a window in S288C coordinates, chrIV 42,483-47,987 and chrVII 22,320-27,840, without saying which S288C assembly.
- Lift: minimap2 -cx asm20 of R64 (SGD) and of S288C#0 (Yue 2017) chrIV and chrVII to AIS#1 chrIV and AIS#2 chrVII; each window end goes through the primary record that covers it. A window end that falls in a gap between records goes outward (window start to the last aligned base before it, window end to the first aligned base after it), so the zone only widens; this case was found when the lift first ran and fixed before any AIS scoring (`56-ais-truth.py`, `results/confirmed/ais/ais_truth.log.txt`). The breakpoint zone is the union of the two lifted windows. The truth region stops at the zone (chrIV: start to the zone start; chrVII: zone end to the contig end); the zone counts neither as truth nor as false call. This replaces `ais_expected.tsv`, whose ends came through a FastGA PAF.
- Not in the truth: the S. kudriavzevii pieces that Fig. 4e draws inside the chrXII rDNA box (no coordinates) and the thin stripe near the chrVI left end.
- Alignment: the ais panel (`opt/panels/ais`, 23 haplotypes: 9 S. cerevisiae, 11 S. paradoxus, 3 S. kudriavzevii) with the impg align default, hs11 and wfmash70, untangle -w 100 -n 0 of AIS#1 and AIS#2 with impg d98a430, as for the Alpechin queries.
- Rule (a) for AIS: the same rule applied to each donor species independently (S. paradoxus windows: best S. paradoxus identity above the best out-of-clade S. cerevisiae identity; S. kudriavzevii windows: the same with S. kudriavzevii); the out-of-clade S. cerevisiae haplotypes are those whose clade in `clades.tsv` differs from AIS's ("02. Wine European 2"). Rule (b): the two frozen configurations of the Alpechin split, not re-tuned.
- Scores per region (`58-ais-score.py`): found (a S. kudriavzevii call overlaps it), bp recall (S. kudriavzevii call bp inside it over its bp), and false bp: call bp of any donor on AIS#1 and AIS#2 that is neither S. kudriavzevii inside a truth region nor inside a breakpoint zone (so an S. paradoxus call inside a truth region is false), interior and within 30 kb of a contig end.

Scoring of Part 2: the 173 confirmed intervals scored with `33-runscore.py` on the kept segments of rule (a) and of the frozen rule (b) configurations already made for the 300 (`results/published/`), and `52-published-report.py` for missed intervals and identity classes; false bp are call bp outside the 173 confirmed intervals, so calls on the 127 unconfirmed intervals count as false.

Main truth for the paper (user decision 2026-12-12, truth A): AIS (ScRAP, positive control) plus the 173 D'Angiolo intervals confirmed by Peter et al. 2018. The 300 D'Angiolo intervals are supplementary (`results/final/supp_dangiolo300_*.tsv`), and the truths we built (strict markers, D'Angiolo markers) stay supplementary (`results/final/supp_built_by_us_*.tsv`).

Limits to state in the caption:
- Same reads: Peter's ORFs confirm the D'Angiolo intervals with a different method on the same Illumina runs (ERP014555), not with independent data, and neither study looked at the ScRAP assemblies.
- Short-interval bias of full containment: a confirming ORF must lie fully inside the interval, so short intervals are rarely confirmed. Confirmed by length: under 1 kb 0 of 45, 1-2 kb 7 of 41, 2-5 kb 43 of 86, 5-10 kb 55 of 56, 10 kb and over 68 of 72. Median length 6,879 bp confirmed against 1,520 bp unconfirmed (shortest confirmed 1,492 bp). The confirmed set therefore tests the long introgressions, not the short ones.
- On the 300 published intervals the same calls find 296 of 300 (rule a) and 285 of 300 (rule b held-out) with the default; the misses are short intervals (`results/final/supp_dangiolo300_missed.tsv`).

Results (run 2026-12-12 08:56 to 09:12 MST, after the rules were committed in abba59a, 321fb0c and 8f35c55; `57-confirmed.sh`, `55-ais-align.sh`, `59-ais-score.sh`, `60-confirmed-final.py`; table `results/final/supp_rules_ab_confirmed.tsv`, supplementary since rule (c) was chosen, inputs in `results/confirmed/`). False bp: call bp outside the truth, interior / within 30 kb of a contig end.

| truth | alignment | rule | found | bp recall | false interior bp | false end bp |
|---|---|---|---|---|---|---|
| AIS (3 regions, 1,407,487 bp) | default | a | 3 of 3 | 0.9599 | 990,623 | 62,938 |
| AIS | default | b split1 | 3 of 3 | 0.9609 | 136,700 | 10,919 |
| AIS | default | b split2 | 3 of 3 | 0.9636 | 142,000 | 18,900 |
| AIS | hs11 | a | 3 of 3 | 0.9600 | 902,523 | 81,147 |
| AIS | hs11 | b split1 | 3 of 3 | 0.9612 | 71,800 | 9,915 |
| AIS | hs11 | b split2 | 3 of 3 | 0.9639 | 72,000 | 20,800 |
| confirmed D'Angiolo (173 intervals, 1,691,094 bp in the haplotypes) | default | a | 173 of 173 | 0.9647 | 389,889 | 411,288 |
| confirmed D'Angiolo | default | b held-out | 173 of 173 | 0.9741 | 271,143 | 319,908 |
| confirmed D'Angiolo | hs11 | a | 173 of 173 | 0.9659 | 420,089 | 492,984 |
| confirmed D'Angiolo | hs11 | b held-out | 173 of 173 | 0.9709 | 267,643 | 321,308 |
| confirmed D'Angiolo | wfmash70 | a | 173 of 173 | 0.9720 | 491,876 | 702,035 |
| confirmed D'Angiolo | wfmash70 | b held-out | 173 of 173 | 0.9656 | 261,206 | 454,314 |

- Per strain and per region rows are in `results/final/supp_rules_ab_confirmed.tsv`. wfmash70 on AIS finished at 15:44 MST (align 6 h 36 min 19 s, 19.66 GB, 15,680 PAF records): rule (a) 3 of 3, recall 0.9668, false 1,078,476 / 180,568; rule (b) split1 3 of 3, 0.9692, 230,600 / 62,322; split2 3 of 3, 0.9669, 238,800 / 67,904.
- On the confirmed set, the false bp include calls on the 127 unconfirmed D'Angiolo intervals.
- Rule (a) on AIS: 829,911 of the 990,623 false interior bp (default) are S. paradoxus calls inside the S. kudriavzevii regions or breakpoint zones (hs11: 831,700 bp). Rule (a) compares each donor only with S. cerevisiae, and inside S. kudriavzevii sequence S. paradoxus is also closer than S. cerevisiae, so the same windows are called both. We keep the frozen rule and report this. The frozen rule (b) configurations take the rank-1 donor and call 2,611 bp of S. paradoxus there (default, split1).
- AIS alignment, ais panel (23 haplotypes), lambda01 at load about 500 on 256 cores: default 5 min 21.26 s, 4.58 GB, 352,611 PAF records; hs11 8 min 22.80 s, 7.23 GB, 380,415 PAF records.

### Rule (c), nearest species, and the rule ladder (set by the user on 2026-12-12, committed before scoring)

Goal: the simplest rule that still finds all of truth A (173 confirmed D'Angiolo intervals and 3 AIS regions).

Rule (c): each 100 bp untangle window gets the species of its single most similar haplotype, excluding the query strain's own clade (the other three Alpechin haplotypes for AHL, AIE, AVB and CPG_1a; the other AIS haplotype for AIS). Adjacent windows with the same species merge. No threshold, no minimum length, no bridging, no margin. Each window gets one label, so rule (a)'s double calls cannot happen.
- "Most similar" is untangle's own ranking: the rank-1 row (score, BEDPE column 7, the Jaccard-based score impg untangle ranks by) among the allowed targets; impg's rank-1 row is used when allowed, otherwise the highest printed score, ties by target name (as in `17-opt-grid.py`).
- Rule (c) is the configuration `clade,jaccard,best,none,0.0,0,0` of `17-opt-grid.py --dump` (mode clade, metric Jaccard, S. cerevisiae reference best, no minimum donor score, margin 0, bridge 0, minimum length 0). With margin 0 a window is a donor exactly when its rank-1 target is not S. cerevisiae, and S. cerevisiae otherwise, so no window is ambiguous; bridge 0 merges only windows that touch. We added `--margins` to `17-opt-grid.py` for margin 0 (the default grid is unchanged).

Ladder: rule (b) is rule (c) plus four parts, frozen in the Alpechin split before truth A existed: split1 = minimum donor Jaccard 0.98, margin 0.05, bridge 10 kb, minimum length 0; split2 = minimum donor identity 0.98, margin 0.05, bridge 10 kb, minimum length 250. We score rule (c), rule (c) plus each part alone (minimum Jaccard 0.98, minimum identity 0.98, margin 0.05, bridge 10 kb, minimum length 250), and the two rule (b) configurations, with the default, hs11 and wfmash70 alignments, on truth A (confirmed set with `33-runscore.py`, AIS with `58-ais-score.py`) and on the 300 D'Angiolo intervals. Nothing is tuned on truth A: the part values are those of rule (b). The recommendation is the configuration with the fewest parts that finds 173 of 173 and 3 of 3 with every alignment; among those with the same number of parts, the fewer false bp on truth A.

Ladder results (run 2026-12-12 09:19 to 09:22 MST, after the plan was committed in ae7b234; `62-ladder.sh`, `ladder_configs.tsv`, `results/ladder/`, summary `results/ladder/ladder_summary.tsv`). Each configuration is applied to all four Alpechin haplotypes (no held-out split), so the rule (b) rows here differ from the held-out rows of the main table. The rule (b) kept segments of this run are byte-identical to the earlier dumps (10 of 10 compared), so `--margins` changed nothing else. Found / bp recall / false bp interior and within 30 kb of a contig end; impg align default:

| configuration | parts | 173 confirmed | 300 D'Angiolo | AIS |
|---|---|---|---|---|
| c | 0 | 173, 0.9721, 495,004 / 471,415 | 298, 0.9678, 302,335 / 423,164 | 3, 0.9628, 168,500 / 40,298 |
| c + minimum Jaccard 0.98 | 1 | 173, 0.9094, 382,427 / 286,094 | 289, 0.8835, 234,014 / 251,688 | 3, 0.9210, 97,400 / 6,019 |
| c + minimum identity 0.98 | 1 | 173, 0.9352, 395,045 / 305,677 | 292, 0.9095, 241,527 / 269,280 | 3, 0.9434, 107,000 / 7,919 |
| c + margin 0.05 | 1 | 173, 0.9454, 336,012 / 401,388 | 292, 0.9315, 157,754 / 364,137 | 3, 0.9608, 142,500 / 35,298 |
| c + bridge 10 kb | 1 | 173, 0.9854, 505,904 / 568,615 | 298, 0.9794, 313,235 / 520,164 | 3, 0.9670, 168,500 / 55,998 |
| c + minimum length 250 | 1 | 173, 0.9711, 376,392 / 444,763 | 290, 0.9644, 186,167 / 398,912 | 3, 0.9626, 141,800 / 35,487 |
| b split1 | 3 | 173, 0.9731, 268,549 / 298,616 | 286, 0.9422, 116,653 / 261,087 | 3, 0.9609, 136,700 / 10,919 |
| b split2 | 4 | 173, 0.9772, 288,472 / 327,808 | 279, 0.9547, 121,020 / 288,382 | 3, 0.9636, 142,000 / 18,900 |

- hs11 and wfmash70 rows are in `results/ladder/ladder_summary.tsv`. Every configuration finds 173 of 173 with all three alignments and 3 of 3 AIS regions with all three alignments (wfmash70 AIS scored by `63-chain-ladder-wfmash.sh` at 15:44 MST: 3 of 3 for every configuration).
- Rule (c), hs11: 173, 0.9735, 530,504 / 545,811; 298 of 300; AIS 3, 0.9632, 76,200 / 58,190. Rule (c), wfmash70: 173, 0.9763, 633,153 / 792,146; 298 of 300.
- Rule (c) misses 2 of 300 with every alignment: the same 581 bp interval, DBVPG6765 chrVII 39,787-40,368, in AVB and CPG_1a, where the assemblies are S. cerevisiae-closer (median identity 1.0000 to S. cerevisiae against 0.9600 to S. paradoxus, `results/final/supp_dangiolo300_missed.tsv`). It is not in the confirmed set.
- Rule (c) on AIS has 168,500 false interior bp (default) against 990,623 for rule (a): one label per window removes the double calls.
- What each part of rule (b) does, relative to rule (c), default: every part keeps 173 of 173 and 3 of 3. Minimum Jaccard or identity 0.98 lowers false bp most (confirmed interior 495,004 to 382,427 and 395,045) but lowers recall (0.9721 to 0.9094 and 0.9352) and loses 300-set intervals (298 to 289 and 292). Margin 0.05 lowers confirmed interior false bp to 336,012, recall 0.9454, 292 of 300. Bridge 10 kb raises recall to 0.9854 and raises false bp (505,904 / 568,615). Minimum length 250 lowers confirmed interior false bp to 376,392 at recall 0.9711, 290 of 300. Rule (b) with all its parts has the fewest false bp (268,549 / 298,616 confirmed) and the lowest 300-set count (286 and 279).
- Smallest rule that finds 173 of 173 and 3 of 3: rule (c), with no parts.

### yeast12 PAFs on the AIS part of truth A (request of the sweepga chain-filter agent, 2026-12-12 09:53 MST)

`66-ais-paf.sh PAF LABEL`: impg index and untangle -w 100 -n 0 (impg d98a430) of AIS#1 and AIS#2 on one yeast12 PAF, rule (c), `58-ais-score.py`. The AIS contigs of y12.fa are sequence-identical to those of the ais panel. Rule (c) on yeast12 also excludes AIC#0, which `clades.tsv` puts in the AIS clade. The 173 Alpechin intervals cannot be scored (no Alpechin haplotype in yeast12). Scores in `results/y12paf/`.

| PAF | records | found | bp recall | false interior bp | false end bp |
|---|---|---|---|---|---|
| today, impg default 1:1 (`hapseeds/chain11/today.paf`) | 110,904 | 3 of 3 | 0.9631 | 97,562 | 27,276 |
| 1:1 on chains (`hapseeds/chain11/chain.paf`) | 114,768 | 3 of 3 | 0.9711 | 126,262 | 65,026 |
| many:many with haplotype seeds (`hapseeds/mal1/mm/alignments.paf`) | 132,559 | 3 of 3 | 0.9751 | 190,562 | 73,054 |

### Filter comparison on the main panels with rule (c) (request of the sweepga chain-filter agent, 2026-12-12 09:57 to 10:06 MST)

`67-filters.sh ctl|ais`: one unfiltered FastGA -H -f2 alignment per panel (impg 6546e0a `--no-filter --sparsify none`; ctl 595,605 records, ais 701,694), filtered by sweepga 59ecb30 `--num-mappings 1:1` (today), sweepga target-fix `--num-mappings 1:1` (1:1 on chains) and sweepga 59ecb30 `--num-mappings many:many`. Today's output equals the impg align default PAF in the first 12 columns on both panels (md5 of the sorted columns identical, 300,573 and 352,611 records), so the default rows are the default runs above. Then index and untangle -w 100 -n 0 (impg d98a430), rule (c) and the same scorers (`62-ladder.sh`; scores in `results/filters/` and `results/ladder/`).

| filter | records ctl / ais | 173 confirmed: found, recall, false interior / end bp | 300 D'Angiolo: found, recall, false interior / end bp | AIS: found, recall, false interior / end bp |
|---|---|---|---|---|
| today 1:1 (default) | 300,573 / 352,611 | 173, 0.9721, 495,004 / 471,415 | 298, 0.9678, 302,335 / 423,164 | 3, 0.9628, 168,500 / 40,298 |
| 1:1 on chains | 311,149 / 365,075 | 173, 0.9721, 539,251 / 556,969 | 298, 0.9678, 346,582 / 508,718 | 3, 0.9714, 241,000 / 67,500 |
| many:many | 369,821 / 435,243 | 173, 0.9736, 508,504 / 713,113 | 298, 0.9690, 315,835 / 664,862 | 3, 0.9748, 208,200 / 77,097 |

- On the 173, today and chain have the same S. paradoxus bp inside the intervals (1,643,961 bp; many:many 1,646,461), while chain adds 134,553 bp of S. paradoxus calls elsewhere (2,726,681 against 2,592,128 bp).
- AIS false bp, yeast12 against the ais panel (default, rule (c)): 97,562 / 27,276 against 168,500 / 40,298. The difference is in S. paradoxus calls, 44,738 bp on yeast12 against 134,398 bp on the ais panel (S. kudriavzevii false calls 80,100 against 74,400 bp). The ais panel has 11 S. paradoxus haplotypes, yeast12 has 2; the largest block is 56,000 bp of S. paradoxus calls on AIS#1 chrXII in the ais panel. We did not separate the panel from the alignment run.

Two more filters (`68-filters-ban.sh`, 2026-12-12 10:07 to 10:15 MST, same unfiltered alignments, `--num-mappings 1:1 -t 16`): ban (sweepga e8d374c, today's 1:1, chained neighbours may overlap by at most 40 bp) and chainban (sweepga 76cf892, 1:1 on chains with the same ban). Rule (c). ASP3: call bp on AIS#1 chrXII:441,364-723,067 (all false; S. paradoxus / S. kudriavzevii).

| filter | records ctl / ais | 173: found, recall, false interior / end bp | AIS: found, recall, false interior / end bp | ASP3 call bp (Sp / Sk) |
|---|---|---|---|---|
| today 1:1 | 300,573 / 352,611 | 173, 0.9721, 495,004 / 471,415 | 3, 0.9628, 168,500 / 40,298 | 54,600 (49,300 / 5,300) |
| ban | 296,417 / 347,994 | 173, 0.9721, 503,004 / 454,515 | 3, 0.9628, 169,100 / 43,598 | 54,600 (49,300 / 5,300) |
| 1:1 on chains | 311,149 / 365,075 | 173, 0.9721, 539,251 / 556,969 | 3, 0.9714, 241,000 / 67,500 | 74,000 (66,200 / 7,800) |
| chainban | 301,603 / 354,315 | 173, 0.9721, 518,551 / 596,267 | 3, 0.9641, 199,900 / 82,750 | 72,300 (66,000 / 6,300) |
| many:many | 369,821 / 435,243 | 173, 0.9736, 508,504 / 713,113 | 3, 0.9748, 208,200 / 77,097 | 60,300 (1,500 / 58,800) |

### Final main table, rule (c), all three alignments (2026-12-12 15:48 MST)

`results/final/main_confirmed.tsv` (`64-final-rulec.py results/ladder results/final/main_confirmed.tsv def hs11 wfmash70`). Found, bp recall, false bp interior / within 30 kb of a contig end.

| alignment | 173 confirmed D'Angiolo | AIS (3 regions) |
|---|---|---|
| default | 173 of 173, 0.9721, 495,004 / 471,415 | 3 of 3, 0.9628, 168,500 / 40,298 |
| hs11 | 173 of 173, 0.9735, 530,504 / 545,811 | 3 of 3, 0.9632, 76,200 / 58,190 |
| wfmash70 | 173 of 173, 0.9763, 633,153 / 792,146 | 3 of 3, 0.9656, 212,100 / 139,985 |
