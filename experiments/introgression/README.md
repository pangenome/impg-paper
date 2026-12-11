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
