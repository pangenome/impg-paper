# indel-concordance

Why do impg and PGGB disagree on indels on yeast12nd chrV?
On 2026-12-12 `vcf_compare.tsv` (lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/analysis/yeast12nd/graph/chrV/) shared 546 indels between 10,313 impg indel records and 3,436 PGGB indel records, while SNVs shared 45,505 of 59,214 and 63,445.
We test whether the gap comes from how the variants are written, from the impg graph, or from `impg gfa2vcf` (povu).

## Inputs

impg graph and VCF: impg 14b4840 `impg graph` (FastGA, transitive closure, impg smoothing, gfaffix), then `impg gfa2vcf -r S288C#0#chrV` (povu bf2630b, native Rust writer `povu-rs/src/native_gfa.rs`).
PGGB graph and VCF: PGGB 0.7.2 `-n 12 -p 75`, `vg deconstruct -P S288C -H # -e -a` (all nesting levels, LV and PS tags, no vcfbub and no vcfwave).
Both VCFs are on the path S288C#0#chrV (583,092 bp), and both have every REF equal to the reference (`bcftools norm -c w`).
`yeast235/06-graph.sh` made `vcf_compare.tsv` with `bcftools norm -m -any` only (no `-f`, so no trimming and no left-alignment) and `yeast235/vcf_compare.py`, whose "indel" is any record with a 1-bp REF or ALT.

## Scripts (run on octopus02, scratch /scratch/guarracino/tmp/impg-paper/indels/)

`00-fetch.sh` copies the inputs from lambda01.
`01-normalize.sh` writes three levels: split (as 06-graph.sh), trim (`bcftools norm -f ref -m -any`, trims and left-aligns), strict (`vcfwave`, then `bcftools norm -f ref -m -any`, PGGB top-level records LV=0 only).
`compare.py` compares sites by (POS, REF, ALT) and types a record as indel only in the anchored form (shared first base, one side 1 bp).
`02-truth.sh` aligns every haplotype's chrV contigs to S288C chrV with minimap2 `-x asm20` (used by neither graph pipeline) and writes SNVs and indels with `cs2vcf.py`, inside the reference intervals covered by exactly one alignment.
`03-hapeval.sh` splits each VCF into 11 haploid VCFs (`hapvcf.py`), computes where each graph aligns each haplotype to S288C (`gfacov.py`), and runs `rtg vcfeval --squash-ploidy` per haplotype: pi (PGGB baseline, impg calls), ti and tp (minimap2 baseline, impg or PGGB calls, inside the intervals all three cover), tif and tpf (inside the intervals the tool and minimap2 cover).
`04-classify.sh` classifies every indel found by one tool only (`classify.py`), prints random examples (`examples.py`, seed 20261212), checks that every impg allele spells its AT walk (`atcheck.py`) and counts the povu behaviours below (`overlaps.py`, `bugimpact.py`).
`05-povu-repro.sh` reproduces two povu behaviours on 3-path graphs.

## Results

Site-level comparison, impg records, PGGB records, shared (results/cmp.*.tsv):

| level | SNV impg | SNV PGGB | SNV shared | indel impg | indel PGGB | indel shared |
|---|---|---|---|---|---|---|
| 06-graph.sh (vcf_compare.py typing) | 59,214 | 63,445 | 45,505 | 10,313 | 3,436 | 546 |
| split, anchored-indel typing | 59,214 | 63,445 | 45,505 | 7,388 | 3,436 | 546 |
| trim (left-aligned, trimmed) | 59,744 | 71,982 | 51,837 | 14,967 | 4,448 | 2,376 |
| strict (vcfwave, PGGB LV=0) | 61,954 | 54,764 | 42,349 | 15,493 | 3,809 | 1,221 |

2,925 of the 10,313 impg "indels" of vcf_compare.py are unanchored complex records such as T>CA, which povu writes when a bubble's REF and ALT walks both hold nodes.
Trimming and left-alignment raise shared indels from 546 to 2,376, but impg still has 14,967 indel records against 4,448.

Haplotype-aware comparison summed over 11 haplotypes (results/eval.summary.tsv):

| comparison | type | call TP | FP | precision | baseline TP | FN | recall |
|---|---|---|---|---|---|---|---|
| impg vs PGGB | SNV | 112,243 | 35,526 | 0.7596 | 112,016 | 34,635 | 0.7638 |
| impg vs PGGB | indel | 13,539 | 16,983 | 0.4436 | 4,006 | 3,200 | 0.5559 |
| impg vs minimap2 | SNV | 123,296 | 7,973 | 0.9393 | 158,061 | 52,976 | 0.7490 |
| PGGB vs minimap2 | SNV | 124,999 | 105 | 0.9992 | 180,433 | 30,604 | 0.8550 |
| impg vs minimap2 | indel | 18,245 | 4,647 | 0.7970 | 5,451 | 2,679 | 0.6705 |
| PGGB vs minimap2 | indel | 5,185 | 264 | 0.9516 | 6,193 | 1,937 | 0.7617 |

impg writes 18,245 indel records that vcfeval matches to 5,451 minimap2 indels, 3.3 records per indel, while PGGB writes 5,185 for 6,193.
The impg graph aligns more of every haplotype to S288C (results/impg.cov.tsv, results/pggb.cov.tsv), for example CR85 435,890 bp in impg and 375,235 bp in PGGB, CBS432 547,127 bp and 502,182 bp.

Classes of the 14,272 impg-only and 2,588 PGGB-only indels (strict level, results/impg_only.counts.tsv, results/pggb_only.counts.tsv):

| class | impg-only | PGGB-only |
|---|---|---|
| representation: vcfeval finds the same haplotype sequence in the other VCF | 4,729 | 666 |
| representation: the other tool has the same indel within 10 bp | 59 | 66 |
| real (minimap2 has it): the other tool aligns the haplotype here and misses it | 63 | 254 |
| real: the other tool writes this region as one allele longer than 50 bp | 1,032 | 4 |
| real: the other graph does not align the haplotype here | 105 | 2 |
| not in minimap2, with an opposite indel within 10 bp in the same tool (gap pair) | 3,380 | 609 |
| not in minimap2, other | 759 | 345 |
| no unique minimap2 alignment here, other graph aligns the haplotype | 1,829 | 516 |
| no unique minimap2 alignment here, other graph does not align the haplotype | 2,253 | 126 |
| no haplotype VCF carries it (CIH phase conflicts, vcfwave genotypes) | 63 | 0 |

2,579 of the 3,380 impg gap pairs give the same haplotype sequence as minimap2 (vcfeval TP in tif): the impg graph aligns a cluster of mismatches as an insertion plus a deletion, mostly in S. paradoxus (CBS432 and YPS138).

## Two povu behaviours (povu bf2630b, povu-rs/src/native_gfa.rs)

Only innermost sites are written: `flubble_calls` loops over `leaf_site_keys` (lines 528 and 547), and a haplotype that goes around a site through a larger bubble gets '.' (line 571).
In results/povu-repro.txt (nested.gfa) haplotype B deletes CGT around haplotype A's SNV, and povu writes only the SNV record with B as '.', so B's deletion is lost.
`leaf_site_keys` (lines 1107 to 1116) treats a site as a leaf when no other site lies strictly inside it, so two sites that share a boundary node are both leaves.
In results/povu-repro.txt (shared.gfa) haplotype A inserts T after node 1 and haplotype B deletes C, povu writes sites >1>2 and >1>3, and A carries its 1-bp insertion in both records.
In the chrV VCF 16,737 of 205,996 haplotype ALT records of impg overlap another ALT record of the same haplotype (results/impg.raw.overlaps.tsv), and 0 of 151,479 in PGGB LV=0.
These overlaps touch 1,073 of 14,272 impg-only indels, and the missing genotypes touch 79 of 2,588 PGGB-only indels (results/bugimpact.txt).
povu also writes one GT phase per path in GFA order (CIH has 11 phases, AIS lists AIS#2 first), and 2 records have an ALT equal to REF (two walks with one sequence).
Every impg allele spells its AT walk (results/atcheck.txt), so povu writes the sequences of the graph correctly.

## Limits

minimap2 asm20 aligns only 217,452 to 226,300 bp of the S. kudriavzevii and CR85 haplotypes, so 4,082 impg-only indels have no independent check.
"Aligns the haplotype here" uses shared nodes with gaps up to 1 kb merged, so it overstates coverage in fragmented regions.
vcfeval skips alleles longer than 1,000 bp (117 to 134 PGGB records per divergent haplotype).

## Long alleles in the strict comparison: rule fixed before running (2026-12-12, 20:08 MST)

vcfwave (default WFA penalties 0,19,39,3,81,1) turns long divergent alleles into one long deletion plus one insertion, so SNVs and short indels inside them are lost to the comparison.
We test four vcfwave settings on chrV, each applied in the same way to impg (povu b9ac5d6, plain LV=0) and PGGB (LV=0): today's default, `-L 1000`, `-L 10000`, and `-p 0,19,39,3,39,3` (the first gap piece only, without the cheap second gap extension).
Rule: we choose the setting that gives PGGB the highest recall against minimap2, SNV calls plus indel calls together (base TP / (base TP + FN) over both types), and then apply that setting to impg.
We report precision and recall against minimap2 for both tools per setting, and impg against PGGB.
The setting is chosen on PGGB only, so the impg numbers do not influence it.

## Long alleles: results (2026-12-12, 22:02 MST, octopus02, wave/ in scratch)

impg is povu-test/chrV.t6.vcf (povu 330ac3b, whose tree equals the merge commit b9ac5d6), plain LV=0, 29,374 records. PGGB is LV=0. The minimap2 calls are the same in all four runs (identical records for all 11 haplotypes).
Each cell gives precision / recall summed over 11 haplotypes (results/vcfwave-settings/*.strict.tsv). tp is PGGB vs minimap2, ti is impg vs minimap2, pi is impg vs PGGB.

| vcfwave setting | PGGB recall, SNV + indel (rule) | tp SNV | tp indel | ti SNV | ti indel | pi SNV | pi indel |
|---|---|---|---|---|---|---|---|
| `default` | 0.8515 | 0.9992 / 0.8550 | 0.9516 / 0.7617 | 0.9929 / 0.7453 | 0.9176 / 0.7159 | 0.9389 / 0.8086 | 0.7161 / 0.7222 |
| `-L 1000` | 0.7664 | 0.9991 / 0.7723 | 0.9453 / 0.6135 | 0.9915 / 0.6297 | 0.9116 / 0.5681 | 0.9072 / 0.7409 | 0.6795 / 0.6450 |
| `-L 10000` | 0.8097 | 0.9991 / 0.8139 | 0.9472 / 0.7017 | 0.9920 / 0.6641 | 0.9136 / 0.6177 | 0.9345 / 0.7598 | 0.7059 / 0.6765 |
| `-p 0,19,39,3,39,3` | 0.9892 | 0.9985 / 0.9898 | 0.9766 / 0.9738 | 0.9950 / 0.9789 | 0.9508 / 0.9483 | 0.9840 / 0.9763 | 0.8656 / 0.9261 |

By the rule, the setting is `-p 0,19,39,3,39,3`: PGGB recall 0.9892, against 0.8515 for the default.
With it, impg recall against minimap2 is 0.9789 for SNVs (0.7453 with the default) and 0.9483 for indels (0.7159).
The minimap2 baseline holds 219,167 SNVs and indels in every run, so the gain comes from the calls: vcfwave now writes 195,213 impg records and 166,724 PGGB records, against 68,727 and 72,041.
`-L` lowers recall because vcfwave leaves every record longer than the limit as it is, so the SNVs inside long alleles stay hidden.
Cost of the chosen setting (four runs shared octopus02): vcfwave on impg took 98 min (30 min with the default), peak memory 43 GB, and wrote 8.8 GB (1.5 GB with the default). On PGGB it took 14 min (10 min).
For comparison, the outermost-call-per-phase VCF of 330ac3b with the default setting (results/povu-laminar-outer/strict.tsv) gives ti SNV 0.9925 / 0.7556 and indel 0.8666 / 0.7422, so the plain LV=0 VCF with the one-piece setting reaches higher recall without masking.
The PGGB-only run (wave/p1piece-pggbonly) gives the same tp rows as the joint run.

Default from 2026-12-12 (user approved, Fig. 3d included): `strict-compare.sh` and `01-normalize.sh` run vcfwave with `-p 0,19,39,3,39,3` unless `VCFWAVE_OPTS` is set (`VCFWAVE_OPTS=''` gives the vcfwave defaults), and both log the options at the start of each run.
`yeast235/06-graph.sh` part b calls `strict-compare.sh` without `VCFWAVE_OPTS`, so it uses the new default.

## vcfwave memory with `-p 0,19,39,3,39,3` (2026-12-13, octopus02, `10-vcfwave-mem.sh`, `kalt.py`)

The full yeast12nd chrV impg run peaked at 43 GB, and one input record explains it: the LV=0 record at S288C chrV:402,035 (REF 103,231 bp, 9 ALT alleles) alone takes 43.09 GB, 4,376 s, and writes 34,159 records in 6.5 GB (results/vcfwave-mem/single-records.tsv).
The record at 135,728 (longest allele 47,198 bp) alone takes 11.56 GB and 696 s, the same peak as the 120-240 kb slice that holds it (results/vcfwave-mem/slices.tsv).
vcfwave runs one record at a time: with `-t 1`, `-t 8` and `-t 24` the 0-120 kb slice takes 107 s each and the 120-240 kb slice 716, 702 and 712 s, with the same peak memory.
Memory grows with the number of ALT alleles of a record: keeping 1, 3, 6 and 9 ALTs of the 135,728 record gives 2.21, 2.37, 4.82 and 11.56 GB, and 311 MB, 333 MB, 710 MB and 1,656 MB of output.
Across these runs the peak memory is 5.4 to 7.3 times the output size of the largest record, because vcfwave copies the record's INFO (the AT field of this record is 815 kB) into every record it writes.
Removing INFO is not a fix: without INFO the 135,728 record takes 5.71 GB and vcfwave writes 8,829 haplotype ALT calls instead of 20,357.

Risk for `yeast235/06-graph.sh` part b: it compares chrV only, impg graph vs PGGB on the chrV contigs of every haplotype of the subset, through `strict-compare.sh`.
On `yeast12` this is the setting measured here (largest record 43 GB).
On `scrap135-outgroups` (176 haplotypes) a top-level record can hold up to 175 ALT alleles instead of at most 10, and both the output records per input record and the INFO size grow with the ALT count, so the peak can be far above 43 GB. We have not measured it: the chrV VCF of that set does not exist on octopus02, and lambda01 RAM is not checked here.
