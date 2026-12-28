# indel-concordance

Why do impg and PGGB disagree on indels on yeast12nd chrV?
On 2026-12-12 `vcf_compare.tsv` (lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/analysis/yeast12nd/graph/chrV/) shared 546 indels between 10,313 impg indel records and 3,436 PGGB indel records, while SNVs shared 45,505 of 59,214 and 63,445.
We test whether the gap comes from how the variants are written, from the impg graph, or from `impg gfa2vcf` (povu).

## Inputs

impg graph and VCF: impg 14b4840 `impg graph` (FastGA, transitive closure, impg smoothing, gfaffix), then `impg gfa2vcf -r S288C#0#chrV` (povu bf2630b, native Rust writer `povu-rs/src/native_gfa.rs`).
PGGB graph and VCF: PGGB 0.7.4 (the program prints v0.7.2) `-n 12 -p 75`, `vg deconstruct -P S288C -H # -e -a` (all nesting levels, LV and PS tags, no vcfbub and no vcfwave).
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

## vcflib b6f022c against b118a9b (2026-12-13, `11-build-vcflib.sh`, `12-vcfwave-run.sh`, results/vcflib-versions/)

Every strict run before 2026-12-13 used the guix vcfwave of vcflib b118a9b (2026-03-20). vcflib b6f022c (2026-11-24) adds fb0c96d (`-t` decomposes records in parallel) and ba9e12e (AT indexed by allele, written as REF and ALT traversal).
`01-normalize.sh` and `strict-compare.sh` now run `$VCFWAVE`, default `/scratch/guarracino/tmp/impg-paper/indels/bin/vcflib-b6f022c/build/vcfwave` (built by `11-build-vcflib.sh` with the same htslib 1.21, tabixpp 1.1.2 and WFA2-lib 2.3.6 as the guix build), and log its path and md5. The same binary sits at that path on octopus02, octopus05, octopus06 and lambda01.
Input: the yeast12nd chrV impg LV=0 VCF (povu 330ac3b = b9ac5d6 tree, 29,374 records), `-p 0,19,39,3,39,3`.

| run | vcflib | threads | wall s | peak GB | records | output GB |
|---|---|---|---|---|---|---|
| full chrV | b118a9b | 1 | 6,175 | 43.1 | 193,833 | 8.8 |
| full chrV | b118a9b | 24 | 6,214 | 43.1 | 193,833 | 8.8 |
| full chrV | b6f022c | 1 | 7,384 | 89.7 | 193,833 | 19.5 |
| full chrV | b6f022c | 24 | 7,243 | 106.0 | 193,833 | 19.5 |
| record at 402,035 (103 kb) | b118a9b | 1 | 5,108 | 43.1 | 34,159 | 6.5 |
| record at 402,035 (103 kb) | b118a9b | 24 | 5,010 | 43.1 | 34,159 | 6.5 |
| record at 402,035 (103 kb) | b6f022c | 1 | 6,105 | 89.7 | 34,159 | 15.1 |
| record at 402,035 (103 kb) | b6f022c | 24 | 6,407 | 89.5 | 34,159 | 15.1 |

Peak GB is the GNU time peak in kB divided by 10^6, output GB is bytes divided by 10^9.
b6f022c at 24 threads writes the same bytes as at 1 thread (md5 c7d3798b1dab), but the full run takes 7,243 s against 7,384 s, because the 103 kb record alone takes 6,105 to 6,407 s and one record runs on one thread.
Without ID and INFO, b118a9b and b6f022c write the same records with the same genotypes (0 differing lines of 193,833 after sorting); only the order inside a position, the `_N` ID suffixes and AT differ. AT now holds two traversals instead of one, so the output grows from 8.8 to 19.5 GB and the peak from 43.1 to 89.7 GB.
After `bcftools norm -c w -f -m -any` and sorting, the strict VCFs are identical (impg 195,213 records, PGGB 166,724, same md5 of POS, REF, ALT and genotypes), and the strict scores are identical to four decimals (results/vcflib-versions/strict.b6f022c.eval.tsv): ti SNV 0.9950 / 0.9789, ti indel 0.9508 / 0.9483, tp SNV 0.9985 / 0.9898, tp indel 0.9766 / 0.9738, pi SNV 0.9840 / 0.9763, pi indel 0.8656 / 0.9261.

## Step 06 on the 176-haplotype set (2026-12-13, `13-y176-chrV.sh`, `14-record-mem.sh`, results/y176/records.tsv)

Input: chrV contigs of `scrap135-outgroups.fa` (sha256 2dd851a6ae7b), 260 contigs of 170 haplotypes, 96,616,436 bp; impg 77172f9 (main b271cb8 with povu b9ac5d6, plus seqwish cce5ba4 of impg#438) on lambda01, 64 threads.
With impg 14b4840 (seqwish before cce5ba4) on octopus02 the graph stopped logging for 21 min in smoothing pass 2 and we stopped it.
With 77172f9 the two-pass graph (the step 06 setting, `--target-poa-length 700,1100`) took 3,981 s and 35.6 GB; pass 2 spent 45 min on one thread before its first log line (unchop and sort, src/smooth.rs:314), so it is slow, not stuck. `impg gfa2vcf` took 91 s and 14.4 GB and wrote 135,788 records.
At LV=0 that VCF holds 2 records: one 5-bp record and one site from position 16 to 583,086 that spans the whole chrV, with 9 ALT alleles, the longest 595,775 bp, and 23.5 MB of INFO. A one-pass graph (`--target-poa-length 700`, 996 s) gives 4 LV=0 records, the largest also chromosome-wide (111 ALT alleles, longest 640,648 bp, 226 MB of INFO).
vcfwave b6f022c with `-t 1`, memory cap 400 to 500 GB, did not finish either chromosome-wide record in 60 min (2.5 and 2.9 GB peak when stopped). On yeast12 the 103 kb record also stays below 1 GB for most of its run and reaches its peak only when it writes its records.
The other LV=0 records finish in under 1 s. The three LV=1 records with the longest alleles of the one-pass VCF: 94,707 bp with 21 ALTs 0.1 s; 50,775 bp with 102 ALTs 46 s and 0.4 GB; 36,934 bp with 89 ALTs not finished in 45 min (20.9 GB when stopped).
Projection, not measured: the whole-chrV record would be decomposed into about as many records as the whole yeast12 chrV (193,833), each carrying two traversals of about 2.35 MB (23.5 MB of AT over 10 alleles), about 0.9 TB of output, and the peak has been 5.4 to 7.3 times the output of the largest record, so several TB, above the 1,007 GB of lambda01; the time is at least the 103 kb record's 6,105 s times the length ratio, about 10 h.
So the LV=0 strict comparison cannot run on the 176-haplotype chrV as it is: the outermost site there is the whole chromosome. We have not looked at which paths make it chromosome-wide.

## y176 chromosome-wide site (2026-12-13, `15-y176-site.sh`, `16-y176-site-subsets.sh`, `site.py`, `subgfa.py`, results/y176/site/)

Question: why does `impg gfa2vcf` (impg 77172f9, povu b9ac5d6) put the whole 176-haplotype chrV into one outermost (LV=0) site, while yeast12nd chrV gets 29,374 LV=0 records?
Example: in the two-pass graph the site `ES=>813308>367182` runs from S288C chrV position 16 to 583,086 (of 583,092), and all 32,214 LV=1 records have it as their parent (`PS=>813308>367182`).
The LV=1 records are normal-size (longest REF 16,719 bp).
`site.py` reads the GFA and writes, per path, its length, first and last node, fraction of steps on S288C nodes, strand along S288C, S288C coordinates reached, and node revisits (paths.tsv), the node sides without links (tips.tsv), and the carriers of the site's alleles (site_alleles.tsv).
`subgfa.py` keeps a subset of paths with the nodes and links they use, and we ran the same `impg gfa2vcf` on each subset (subgraphs.tsv).
The subset of all 260 paths gives the same 135,788 records and 2 LV=0 records as the full graph.
Control: the yeast12nd chrV graph (lambda01:/mnt/nvme3n1/guarracino/impg-paper/yeast235/analysis/yeast12nd/graph/chrV/impg.gfa) with the same impg 77172f9 gives 29,374 LV=0 records, longest REF 103,231 bp, 77,650 records, 5.7 s.

Hypothesis 1, non-collinear paths: rejected.
No path runs on the reverse strand of S288C (0 of 260 in both graphs, same-strand fraction 1.0000 for every path with shared steps).
13 of 260 paths share less than half of their steps with S288C: 4 short contigs with no shared step (CBM#2#chrV_8 2,181 bp, CBM#2#chrV_7, CBM#1#chrV_4, CIH#2#chrV_3) and 9 divergent sequences (FM1318, CR85, CBS7001, IFO1802, H6, ZP591, CL216, CL450, CLL#2#chrV_5, shared fraction 0.38 to 0.48).
Without these 13 paths (all-shared50, 247 paths) the result does not change: 2 LV=0 records, longest 583,071 bp.

Hypothesis 2, fragmented paths and tips: rejected as the cause, they move only the left boundary.
103 of 260 paths do not reach both chrV ends within 5 kb (one-pass 101 of 260), and the graph has 125 node sides without links (one-pass 158), against 13 in yeast12nd.
Povu links every tip to one dummy root (`Tree::from_bd` in lambda01:~/.cargo/git/checkouts/povu-a6f4ee617c7e9052/b9ac5d6/src/povu/graph/spanning_tree.cpp).
With only the 157 complete paths, the outermost level has 2,327 records, and its longest site still spans 521,410 bp (61,677 to 583,086, 10 ALT alleles).
With only the 144 complete paths that share at least 90% of their steps with S288C (S. cerevisiae close to the reference), the longest LV=0 site spans 510,688 bp (61,825 to 572,512, 118 ALT alleles) among 3,568 LV=0 records.
With S288C and the 103 fragmented paths, the longest LV=0 site spans 558,657 bp.

Hypothesis 3, cycles through the reference: confirmed as the graph feature that differs from yeast12nd, but not sufficient alone.
The S288C path visits 16,281 nodes more than once in the two-pass graph (9,378 one-pass, 8,939 yeast12nd), and the most-visited node 388 times (one-pass 398), against 11 in yeast12nd.
15 S288C nodes of 1 bp each are visited at least 50 times (2,475 visits in total), against 0 in yeast12nd.
The top two, nodes 74434 and 326036, are visited 388 and 346 times between S288C positions 62,366 and 566,189, with 150 and 124 visits in 400 to 450 kb.
Across the 260 paths the median of the per-path maximum node visits is 213 (maximum 736), against 5 (maximum 11) for the 21 yeast12nd paths.
Four S288C nodes are visited both near 62 kb and more than 500 kb later (209738 at 62,374 and 575,326, 77455 at 62,623 and 572,513, 326036, 74434).
The 510,688-bp site of the 144-path subset ends at 572,512, next to the last visit of node 77455, and starts at 61,825, next to the first visits.
At the left telomere the site boundary node 813308 (1 bp, C) lies in a loop: S288C passes it 25 times in its first 5,954 steps, and 147 of 260 paths pass it, up to 205 times.
These revisits alone do not make the site: S288C plus BY4742 (2 paths, the same S288C path with all its revisits) gives 74 LV=0 records, the longest 1,098 bp.

The 9 ALT carriers are BEM, ANL, BGN_3a, ANM, CBS432, BHH, BGP_1a, BFH#2 and ACA (one haplotype each, 139 of 149 samples have no call).
Each is one contig whose S288C anchors start at positions 13 to 28 and end at 583,087 to 583,089, sharing 0.67 (CBS432) to 0.99 of its steps with S288C, so they are the haplotypes whose single path walks between both boundary nodes, not the cause.

So the outermost site is chromosome-wide because the 176-haplotype graph collapses short sequence into 1-bp hub nodes that S288C and the other paths revisit hundreds of times from 62 kb to 566 kb, and at the left telomere, and with many haplotypes these revisits link the two halves of chrV into cycles that povu closes only near the chromosome ends.
Change candidates, not tested: in the graph, avoid 1-bp hub nodes (for example filter short alignment matches before seqwish or a larger minimum match length, and check the same S288C node-visit count drops near the yeast12nd value of 11).
In the comparison, take the children of the chromosome-wide site (LV=1, 32,214 records, longest REF 16,719 bp) as the outermost level when the LV=0 site covers more than, say, 90% of the reference.
In povu, report a chain inside a site whose boundary nodes the reference revisits.

## The 170 kb LV=0 site of impg 32933b8 (2026-12-18, `17-site170k.sh`, `18-site170k-subsets.sh`, `19-region-vg.sh`, `sitewin.py`, `sitepaths.py`, `bridges.py`, `vcftypes.py`, results/site170k/)

Question: `impg gfa2vcf` of impg 32933b8 (povu 8178a33) writes one LV=0 record at S288C chrV:80,768 with a 170,402-bp REF on the yeast12nd chrV graph, and vcfwave runs on it for hours. Is it right?
We ran povu (impg 4c9ab4f = povu b9ac5d6, impg 32933b8 = povu 8178a33) and vg deconstruct 1.71.0 (`-P S288C`, top-level and `-a`) on the same graphs on octopus11 (results/site170k/site170k.tsv).

| caller | graph | records | LV=0 | largest LV=0 REF (POS) | records in 80,768-251,170 | LV=0 there |
|---|---|---|---|---|---|---|
| povu 8178a33 | impg 32933b8 | 59,758 | 23,954 | 170,402 (80,768) | 19,141 | 1 |
| vg -a | impg 32933b8 | 59,849 | 24,017 | 170,403 (80,767) | 19,150 | 1 |
| vg top-level | impg 32933b8 | 8 | 8 | 4 (583,052) | 0 | 0 |
| povu b9ac5d6 | impg 4c9ab4f | 64,749 | 25,121 | 94,844 (410,422) | 20,882 | 10,314 |
| vg -a | impg 4c9ab4f | 59,846 | 24,013 | 170,403 (80,767) | 19,151 | 1 |
| vg -a (PGGB run) | PGGB -p 75 | 75,193 | 43,673 | 70,247 (386,134) | 23,776 | 16,003 |

Each impg version gives the same site on both impg graphs (results/site170k cross runs), so the 170 kb site comes from povu 8178a33, which now finds sites as vg does (cycle equivalence), and the graph had it already: povu b9ac5d6 split it into 10,314 records.
vg deconstruct without `-a` writes 8 records on either impg graph (all near 583,040), so its top-level snarl spans the whole chrV. The 170 kb site has 10,810 LV=1 children, the longest 4,283 bp.
No haplotype carries a large insertion or deletion there: its 9 ALT alleles are 169,340 to 176,006 bp against the 170,402-bp REF, no path has inverted steps in the window, and S288C visits no node in the window more than 5 times (a 36-bp tandem repeat at 175.9 kb).
`bridges.py` finds 105 nodes (853 bp in total) whose steps sit at reference positions more than 5 kb apart, chained from 81,450 to 250,589: S288C itself visits nodes 11262 (1 bp) and 11265 (6 bp) at 81,453 and 143,388, then 118 kb to 136 kb (CBS432, YPS138, CIH), 131 kb to 207 kb (IFO1802, CBS432, YPS138), 136 kb to 177 kb (AIC, CBS432), and 207 kb to 250 kb. The PGGB graph has 0 such nodes in the window.
Removing any one strain, or YPS138, CBS432, AIC and CIH together, keeps a 169,746 to 170,402-bp site (results/site170k/subsets.tsv), because the S288C repeat and the bridges of the other strains overlap.
So the record is correct for the graph (vg agrees to 1 bp) but describes no 170 kb variant: impg merged short repeat copies 60 to 76 kb apart into shared nodes, and every site between them becomes one.
vcfwave: vcflib master 54b1b5d (2026-12-17) changes only vcfallelicprimitives since b6f022c, so no newer vcfwave exists. `-L 100000` leaves the record unchanged in 0.05 s and 34 MB (b6f022c and b118a9b), and the 19,141 calls inside it stay hidden.

Fig. 3e region graphs (FastGA PAF, `19-region-vg.sh`, results/site170k/regions.types.tsv): ALT alleles SNV/indel/other over all levels.

| region | a39d01a VCF | a39d01a graph, povu 8178a33 | a39d01a graph, vg -a | 32933b8 graph, povu 8178a33 | 32933b8 graph, vg -a |
|---|---|---|---|---|---|
| ACT1 | 1412/218/397 | 1235/288/422 | 1214/219/512 | 1196/123/431 | 1190/93/467 |
| CUP1 | 1320/277/534 | 1079/289/525 | 1070/233/652 | 1070/112/508 | 1060/86/559 |
| ENA | 1799/310/500 | 1539/362/589 | 1558/259/721 | 1537/86/587 | 1545/65/619 |
| MAL1 | 958/160/229 | 782/180/228 | 786/157/345 | 720/40/167 | 728/35/174 |
| ASP3 | 31/0/6 | 31/4/2 | 31/4/2 | 31/4/2 | 31/4/2 |

On one graph povu 8178a33 and vg -a write the same number of records (ACT1 1,597 and 1,597 on the a39d01a graph). The SNV drop comes mostly from the caller (ACT1 1,412 to 1,235 on the same graph), the indel drop from the graph (vg -a ACT1 219 to 93, CUP1 233 to 86, ENA 259 to 65, MAL1 157 to 35).

## Dropping short alignments does not remove the 170 kb site (2026-12-19, `21-minmap.sh`, results/minmap/)

Question: does a minimum alignment length before seqwish remove the 170 kb LV=0 site at S288C chrV:80,768 of the impg 32933b8 yeast12nd chrV graph?
We reran the fig3-impg-main/run.sh graph command (`impg graph --deterministic`, impg 32933b8, FastGA, octopus07, 32 threads) with one extra option each: none, `--min-map-length` 500, 1k, 5k, and the seqwish repeat filter `--repeat-max 1` (at most one base per sequence in a transitive closure).
The baseline GFA has md5 a17835e2, the same as the fig3-32933b8 graph, and its window bridges equal results/site170k/bridges.impg32933b8.tsv. All 21 paths spell their input sequence in every setting.
Bridges: nodes whose steps sit more than 5 kb apart on S288C (bridges.py), on all chrV and in the window 80,768-251,170. ALT alleles over all levels, povu (impg gfa2vcf) and vg deconstruct -a in parentheses.

| setting | PAF kept | nodes | bp | bridges chrV / window | LV=0 records | largest LV=0 REF (POS) | SNV | indel |
|---|---|---|---|---|---|---|---|---|
| baseline | 7,054 | 242,406 | 1,329,231 | 2,124 / 105 | 23,954 (24,017) | 170,402 (80,768) | 50,061 (49,973) | 4,160 (3,069) |
| --min-map-length 500 | 6,157 | 241,672 | 1,335,791 | 1,672 / 19 | 37 (37) | 582,737 (167) | 49,746 (49,641) | 4,125 (3,109) |
| --min-map-length 1k | 5,569 | 236,834 | 1,354,535 | 1,746 / 72 | 16 (16) | 582,908 (142) | 48,811 (48,714) | 3,906 (2,916) |
| --min-map-length 5k | 2,701 | 223,725 | 1,451,173 | 1,359 / 3 | 1,122 (1,122) | 535,005 (27,148) | 46,366 (46,286) | 3,922 (2,888) |
| --repeat-max 1 | 7,054 | 242,626 | 1,361,735 | 1,555 / 52 | 24,142 (24,173) | 169,748 (80,768) | 49,812 (49,672) | 4,084 (3,023) |

PAF kept is of 9,263 FastGA records. povu and vg -a agree to 1 bp on the largest site in every setting.
`--min-map-length` lowers the window bridges (105 to 19, 72, 3) but makes the LV=0 site chromosome-wide: with 500 and 1k its one ALT allele is AIS#1 (595,831 and 595,679 bp), with 5k it has 5 ALT alleles (AIC, YPS138, CBS432, ABA, AIS).
AIS#1 still shares 0.968 of its bp with S288C (0.969 in the baseline) and has no reverse steps, so it is not unaligned: the graph links the chrV ends, for example node 187607 (3 bp) at ABA and AIS position 166 and at S288C 582,652 (mml500), and 104 bridges span more than 300 kb (40 with AIS).
Inside the chromosome-wide site, the next level still has long sites: LV=1 579,270 bp at 345 (500), 118,736 bp at 386,530 and 59,949 bp at 118,298 (1k), 118,719 bp at 386,641 (5k).
`--repeat-max 1` keeps the 170 kb site (169,748 bp, 52 window bridges).
No setting removed the site, so we did not run the strict comparison with PGGB.

## The Fig. 3e indel drop comes from the POA scoring default (2026-12-19, `22-region-bisect.sh`, `23-region-truth.sh`, `gappairs.py`, results/bisect-region/)

Question: which impg commit between a39d01a and 32933b8 lowers the indels of the Fig. 3e region graphs (ENA 259 to 65 with vg deconstruct -a), and are the lost indels real?
We rebuilt the 5 region graphs with the fig3-impg-main/run.sh commands (FastGA PAF md5 41444f7b, `query -d 10k -o gfa --deterministic`, octopus11, 16 threads) with impg a39d01a, 5d53894 (before the POA change), 4c9ab4f (merge of 728afbe "POA scoring default 2,4,6,2,24,1"), 32933b8, and 32933b8 with `--poa-scoring 5,4,6,2,24,1` (the old default) and `1,4,6,2,26,1` (PGGB).
The 32933b8 graphs have the md5 of the fig3-32933b8 graphs (ACT1 10f8518b, ENA ed91209b). The a39d01a rerun matches the lambda01 graphs for MAL1 and ASP3 but not for ACT1, CUP1, ENA (a39d01a was not run-to-run stable: vg -a ACT1 218 against 219, CUP1 257 against 233, ENA 240 against 259).

Indel ALT alleles, vg deconstruct -a (impg gfa2vcf of the same impg in parentheses), results/bisect-region/types.tsv:

| region | a39d01a | 5d53894 | 4c9ab4f | 32933b8 | 32933b8 POA 5,4,6,2,24,1 | 32933b8 POA 1,4,6,2,26,1 |
|---|---|---|---|---|---|---|
| ACT1 | 218 (215) | 218 (200) | 93 (76) | 93 (123) | 218 (285) | 47 (60) |
| CUP1 | 257 (293) | 259 (269) | 86 (106) | 86 (112) | 259 (296) | 43 (39) |
| ENA | 240 (287) | 248 (284) | 65 (67) | 65 (86) | 248 (356) | 31 (38) |
| MAL1 | 157 (160) | 155 (156) | 35 (13) | 35 (40) | 149 (164) | 31 (32) |
| ASP3 | 4 (0) | 4 (0) | 4 (0) | 4 (4) | 4 (4) | 4 (4) |

The drop is all in 728afbe (5d53894 to 4c9ab4f, one constant changed: match score 5 to 2), and the old score on 32933b8 brings the counts back.
Mechanism: the spoa gap cost is g + (L-1)e. With match 5, an insertion plus a deletion of 1 bp (cost 6 + 6) that aligns one more base (+5) beats two mismatches (cost 4 + 4). With match 2 the two mismatches win.
Example: ACT1 region (S288C chrVI:49,092-61,032), S288C CGGGA at chrVI:50,583-50,587, CBS432 CTGGG. Match 5 writes a 1 bp insertion after 50,583 and a 1 bp deletion at 50,587 (6 haplotypes: AIS#2, IFO1802, CBS432, YPS138, CR85, ZP591). Match 2 and minimap2 (asm20, the strict truth set) write two SNVs, G>T at 50,584 and A>G at 50,587.

Real or artefact: gfa2vcf of the two 32933b8 graphs (default and 5,4,6,2,24,1) against minimap2 -x asm20 calls of each region sequence (strict-compare.sh, rtg vcfeval per haplotype, "ti" rows, results/bisect-region/truth.tsv), and per-haplotype indels classed by `gappairs.py` (within 10 bp: same type and length as a minimap2 indel = truth, an opposite indel of the same length in the same haplotype = gap pair, results/bisect-region/gappairs.tsv).

| region | minimap2 indels found, 2 / 5 | indel calls, 2 / 5 | FP, 2 / 5 | gap-pair indels, 2 / 5 | indels near a minimap2 indel, 2 / 5 | minimap2 indels |
|---|---|---|---|---|---|---|
| ENA | 162 / 163 | 179 / 239 | 16 / 11 | 16 / 74 | 104 / 109 | 214 |
| ACT1 | 264 / 264 | 320 / 487 | 5 / 5 | 30 / 213 | 205 / 217 | 265 |
| CUP1 | 136 / 133 | 153 / 226 | 9 / 17 | 30 / 90 | 108 / 103 | 212 |
| MAL1 | 13 / 13 | 14 / 22 | 0 / 0 | 0 / 7 | 13 / 14 | 36 |

Both scores find the same minimap2 indels (ACT1 264 and 264). The extra indels of match 5 are gap pairs (ACT1 213 against 30): rtg counts them as true calls only because together they spell the same haplotype as minimap2's SNVs.
`03-hapeval.sh` now skips the reference haplotype's other paths (ENA: S288C chrII) and haplotypes with 0 bp on the reference path (MAL1: AIC), and no longer fails when no rtg region is too complex.

## Why FastGA and wfmash get different sweepga filters, and which FastGA records make the 170 kb site (2026-12-19, `24-filter-paths.sh`, `25-filter-classes.sh`, `26-paf-ablations.sh`, `pafclass.py`, `bridgerec.py`, results/filter-paths/)

Question: `impg graph` (impg 32933b8, sweepga 97606d0) filters FastGA alignments 1:1 and wfmash alignments many:many. Why, and which FastGA records survive and make the bridge nodes and the 170 kb LV=0 site at S288C chrV:80,768?
We rebuilt the yeast12nd chrV graph (21 sequences, 12 haplotypes, chrV.fa.gz md5 0697a49b) on octopus01 with `impg graph --deterministic -t 32 --debug-dir` (raw and filtered PAF kept) under each setting. The default FastGA graph has md5 a17835e2, as the fig3-32933b8 graph, and the same graph comes back from its filtered PAF given with `--paf-file --no-filter` (fg_given_final), so the ablations below build exactly what seqwish saw.

Why the filters differ. impg `src/commands/align.rs:104-108` (32933b8) resolves `--num-mappings auto` to 1:1 with FastGA and many:many otherwise; we added it in e20f5de (PR #413, 2026-12-11, "FastGA haplotype seeds (-H -f2) and 1:1 by default"), because haplotype seeds also align repeat copies; PR #416 (11c07bb) keeps many:many for given PAFs (`src/main.rs:9511-9513`). sweepga's own default is 1:many (`src/cli.rs:214`, AlnArgs).
Every parameter that differs between the two paths in this run (graph.log of fg_default and wf_default):

| parameter | FastGA path | wfmash path | set in |
|---|---|---|---|
| sweepga --num-mappings | 1:1 | many:many | impg align.rs:104-108 |
| k-mer seeds | FastGA -H -f2 (per haplotype) | wfmash own (sweepga logs frequency 12, not passed) | impg align.rs:96-100, sweepga fastga_integration.rs:408-414 |
| minimum identity | FastGA default -i .7 | wfmash -p90 (map), 72% alignment cutoff | impg align.rs:36 (map-pct-identity 90, wfmash only) |
| minimum length / segment | FastGA default -l100 | wfmash -l15000 -s5000 | sweepga wfmash_integration.rs:67-83 |
| aligner-side mapping filter | none | wfmash -n 1, filter mode "map" | wfmash default |
| end trimming | none | sweepga trims terminal indels (12 of 206 records) | sweepga align_pipeline.rs:1290 |

The sweepga scaffold settings are the same (--scaffold-filter many:many, jump 50k, mass 10k, overlap 0.95, scaffold-dist 0). wfmash `--num-mappings 1:1` and many:many give the same 198 records and the same graph (md5 a9335964): wfmash -n 1 already keeps one mapping per segment, so only FastGA meets the sweepga mapping filter.

How sweepga filters (`src/paf_filter.rs` apply_filters, 97606d0): drop self alignments (281), plane sweep per query and per target within each haplotype pair (8,982 to 6,958), merge the swept records into scaffolds (gap 50 kb, mass 10 kb), keep scaffold members, and (step 4b, lines 633-700, Erik Garrison c635594 2026-02-03 "preserve syntenic inversions") add every reverse-strand record of the unfiltered set whose centre lies within 50 kb (perpendicular) of a forward scaffold's diagonal. Step 4b reads `all_original_mappings`, so the records it adds never meet the 1:1 plane sweep.

What the 7,054 kept FastGA records are (`pafclass.py`, results/filter-paths/classes/fg.records.tsv and summary.tsv). Per ordered sequence pair we built the main chain greedily from the longest record down (same strand, query and target order agree, overlap below half of the shorter record); other records are near (same strand, diagonal within 5 kb of the chain), off (farther), inv_near / inv_off (other strand, within 5 kb / farther), nochain (pair without a 10 kb record).

| class | raw | kept by plane sweep | kept at the end | of which added by step 4b | kept query length, median (max) |
|---|---|---|---|---|---|
| chain piece | 6,127 | 5,937 | 5,911 | 0 | 3,752 (270,416) |
| inv_off | 1,750 | 671 | 950 | 461 | 1,395 for the 461, 2,446 for the 489 |
| inv_near | 109 | 75 | 109 | 34 | 338 / 4,820 |
| near | 201 | 38 | 37 | 0 | 393 |
| off | 610 | 132 | 18 | 0 | 1,220 |
| nochain | 185 | 105 | 29 | 0 | 5,882 |
| self | 281 | 0 | 0 | 0 | |

The kept records cover 286 ordered pairs. 5,911 are pieces of one long alignment split by FastGA: 281 pairs, median 9 pieces per pair (max 84). Between consecutive kept pieces the query gap has median 407 bp (10th to 90th percentile 52 to 2,153), 364 of 5,665 consecutive pieces overlap, and the query and target gaps differ by a median 91 bp (the indel that broke the alignment). Pieces do not compete in a 1:1 plane sweep, because each is the best record over its own query interval, so 1:1 removes repeats but keeps every piece. wfmash writes 206 records (196 chain, 176 pairs with one record, 10 with two).
Example pair CBS432 (query) vs S288C (target): FastGA writes 54 records, sweepga keeps 42: 38 chain pieces (528,382 bp, e.g. 23,192-59,993 to 25,219-62,201 and 60,458-94,282 to 64,596-98,438, gap 465 bp on CBS432 and 2,395 bp on S288C), 4 inv_off (3 of them added by step 4b). wfmash writes one record, CBS432 25,000-564,904 to S288C 27,070-582,634.

Which records make the bridges. In the final (smoothed) graph no window bridge has a single record joining its far steps, because smoothing re-aligns blocks with POA, so we traced bridges in the seqwish graph of the same PAF (`--gfa-engine seqwish`, `bridgerec.py`: an edge joins two steps when a record's CIGAR puts a match run of at least 23 bp, seqwish --min-match-len, across them; a jump edge joins two steps whose S288C positions differ by more than 5 kb and that are each within 5 kb of their last S288C anchor).
The seqwish FastGA graph has 1,518 bridge nodes (57 in the window 80,768-251,170), wfmash 29 (0). 899 FastGA bridges (27 in the window) have a jump edge, made by 506 records: 301 chain pieces, 170 inv_off (142 of them added by step 4b), 17 inv_near, 9 off, 5 near, 4 nochain. In the window: 9 inv_off (8 added by step 4b) and 2 chain pieces.
Example: seqwish node 42086 joins S288C 131,342 and 207,272 (75,930 bp apart). IFO1802 122,329-122,702 and IFO1802 197,150-197,534 (74.8 kb apart on IFO1802) both align on the reverse strand to the same ZP591 161,982-162,355 and CR85 166,941-167,314 (373 to 384 bp, identity 0.93 to 0.96). The IFO1802-ZP591 record lies 43,300 bp off the pair's chain diagonal; the plane sweep dropped it and step 4b added it back.

Tests (results/filter-paths/filter-paths.tsv; all 21 paths spell their input in every graph; bridges on the final graph by bridges.py; ALT alleles over all levels by impg gfa2vcf -r S288C):

| setting | PAF kept | nodes | bp | bridges chrV / window | max bridge span | LV=0 records | largest LV=0 REF (POS) | SNV | indel |
|---|---|---|---|---|---|---|---|---|---|
| FastGA default (1:1) | 7,054 | 242,406 | 1,329,231 | 2,124 / 105 | 582,604 | 23,954 | 170,402 (80,768) | 50,061 | 4,160 |
| FastGA many:many (wfmash setting) | 7,599 | 250,692 | 1,243,524 | 3,644 / 649 | 583,010 | 38,384 | 11,666 (266,873) | 51,243 | 4,246 |
| FastGA --no-filter | 9,263 | 254,710 | 1,212,014 | 3,563 / 960 | 582,828 | 39,624 | 12,536 (266,018) | 52,263 | 4,512 |
| FastGA --scaffold-jump 0 (plane sweep only) | 6,958 | 250,156 | 1,257,635 | 2,603 / 435 | 582,931 | 39,318 | 4,423 (274,131) | 51,442 | 4,206 |
| FastGA --scaffold-jump 10k | 6,722 | 240,350 | 1,372,398 | 1,886 / 45 | 51,255 | 30 | 559,472 (6,668) | 49,797 | 4,175 |
| FastGA --scaffold-filter 1:1 | 7,042 | 240,563 | 1,334,750 | 1,884 / 145 | 582,555 | NA | NA | NA | NA |
| default PAF minus the 495 step-4b records | 6,559 | 240,695 | 1,352,477 | 1,768 / 7 | 582,951 | 33,356 | 7,511 (131,384) | 49,598 | 4,072 |
| default PAF minus all 950 inv_off | 6,104 | 240,084 | 1,351,357 | 1,029 / 0 | 51,232 | 26,278 | 88,675 (386,619) | 49,922 | 4,131 |
| default PAF, chain pieces and inv_near | 6,020 | 241,303 | 1,385,543 | 207 / 0 | 51,223 | 27,318 | 69,787 (386,638) | 50,169 | 4,208 |
| default PAF, chain pieces only | 5,911 | 235,581 | 1,403,092 | 172 / 0 | 51,509 | 25,862 | 69,908 (386,530) | 49,137 | 3,892 |
| default PAF, longest record per pair | 286 | 121,279 | 3,003,483 | 119 / 51 | 127,330 | 4,083 | 159,617 (351,961) | 24,327 | 1,918 |
| wfmash default (many:many) | 198 | 195,763 | 1,547,595 | 106 / 0 | 20,933 | 43,494 | 21,579 (434,846) | 41,303 | 3,422 |
| wfmash 1:1 (FastGA setting) | 198 | 195,763 | 1,547,595 | 106 / 0 | 20,933 | 43,494 | 21,579 (434,846) | 41,303 | 3,422 |
| wfmash --scaffold-jump 0 | 206 | 195,421 | 1,543,128 | 109 / 0 | 20,945 | 43,102 | 21,563 (434,862) | 41,248 | 3,321 |

PGGB -p 75 on the same chrV has 409 bridges (max span 63,152) and a largest LV=0 REF of 70,247 at 386,134 (results/site170k); the chain-only FastGA graph has its largest site at the same place (69,908 at 386,530).
Removing the 495 records added by step 4b removes the 170 kb site (largest 7,511 bp, window bridges 105 to 7); removing all inverted off-chain records also removes the chromosome-wide bridges (max span 582,604 to 51,232). The largest LV=0 site does not follow the bridge count (FastGA --scaffold-jump 10k: 45 window bridges but one 559,472-bp site), so bridges and site size have to be read together.
impg gfa2vcf rejects the `--scaffold-filter 1:1` graph and both seqwish-engine graphs: path ABA#0#chrV steps twice on node 175374 (4 bp; 46928 in fg_seqwish) and the GFA has no self-loop link for it (NA rows).

## Inversion rescue with a minimum length (27-rescue-minlen.sh, 2026-12-19)

We kept the records that only sweepga's inversion rescue keeps (plane sweep dropped them, 495 records, 1,392 bp median, 5,970 bp max) only if at least MIN bp long, with the rescue distance unchanged, and built the yeast12nd chrV graph with impg 32933b8 (`--paf-file SUBSET --no-filter`, octopus01, 32 threads). All 21 paths spell their input.

| MIN | records | bridge nodes chrV | bridge nodes touching 80,768-251,170 | largest LV=0 REF (POS) |
|---|---|---|---|---|
| 0 (default) | 7,054 | 2,124 | 105 | 170,402 (80,768) |
| 500 | 6,948 | 2,128 | 36 | 59,016 (118,312) |
| 1,000 | 6,912 | 1,855 | 108 | 59,030 (118,298) |
| 2,000 | 6,591 | 2,053 | 80 | 59,016 (118,312) |
| 6,000 (no rescue) | 6,559 | 1,768 | 7 | 7,511 (131,384) |

A length cut removes the 170 kb site but leaves a 59 kb one and 1,855 to 2,128 bridge nodes. In the seqwish-engine trace, the 8 rescued records behind window bridges are 147 to 384 bp, but 120 of the 147 rescued records behind any bridge are 1 to 6 kb (the longest 5,919 bp, the length of a full Ty element).

## Inversion rescue limited by distance from the local diagonal (28-rescue-local.sh, 2026-12-19)

Same as above, but we kept a rescued record only if its centre lies within D bp of the local pair diagonal (pafclass.py `dev`, measured from the nearest chain piece, while sweepga measures from the scaffold start, 50 kb). Of the 495 rescued records, 10 lie within 1 kb, 20 within 2 kb, 34 within 5 kb, 185 within 10 kb, 393 within 20 kb.

| D | records | bridge nodes chrV | bridge nodes touching 80,768-251,170 | largest LV=0 REF (POS) |
|---|---|---|---|---|
| 1,000 | 6,569 | 1,998 | 2 | 7,511 (131,384) |
| 2,000 | 6,579 | 1,982 | 2 | 7,511 (131,384) |
| 5,000 | 6,593 | 1,752 | 1 | 582,980 (19) |
| 10,000 | 6,744 | 2,104 | 28 | 12,498 (266,056) |
| 20,000 | 6,952 | 2,139 | 95 | 20,622 (118,273) |

A local distance of 1-2 kb removes the 170 kb site and the window bridges, but the chromosome keeps about 2,000 bridge nodes and one setting (5 kb) gives a chromosome-wide site, so the result is not stable in D.

## Do a local diagonal and a minimum length keep the real inversions? (2026-12-19, `29-inv-truth.sh`, `30-rescue-grid.sh`, `31-rescue-flank.sh`, `32-add5k-loo.sh`, `invtruth.py`, `invlabel.py`, `invgraph.py`, results/filter-paths/invtruth/)

Question: sweepga's inversion rescue (step 4b above) adds back 495 reverse-strand FastGA records, and they make the 170 kb LV=0 site. If we keep a rescued record only when it lies close to the local diagonal (D) and is long enough (L), do we still keep the records that are real inversions?

Truth set. We built one sequence per haplotype (12 haplotypes, the 3 CIH#1 and 8 CIH#2 contigs ordered and oriented on S288C with minimap2 and joined with 100 N, `invtruth.py scaffold`, maps in invtruth/*.map), aligned each of the 66 haplotype pairs with two aligners and called inversions with SyRI 1.7.1 `-f` (SyRI otherwise drops alignments below 90% identity, which removes most alignments between clades).
The aligners are minimap2 2.28 `-x asm20 --eqx` and nucmer 4.0.1 (`--maxmatch -c 100 -b 500 -l 50`, `delta-filter -m -i 70 -l 100`). We need nucmer because the sequences fall in three clades, about 99% identity within the S. cerevisiae strains (ABA, AIC, AIS, CIH, S288C), 86-87% to CBS432 and YPS138, 79.5% to CR85, IFO1802 and ZP591 (FastGA chain pieces against S288C), and minimap2 asm20 does not align at 80% identity.
The 66 haplotype pairs cover every sequence pair of the 495 rescued records (all are between different haplotypes). SyRI labels: INV (inversion in place), INVTR (inverted translocation), INVDP (inverted duplication).

| aligner | INV calls | INV size min / median / max (bp) | INVTR | INVDP |
|---|---|---|---|---|
| minimap2 asm20 | 9 | 309 / 1,616 / 7,355 | 22 | 31 |
| nucmer | 61 | 312 / 5,963 / 37,402 | 39 | 105 |

The smallest calls are about 300 bp (smallest INVDP 198 bp), set by the 100-bp alignment filters. 21 of the 70 INV calls are one 35-37 kb inversion of the CR85, IFO1802 and ZP591 clade against the other 7 haplotypes it pairs with by nucmer.
Hand check of that inversion, CR85 381,720-417,149 vs S288C 397,453-432,920 (nucmer SyRI INV3): FastGA writes 7 reverse-strand records that tile it (CR85 379,759-420,294 to S288C 434,857-394,281, 1,583 to 16,236 bp each, all 7 kept by the plane sweep, so they do not depend on the rescue). nucmer anchors only the two ends (448 and 530 bp inverted alignments, the middle is a highly diverged region for SyRI). minimap2 asm20 writes one forward alignment CR85 11,276-531,100 to S288C 20,026-559,646 across it (29,419 matching bases in 549,749), so its SyRI misses the inversion. The wfmash default run has no CR85 vs S288C record at all (map identity 90%).

Labels (`invlabel.py`, label.records.tsv). A record is `inv` if a SyRI INV of the same sequence pair overlaps it reciprocally by at least 50% on both sequences, `in_inv` if at least half of the record lies inside a SyRI INV (a piece of a longer inversion), `invtr` if at least half lies inside an INVTR or INVDP, `none` otherwise.
Of the 495 rescued records 8 are `inv`, 40 `invtr`, 447 `none`. The 8 `inv` records are 3 events seen from several pairs: CIH#1 chrV_1 56,733-62,703 vs CIH#2 chrV_1 38,841-44,807 (5,970 bp, 2 records), CIH#2 chrV_1 38,841-39,179 vs AIC, AIS#1, AIS#2 and S288C (338 bp, 4 records), CBS432 432,138-436,701 vs CIH#2 chrV_5 38,823-43,394 (4,571 bp, 2 records).
Of the 489 far inverted records that the plane sweep keeps (inv_off, not rescued) 7 are `inv`, 188 `in_inv` (all pieces of the 37 kb inversion), 22 `invtr`, 272 `none`.

Rescued records by distance from the local diagonal (dev, pafclass.py, nearest chain piece) and query length, counts inv / invtr / none (label.bins.tsv):

| dev \ length | <200 | 200-500 | 500-1k | 1-2k | >=2k |
|---|---|---|---|---|---|
| <=1k | 0/0/3 | 4/0/2 | | | 0/0/1 |
| 1-2k | 0/0/1 | 0/1/0 | 0/0/1 | 0/0/5 | 2/0/0 |
| 2-5k | | 0/1/8 | | 0/0/2 | 0/0/3 |
| 5-10k | 0/0/1 | 0/1/17 | 0/0/5 | 0/1/117 | 2/2/5 |
| 10-50k | 0/0/1 | 0/8/36 | 0/9/13 | 0/7/182 | 0/3/8 |
| >50k | 0/0/6 | 0/1/15 | 0/3/5 | 0/0/7 | 0/3/3 |

The 4 short true records are the 338-bp CIH#2 inversion, so any length cut of 500 bp or more drops them. The 2 true records at 5-10k are the 5,970-bp CIH#1 vs CIH#2 inversion: its nearest chain piece lies across a Ty-sized indel, so dev is 6,143 bp, while the chain piece on its other side gives 158 bp.
We therefore also tested dev_flank, the distance from the closer of the two chain pieces that flank the record on the query (rule "flank"). With dev_flank all 8 true records lie within 2 kb.

Grid (rescued records kept if dev or dev_flank <= D and length >= L, plus all 6,559 records the plane sweep keeps, graph of each distinct PAF with `--paf-file --no-filter`, impg 32933b8, octopus01, 32 threads, all 21 paths spell their input in every graph, NA = impg gfa2vcf rejects the GFA because a path steps twice on a node without a self-loop link):

| rule | D | L | rescued kept | inv kept (of 8) | invtr kept | none kept | bridges chrV / window | largest LV=0 REF (POS) |
|---|---|---|---|---|---|---|---|---|
| nearest | 1,000 | 0 | 10 | 4 | 0 | 6 | 1,998 / 2 | 7,511 (131,384) |
| nearest | 1,000 | 200 | 7 | 4 | 0 | 3 | 1,482 / 2 | 7,511 (131,384) |
| nearest | 1,000 | 500 | 1 | 0 | 0 | 1 | 1,651 / 1 | 7,511 (131,384) |
| nearest | 1,000 | 1,000 | 1 | 0 | 0 | 1 | 1,651 / 1 | 7,511 (131,384) |
| nearest | 1,000 | 2,000 | 1 | 0 | 0 | 1 | 1,651 / 1 | 7,511 (131,384) |
| nearest | 2,000 | 0 | 20 | 6 | 1 | 13 | 1,982 / 2 | 7,511 (131,384) |
| nearest | 2,000 | 200 | 16 | 6 | 1 | 9 | 1,809 / 9 | NA |
| nearest | 2,000 | 500 | 9 | 2 | 0 | 7 | 2,383 / 13 | 7,511 (131,384) |
| nearest | 2,000 | 1,000 | 8 | 2 | 0 | 6 | 2,383 / 13 | 7,511 (131,384) |
| nearest | 2,000 | 2,000 | 3 | 2 | 0 | 1 | 1,908 / 1 | NA |
| nearest | 5,000 | 0 | 34 | 6 | 2 | 26 | 1,752 / 1 | 582,980 (19) |
| nearest | 5,000 | 200 | 30 | 6 | 2 | 22 | 1,959 / 1 | 7,511 (131,384) |
| nearest | 5,000 | 500 | 14 | 2 | 0 | 12 | 1,831 / 24 | 7,511 (131,384) |
| nearest | 5,000 | 1,000 | 13 | 2 | 0 | 11 | 1,831 / 24 | 7,511 (131,384) |
| nearest | 5,000 | 2,000 | 6 | 2 | 0 | 4 | 2,074 / 17 | 7,554 (131,341) |
| nearest | 10,000 | 0 | 185 | 8 | 6 | 171 | 2,104 / 28 | 12,498 (266,056) |
| nearest | 10,000 | 200 | 180 | 8 | 6 | 166 | 2,055 / 19 | 12,567 (265,987) |
| nearest | 10,000 | 500 | 146 | 4 | 3 | 139 | 2,303 / 1 | 12,545 (265,994) |
| nearest | 10,000 | 1,000 | 140 | 4 | 3 | 133 | 2,106 / 1 | 12,483 (266,056) |
| nearest | 10,000 | 2,000 | 15 | 4 | 2 | 9 | 2,008 / 4 | 7,511 (131,384) |
| nearest | none (50 kb from the scaffold start) | 0 | 495 | 8 | 40 | 447 | 2,124 / 105 | 170,402 (80,768) |
| nearest | none (50 kb from the scaffold start) | 200 | 483 | 8 | 40 | 435 | 1,885 / 99 | 132,872 (118,298) |
| nearest | none (50 kb from the scaffold start) | 500 | 389 | 4 | 28 | 357 | 2,128 / 36 | 59,016 (118,312) |
| nearest | none (50 kb from the scaffold start) | 1,000 | 353 | 4 | 16 | 333 | 1,855 / 108 | 59,030 (118,298) |
| nearest | none (50 kb from the scaffold start) | 2,000 | 32 | 4 | 8 | 20 | 2,053 / 80 | 59,016 (118,312) |
| flank | 1,000 | 0 | 21 | 6 | 1 | 14 | 2,063 / 1 | NA |
| flank | 2,000 | 0 | 33 | 8 | 2 | 23 | 1,769 / 1 | 7,511 (131,384) |
| flank | 5,000 | 0 | 51 | 8 | 3 | 40 | 2,025 / 13 | 11,741 (266,813) |
| no rescue | | | 0 | 0 | 0 | 0 | 1,768 / 7 | 7,511 (131,384) |

Lengths L of 500 bp or more always lose the 4 short true records (inv kept 4 of 8 or fewer). With the nearest piece, D 1-5 kb loses 2 to 4 of the 8, and only D 10 kb keeps all 8, together with 171 `none` records and a 12,498-bp site.
flank D 2 kb is the only cell that keeps all 8 true records and also gives the graph of no rescue: 33 records kept (8 inv, 2 invtr, 23 none), bridge nodes 1,769 on chrV and 1 in the window (no rescue 1,768 and 7, default 2,124 and 105), largest LV=0 site 7,511 bp at 131,384 (no rescue the same, default 170,402 at 80,768).
No rule changes the chromosome-wide bridges: the longest bridge spans 582,133 to 583,027 bp in every cell, because the 489 far inverted records that the plane sweep keeps are not touched by the rescue rules (removing all 950 inv_off brings it to 51,232, table above).

Are the true inversions inversions in the graph? (`invgraph.py`, invgraph.tsv, invgraph.flank.tsv). For each SyRI call we took the nodes that both paths step on inside their two intervals (shared bp) and counted the shared bp that the two paths step in opposite orientation (inverted bp).
In every smoothed graph (default, no rescue, no inv_off, wfmash default, the 22 grid graphs and the 3 flank graphs) the inverted bp are 0 for all 70 INV calls, and none of these 30 graphs has a single reverse path step (fg_default 1,387,554 steps, wf_default 942,154). The smoothing re-aligns each block with POA in path orientation, so an inversion can only stay as unshared sequence.
In the unsmoothed seqwish-engine graph of the same default PAF, 187,886 of 324,854 steps are reverse and 6 INV calls have more than half of their shared bp inverted (e.g. CIH#2 vs CR85 at the 37 kb inversion, 2,288 of 2,288 shared bp inverted).
The 37 kb inversion against S288C overlaps no large LV=0 site in any graph: the largest overlapping LV=0 record is 570 bp (POS 406,973) in the default graph and 1,119 bp (POS 406,499) without rescue. The calls keep the same state (INV forward 33, unshared 37) in the default graph, the no-rescue graph and every grid graph, so the rescue does not change how any true inversion appears in the graph.

Why 5 kb gives the 582,980-bp site (`31-rescue-flank.sh`, `32-add5k-loo.sh`, add5k.tsv, loo5k.tsv). The 5 kb PAF has 14 rescued records more than the 2 kb PAF (all 14 inv_near, 203 to 2,216 bp, 13 `none`, 1 `invtr`). The 582,980-bp site is the only LV=0 record left of 24 (other graphs have 23,954 to 34,825): the whole chromosome becomes one top-level bubble, with the variants nested at LV1 and below.
No single one of the 14 records, added alone to the 2 kb PAF, makes the site (add5k.tsv: largest site 7,511 to 7,554 bp, or NA in 4 graphs).
Leaving each one out of the 5 kb PAF (loo5k.tsv) removes the site for 5 of them, so the site needs these 5 together: CIH#1 chrV_1 151,550-153,441 and CIH#2 chrV_1 133,485-135,400 (the last 2 kb of both contigs) and CIH#2 chrV_2 4,991-7,133, all three reverse to AIS#1 98,371-100,509, plus CIH#1 chrV_2 298,118-300,254 to ABA 433,831-435,967 and CR85 128,286-128,491 to IFO1802 122,806-123,013 (largest site without each, 7,511 to 8,097 bp, NA without the third).
None of the 5 is a SyRI INV (4 `none`, the CR85-IFO1802 one `invtr`), and their dev_flank is 2,263 to 4,640 bp, so flank D 2 kb drops all 5. flank D 5 kb keeps all 5 and still has no 582,980-bp site (largest 11,741 bp), because it also keeps 18 other records: the chromosome-wide bubble depends on the whole set of records, not on one record or one distance.

Conclusion. The minimum length does not help without losing real inversions: every L of 500 bp or more drops the 338-bp CIH#2 inversion (4 of the 8 true records). The local diagonal helps if we measure it from the closer flanking chain piece: flank D 2 kb keeps all 8 true records and gives the graph of no rescue (1,769 / 1 bridge nodes, largest site 7,511 bp). But in the smoothed impg graph no inversion, true or not, appears as an inverted traversal in any setting, and the 70 SyRI INV calls look the same with and without the rescue, so for the graph the rescue only adds tangles. The chromosome-wide bridges (max span about 583 kb) come from the 489 far inverted records the plane sweep keeps, and no rescue rule touches them.

## Where impg graph loses the inversions (2026-12-19, `33-inv-build.sh`, `34-inv-trace.sh`, `invtrace.py`, `invvcf.py`, `invgraph.py`, results/invsteps/)

Question: the PGGB graph of yeast12nd chrV has 117,251 reverse path steps, the impg 32933b8 graph 0. At which step of `impg graph` does an inverted sequence stop stepping nodes in reverse?
Test case: the 37 kb inversion of the CR85, IFO1802 and ZP591 clade, CR85 381,720-417,149 vs S288C 397,453-432,920 (nucmer SyRI INV3).
We built local impg commits in the clone /home/guarracino/git/impg (branch proto/inv-reverse-steps, not pushed): 0a9c9e7 = 32933b8 plus `IMPG_SMOOTH_TRACE_DIR`, which writes the input and output GFA of both smoothing passes, fa697d1 = 0a9c9e7 plus the fix below, 4eacc15 = fa697d1 plus a dump of the seqwish GFA before the sort.
Graphs: `impg graph --deterministic` on octopus01 with 32 threads, default PAF (run base, md5 a17835e2 as fg_default), and the flank D 2 kb and no-rescue PAFs of the previous section (`--paf-file --no-filter`).

Per graph step (invtrace.py, invtrace.tsv): reverse steps of all paths, CR85 bp in its interval stepped in reverse, bp of nodes that CR85 and S288C both step inside their intervals (shared) and of these the bp they step in opposite orientation (inverted).

| run | step | steps | reverse steps | CR85 reverse bp | shared bp | inverted bp |
|---|---|---|---|---|---|---|
| default PAF | seqwish, before sort | 327,308 | 11,197 | 5,632 | 4,033 | 4,033 |
| default PAF | seqwish, after sort (pass 1 input) | 327,308 | 189,596 | 0 | 4,033 | 4,033 |
| base (32933b8) | smoothing pass 1 (700 bp) | 1,598,671 | 0 | 0 | 796 | 0 |
| base (32933b8) | smoothing pass 2 (1,100 bp) | 1,697,696 | 0 | 0 | 730 | 0 |
| base (32933b8) | final (gfaffix, sort) | 1,387,554 | 0 | 0 | 735 | 0 |
| fix | smoothing pass 1 (700 bp) | 1,637,564 | 953,304 | 0 | 8,350 | 8,350 |
| fix | smoothing pass 2 (1,100 bp) | 1,726,538 | 1,008,181 | 0 | 11,743 | 11,743 |
| fix | final (gfaffix, sort) | 1,446,115 | 863,256 | 0 | 11,756 | 11,756 |

The alignments carry the inversion: 13 reverse-strand CR85-S288C records (69,524 query bp) overlap the CR85 interval in raw.paf and all 13 are kept.
seqwish keeps it: before the sort CR85 steps 5,632 bp of its interval in reverse, and the 4,033 bp it shares with S288C are all inverted.
The sort (src/graph.rs:589 in pggb_from_fasta, gfasort Ygs, whose groom flips nodes) turns 11,197 reverse steps into 189,596, so after it S288C steps 349,001 of 583,092 bp in reverse, but the relative orientation stays (4,033 of 4,033 shared bp inverted).
Smoothing pass 1 loses it: smooth_block (src/smooth.rs:2181 at 32933b8) takes each path range in path orientation (extract_path_range_sequence, src/smooth.rs:1725-1737, reverse-complements every reverse step), SPOA aligns all ranges forward (src/smooth.rs:2222, 2296), and generate_gfa (src/smooth.rs:2307, also 2142 without padding and the POASTA block at 2113) writes every P-line forward.
The CR85 range is then the reverse complement of its S288C homolog, SPOA does not align it, and CR85 gets its own forward nodes: 34,557 of its 35,353 bp lie on nodes S288C never steps, a forward bubble the size of the inversion.
smoothxg does what impg skips: smooth.cpp:177-209 (smoothxg 9e8018d) counts fwd_bp and rev_bp of each path range over node orientation and reverse-complements the range when rev_bp > fwd_bp, so POA sees all ranges in node orientation, and build_odgi_SPOA (smooth.cpp:2600-2616) writes a reversed range back as flipped handles in reverse order.

The fix (fa697d1, src/smooth.rs, 83 lines added, 6 removed) does the same: range_is_reverse picks the orientation with more bp, smooth_block, smooth_entries_without_padding and poasta_block feed a reverse range reverse-complemented (padding sides swapped), and flip_reverse_paths turns its P-line back into reverse steps. The 19 smooth unit tests and test_graph_reverse_paths pass (test.log).

| run | reverse steps | INV calls inverted / forward / unshared (of 70) | INV3 shared / inverted bp | bridges chrV / window | largest LV=0 REF (POS) | paths spell input |
|---|---|---|---|---|---|---|
| base, default PAF | 0 | 0 / 62 / 8 | 735 / 0 | 2,124 / 105 | 170,402 (80,768) | 21 of 21 |
| fix, default PAF | 863,256 | 66 / 0 / 4 | 11,756 / 11,756 | 4,715 / 218 | 582,917 (16) | 21 of 21 |
| base, flank D 2 kb PAF | 0 | 0 / 59 / 11 | 673 / 0 | 1,769 / 1 | 7,511 (131,384) | 21 of 21 |
| fix, flank D 2 kb PAF | 782,393 | 66 / 0 / 4 | 10,317 / 10,317 | 3,804 / 27 | 7,511 (131,384) | 21 of 21 |
| base, no-rescue PAF | 0 | 0 / 56 / 14 | 679 / 0 | 1,768 / 7 | 7,511 (131,384) | 21 of 21 |
| fix, no-rescue PAF | 857,789 | 56 / 0 / 14 | 10,779 / 10,779 | 3,403 / 26 | 38,170 (455,806) | 21 of 21 |
| unsmoothed seqwish engine, default PAF (fg_seqwish) | 187,886 | 66 / 0 / 4 | | | | |
| PGGB | 117,251 | 27 / 1 / 42 | 15,560 / 15,560 | | 70,247 (386,134), the inversion | |

With the fix the smoothed graph keeps every inversion the unsmoothed seqwish graph has (66 of 70 SyRI INV calls inverted in both), and the paths still spell their input.
The fix also merges the false inverted records: bridge nodes double (2,124 to 4,715 with the default PAF), and with the default PAF the whole chromosome becomes one LV=0 site (582,917 bp, S288C vs YPS138, the 10 other samples missing). With flank D 2 kb the largest site stays 7,511 bp, so the fix needs the rescue rule of the previous section.
VCF (invvcf.py, invvcf.tsv: a record has an inverted allele if an ALT traversal steps a REF node in the opposite orientation). Over S288C 397,454-432,920 PGGB (vg deconstruct) writes one LV=0 record of 70,247 bp with an inverted allele, carried by CR85, IFO1802 and ZP591.
impg gfa2vcf and vg deconstruct -a agree on every fixed graph: 3,818 records (flank D 2 kb), none with an inverted allele, CR85 genotyped in 1,682 of them (base 67 of 2,898). The graph shares the inverted bp, but neither caller cuts a site at the inversion breakpoints, so the inversion appears as many small sites that CR85 traverses backwards (largest 1,596 bp), not as one inversion record. We have not found why PGGB's graph gives one 70 kb site and the fixed impg graph does not.
Correction: invgraph.py counted the newline in each node length (len of the S-line sequence field without strip), so path coordinates drifted by one base per node. We fixed it (rstrip) and re-ran it on the graphs of this section. With the fixed script the unsmoothed seqwish graph has 66 inverted INV calls, not 6 as written in the previous section, and the smoothed 32933b8 graphs still have 0 inverted (they have no reverse step), the shared and unshared counts of the previous section are not re-checked.

## Does PGGB lose inversions too, why the orientation fix doubles bridges, why no inversion record, and the full fix (2026-12-19, `35-invfix-build.sh`, `36-invfix-eval.sh`, `37-invfix-analysis.sh`, `pafcall.py`, `bridgeclass.py`, `walkruns.py`, `snarlwin.py`, results/invfix/)

Setup: octopus01, 32 threads, yeast12nd chrV (`chrV.fa.gz`, md5 0697a49b), the 70 SyRI INV calls of `truth.tsv`. We reran PGGB 0.7.4 with the Fig. 3 parameters (`pggb -n 12 -p 75`, same parameter hash d43b9fa as the Fig. 3 graph) to get its wfmash PAF and seqwish graph, which the Fig. 3 run did not keep. The rerun gives the same inversion record as the Fig. 3 graph (one LV=0 record, 70,247 bp at 386,134, inverted allele in CR85, IFO1802, ZP591).

PGGB does not lose inversions in smoothing, it loses them in wfmash (q1/*.pafcall.tsv). Per INV call we measured the bp covered by records between the two sequences that overlap the call on both sides, by strand.

| PGGB graph | INV inverted | forward | unshared | calls with a reverse record in the PAF | inverted among them |
|---|---|---|---|---|---|
| seqwish (before smoothxg) | 27 | 3 | 40 | 27 | 27 |
| final (rerun) | 27 | 3 | 40 | 27 | 27 |
| final (Fig. 3 graph) | 27 | 1 | 42 | 27 | 27 |

Every call with a reverse wfmash record is inverted in the seqwish graph and stays inverted after smoothxg (27 of 27): smoothxg orients each path range by its own majority of node orientation (smoothxg 9c62ae2 src/smooth.cpp:177-209, `rev_bp > fwd_bp` then reverse complement) and writes it back flipped (src/smooth.cpp:2600-2616), so a minority inverted path is not forced into the block orientation.
The 43 lost calls have no reverse record: for 27 the pair's one wfmash record runs forward through the inversion (e.g. AIC 425,914-433,269 vs AIS#1 404,186-411,539, 7,355 bp, 1 forward record covering both), 14 have no record of the pair over the call (e.g. CIH#2 chrV_7 117-427 vs AIS#1), 2 are covered by 8 bp. PGGB maps 5 kb segments, keeps one mapping per segment (`-n 1`) and blocks of at least 25 kb (`-l 25000`), and the wfmash PAF has 183 records. All 27 kept calls are the 35-37 kb CR85, IFO1802, ZP591 inversion (21 calls) and its 530 bp end piece (6 calls), so the 80% identity of that clade is not what loses inversions, their length is: the 43 lost calls are 309 to 7,786 bp on the first sequence of the call, and they include 1,616 to 2,362 bp inversions inside the CR85, IFO1802, ZP591 clade.

Why the orientation fix (fa697d1) doubles bridge nodes (bclass/, `bridgeclass.py`). For each bridge node of bridges.py we took the two steps with the extreme S288C positions and asked whether they step the node in the same or opposite orientation, whether two of its steps lie in one SyRI call (INV, INVTR or INVDP, 1 kb slack), and a two-sided span: each step gets the reference anchors before and after it in walk order, and a pair of steps counts only if all its anchors are more than 5 kb apart, so a path that walks an inversion backwards is not far from a forward path at the same place.

| graph | bridge nodes (bridges.py) | two-sided | chromosome ends (one end < 30 kb, other > 550 kb) | S288C 430-510 kb | other | opposite orientation |
|---|---|---|---|---|---|---|
| base (32933b8), default PAF | 2,124 | 1,634 | 469 | 1,225 | 430 | 0 |
| fix (fa697d1), default PAF | 4,715 | 3,353 | 1,934 | 1,750 | 1,031 | 2,354 |
| base, flank D 2 kb PAF | 1,769 | 1,223 | 434 | 1,170 | 165 | 0 |
| fix, flank D 2 kb PAF | 3,804 | 2,540 | 1,869 | 1,579 | 356 | 1,954 |
| full prototype (below) | 3,526 | 2,420 | 1,942 | 1,355 | 229 | 1,546 |
| PGGB | 409 | 61 | 0 | 257 | 152 | 10 |

The new bridges are repeat copies that the alignments join in opposite orientation and that the 32933b8 smoothing split apart (it aligned every range in path orientation, so a reverse-complement copy never merged). With the flank D 2 kb PAF, 1,435 of the 2,035 new bridge nodes join the two chromosome ends: the subtelomeric repeats point to the telomere at both ends, so the left copy is the reverse complement of the right copy. Example: node 121304 (20 bp, 15 steps), which S288C itself steps forward at 2,108 and reversed at 580,890, and AIS#2 steps forward at 2,210 and reversed at 573,838, 573,946, 580,645, 587,335 and 594,028 (bclass/fix_flank2k.tsv). The next 409 are Ty-sized copies at S288C 430-510 kb (S288C 443,830-449,440 and 498,516-504,127 align forward to each other, 5,611 bp at 96% identity, minimap2 asm20, and CIH and AIS carry inverted copies, SyRI INVTR/INVDP).
bridges.py is not fair to reverse steps at inversion breakpoints, but this explains only part of the doubling: the two-sided count drops 3,804 to 2,540 in the fixed graph and 1,769 to 1,223 in the base graph, so the fixed graph still has 2.1 times the bridges. PGGB has 409 (61 two-sided) because wfmash never aligns these short far copies.

Why no inversion record in the VCF (snarls/, sub/, walk/). In the fixed flank D 2 kb graph CR85 walks the inversion as one reverse run: CR85 376,406-427,928 steps S288C nodes from 437,790 down to 388,000 (13,615 bp shared, 37,907 bp CR85-only), with forward runs on both sides (walk/fix_flank2k.CR85.tsv, the base graph has 933 shared bp there). The graph is right, the snarl decomposition is not usable: vg snarls (vg 1.71.0) puts the inversion inside one top-level cyclic, unclassified snarl with boundaries at node 29820 (S288C 64,966) and node 147353 (S288C 386,507), whose children lie at S288C 0-65 kb and 386-583 kb, so its inside is the chromosome minus 65-386 kb and S288C never walks from one boundary to the other through it. vg deconstruct then skips the site (vg 4408045 src/deconstructor.cpp:752-759, "no reference traversal") and writes its children, 2,447 LV=0 bubbles inside the inversion (impg gfa2vcf writes 2,448, we did not read the povu code). On the S288C 300-520 kb subgraph (odgi extract) the snarl ends at node 147353 and at node 209838, a 28 bp node of ABA, CIH#1 and CIH#2 in the 436-456 kb Ty region that S288C does not step, and vg deconstruct again writes no inverted allele (0 of 3,843 records).
PGGB's graph has the same kind of snarl (cyclic, unclassified) but with both boundaries on S288C, node 191324 (386,133) and node 219237 (456,380), so vg writes it as the 70,247 bp record. In both graphs the snarl also covers the 436-456 kb Ty region, so whether the callers can write the inversion depends on where the decomposition closes that cycle, not on how the inversion is encoded.

Full fix prototype (local branches, not pushed): impg proto/inv-full b983f53 = fa697d1 (POA in node orientation, as smoothxg) + Cargo patch to sweepga proto/inv-flank-rescue bedcec5 = 97606d0 + step 4b keeps a reverse record only if its centre lies within 2 kb (target axis) of the diagonal of a forward anchor that flanks it on the query (`INVERSION_FLANK_MAX_DEVIATION`, src/paf_filter.rs). Graph with defaults (no `--paf-file`), `--deterministic`, 68 s (eval.log).

| run | final PAF records | INV inverted (of 70) | bridges chrV / window | largest LV=0 REF (POS) | inverted-allele records over S288C 397,454-432,920 (gfa2vcf / vg -a) | paths spell input |
|---|---|---|---|---|---|---|
| base 32933b8, default | 7,054 | 0 | 2,124 / 105 | 170,402 (80,768) | 0 / 0 | 21 of 21 |
| fix fa697d1, flank D 2 kb PAF | 6,592 | 66 | 3,804 / 27 | 7,511 (131,384) | 0 / 0 | 21 of 21 |
| full prototype, default | 6,512 | 66 | 3,526 / 0 | 108,235 (386,530), the inversion | 1 / 1 | 21 of 21 |
| PGGB | | 27 | 409 / | 70,247 (386,134), the inversion | 1 (vg) | |

The sweepga rule gives 6,512 records, all in the default PAF, 6,509 of them in the Python flank D 2 kb PAF (83 only in the Python PAF, 3 only in sweepga's), because sweepga uses its scaffold anchors and drops the records that step 5 rescued next to the removed inverted anchors.
The full prototype keeps 66 of 70 INV calls inverted (PGGB 27), removes the 170 kb site and all bridges in the 80,768-251,170 window, and both callers write the 37 kb inversion as one LV=0 record of 108,235 bp (386,530-494,764) with an inverted allele in CR85, IFO1802, ZP591 and also ABA, AIS and CBS432, because the site also covers the 436-494 kb Ty region. With the Python flank PAF (83 records more) the same binary logic gives no inversion record (previous section), so the record depends on the snarl decomposition. We did not run the strict comparison against PGGB and minimap2: vcfwave took 11.6 h on a 170 kb site, and the full graph has a 108 kb one.

## The two inversion PRs, measured (2026-12-19, `38-invpr-build.sh`, `39-invpr-eval.sh`, `40-invpr-golden.sh`, `41-invpr-rescued.sh`, results/invpr/)

We opened pangenome/sweepga#72 (head 3fa8497 for the runs, b38db7f adds only the golden checksum: step 4b keeps a rescued reverse record only within 2 kb of a flanking forward anchor's diagonal) and pangenome/impg#457 (head caca330: smoothing POAs each path range in node orientation and flips reverse ranges back, as smoothxg). We built four impg binaries from GitHub commits on octopus01: main (impg a7afac0 + sweepga 97606d0), A (impg a7afac0 + sweepga 3fa8497, Cargo.toml rev changed for the build only), B (impg caca330 + sweepga 97606d0), AB (impg caca330 + sweepga 3fa8497). Each ran `impg graph --deterministic -t 32` once on yeast12nd chrV (md5 0697a49b), one run at a time.

| run | INV inverted (of 70) | bridges chrV / window 80,768-251,170 | largest LV=0 (POS) | inverted-allele records over S288C 397,454-432,920 | paths spell input | wall s | peak RSS kB | GFA md5 |
|---|---|---|---|---|---|---|---|---|
| main | 0 | 2,124 / 105 | 170,402 (80,768) | 0 | 21 of 21 | 78.19 | 3,051,304 | a17835e2 |
| A | 0 | 1,516 / 0 | 108,235 (386,530) | 0 | 21 of 21 | 66.64 | 3,105,824 | 61b774c5 |
| B | 66 | 4,715 / 218 | 582,917 (16) | 1 (16+582,917, YPS138) | 21 of 21 | 69.20 | 3,003,336 | 43cdf8df |
| AB | 66 | 3,526 / 0 | 108,235 (386,530) | 1 (386,530+108,235, CR85, IFO1802, ZP591, ABA, AIS, CBS432) | 21 of 21 | 68.72 | 2,954,384 | 6086fd2f |

AB reproduces the full prototype of the previous section (66 of 70, 3,526 / 0, the 108,235 bp inversion record, 243,346 segments). main reproduces the GFA md5 of impg#456 (a17835e2). B alone makes the largest site the whole chromosome (582,917 bp from POS 16), so impg#457 needs sweepga#72. A alone removes the 170 kb site, but its largest site is 108,235 bp at 386,530 (the previous section's Python flank PAF with 32933b8 gave 7,511 bp), the same span as AB, without an inverted allele.
Of the 495 records that step 4b adds back on main, A keeps 36: all 8 SyRI `inv`, 2 of 40 `invtr`, 26 of 447 `none` (rescued.tsv).
Unit tests (logs/): the sweepga test passes on #72 and fails on main (the 4.5 kb off-diagonal copy is kept), the impg test passes on #457 and fails on main (the inverted path is forward on its own nodes). On sweepga's golden input (`data/scerevisiae8.fa.gz`) main reproduces the committed checksum b47e6175, and #72 drops 220 reverse records and adds none (16,248 to 16,028 records, checksum 5afa8ab0, golden.diff.tsv).
Wall times are single runs: main ran first (78 s), the other three took 67-69 s, so we do not read the 10 s as a difference.

## The 108,235 bp LV=0 site of impg 69a9964 and the lost CR85, IFO1802, ZP591 calls (2026-12-19, `42-site108k-wave.sh`, `43-site108k-graph.sh`, `44-site108k-eval.sh`, `45-site108k-trim.sh`, `cutleak.py`, `snarlspan.py`, `refmulti.py`, `pafsite.py`, `paftrim.py`, `unusedlinks.py`, results/site108k/)

Problem: with impg 69a9964 the Fig. 3 chrV VCF has one LV=0 record of 108,235 bp (S288C 386,530-494,764), and impg recall against minimap2 drops in it.
Example: in S288C 450-500 kb CR85#0 has 2,922 minimap2 calls inside the evaluated bp; impg 32933b8 finds 2,920, impg 69a9964 finds 0 (the CR85 SNV G>A at 485,004 among them).
Setup: octopus07, the fig3-69a9964 and fig3-32933b8 graphs and VCFs, the kept PAF of invpr run AB (6,512 records; rebuilding it with impg 69a9964 gives the same GFA, md5 6086fd2f), vg 1.71.0, vcfwave b6f022c.
`44-site108k-eval.sh` repeats the strict evaluation (LV=0 records, vcfwave `-p 0,19,39,3,39,3`, `bcftools norm`, rtg vcfeval per haplotype, ti) on the LV=0 records that overlap S288C 380-500 kb and the fig3-69a9964 all3.bed bp of each haplotype there; on 69a9964 it reproduces the Fig. 3 counts (CR85 450-500 kb: 0 TP, 2,922 FN).

Why the calls are lost: vcfwave keeps the three inverted alleles whole.
Before it aligns an ALT, vcfwave compares 17-mer sketches of the ALT with REF and with reverse-complement REF; if the ALT is closer to the reverse REF it sets INV=YES and writes the allele unchanged, without WFA (vcflib b6f022c src/vcf-wfa.cpp:95-124).
The CR85, IFO1802 and ZP591 alleles (96,344, 96,872, 96,712 bp against the 108,235 bp REF) get INV=YES, so their strict VCFs hold one 108 kb record and rtg matches none of their calls in the site; the other 6 alleles are decomposed (vcfwave on this one record: 31 min 35 s, 39.4 GB, 19,330 records).
CIH has no allele in the record (GT `.`: no CIH contig crosses the site), so CIH#1 and CIH#2 lose their calls too.
PGGB's 70,247 bp record (386,134-456,380) gets INV=YES for the same three alleles, so PGGB also misses CR85 430-450 kb (0 of 167), but its site ends at 456,380 and PGGB finds all 2,922 CR85 calls in 450-500 kb.

Why the site runs to 494,764 although SyRI ends the inversion at 432,920: `cutleak.py` removes the two boundary nodes of a candidate site 386,530-RIGHT and searches the graph from the inside; it reports the first reference node outside the site that it reaches.

| RIGHT (S288C) | first node outside reached | how |
|---|---|---|
| 433,000-437,000 | 20904 at 437,789 | CR85, IFO1802, ZP591 leave S288C at 386,529 and walk the inversion backwards from S288C 436,058 down to 387,748 (walkruns.py), then rejoin at 437,789 |
| 438,000-449,000 | 332 at 449,510 and 455,097 | through CBS432 nodes to node 330, which S288C steps at 436,465, 449,508, 455,095 and 493,698 |
| 450,000-493,000 | 701 at 493,649 and 493,986 | through CBS432 nodes, nodes S288C steps at 449.2 and 454.8 kb (142, 145, 150), then at 436.18 and 493.98 kb (153, 5066) |
| 494,000, 494,700 | 120276 at 494,035, 119938 at 494,765 | CR85, IFO1802, ZP591 nodes between S288C 493,150 and 494,765 |
| 494,764 | none: separated, 42,723 nodes inside | |

The inverted alignments reach beyond the SyRI call: the kept PAF has 478 reverse records of CR85, IFO1802 or ZP591 in their 350-520 kb, and the CR85-S288C ones cover S288C 387,455-438,078 (19 records, identity 0.70-0.85), the last CR85 376,119-376,675 to S288C 437,521-438,078 (564 bp, 0.824).
The nodes S288C steps twice are copies of a 330 bp repeat (minimap2 asm20 of S288C 493,649-493,990 against S288C chrV: 436,178-436,511, 455,140-455,453, 493,652-493,985, and 62,369, 135,839, 431,745). Node 701 (CTATT, which S288C steps in reverse) is the 5 bp AATAG on both sides of the 493.7 kb copy: ABA 448,394-486,500 aligns to S288C 455,565-493,653 and ABA 486,495-490,748 to S288C 493,985-498,258, so 5 ABA bases align to both sides (AIS#1, AIS#2, CIH#1, CIH#2 records do the same).
All 331,239 links of the graph are used by a path (`unusedlinks.py`), so the leaks are path walks.

Alignments, smoothing or decomposition (`snarlspan.py`: smallest vg snarl with both boundaries on S288C that contains 397,453-432,920; `refmulti.py`: nodes S288C steps more than once with a step in 430-500 kb):

| graph | snarl span (boundary positions) | S288C multi-step nodes in 430-500 kb |
|---|---|---|
| impg 69a9964 (Fig. 3, = invpr AB) | 386,508-494,769 | 1,138 (5,283 bp) |
| AB PAF, seqwish only (no smoothing) | 386,508-494,868 | 285 (4,197 bp) |
| AB PAF, seqwish only, `--repeat-max 1` | 386,508-494,868 | 1 (2 bp) |
| default pipeline, `--repeat-max 1` | 386,508-494,763 | 1,083 |
| invpr A (sweepga#72 without impg#457) | 386,508-494,769 | 864 |
| invpr main (= 32933b8) | none: 386,530-494,764 leaks through CBS432 node 187618 (488 bp) to S288C 503,911 | 1,149 |
| PGGB -p 75 (Fig. 3) | 386,134-456,381 | 34 (270 bp) |

So the span comes from the alignments and seqwish, not from smoothing or from the callers: the seqwish-only graph has it, invpr A (no impg#457) has it with the same allele lengths (CR85 96,344 bp), and vg and povu agree to the boundary nodes (gfa2vcf 386,530+108,235, vg 386,508-494,769 with the 22 bp and 5 bp boundary nodes).
Smoothing adds S288C self-merges (285 to 1,138; 1 to 1,083 with `--repeat-max 1`) but does not move the boundaries; even without any S288C self-merge the repeat copies are joined through the other strains (seqwish-only `--repeat-max 1`: the leak at 450 kb runs through CBS432 nodes to S288C 443,837 and then AIS to 493,767).
In impg 32933b8 the same region has no snarl with S288C boundaries, so gfa2vcf writes its children: 8,031 LV=0 records overlap 380-500 kb, the largest REF 1,253 bp, which is why 32933b8 found the calls.
In PGGB the leaks stop at S288C 455,807 (cutleak: 441-456 kb leak through CBS432, CIH, AIC and AIS nodes to node 218904 at 455,807, and 456,380 separates), and S288C steps 34 nodes more than once in 430-500 kb against 1,138 in impg.
Trimming the overlapping ends of records of one pair (`paftrim.py`, 550 records trimmed by at most 50 bp, or 817 trimmed with no limit) leaves the site at 108,235 and 108,331 bp, and recall unchanged; LV=0 records over 5 kb are the same four in all three VCFs (131,384+7,511, 386,530+108,2xx, 498,245+7,021, 559,648+6,105 or 6,216). The "LV=0 REF > 5 kb" line of the 45 logs is empty because of a filter bug fixed after the runs (checked by hand).

Recall in S288C 380-500 kb (rtg ti, TP/(TP+FN) on the same bp; all 11 = all evaluated haplotypes summed):

| run | CR85#0 | IFO1802#0 | ZP591#0 | CIH#1 | CIH#2 | all 11 | precision CR85, IFO1802, ZP591 |
|---|---|---|---|---|---|---|---|
| 32933b8, LV=0 | 0.9828 (3,831/3,898) | 0.9828 (3,650/3,714) | 0.9837 (4,040/4,107) | 0.9591 | 0.9767 | 0.9272 (32,403/34,949) | 0.9994, 0.9990, 0.9994 |
| 69a9964, LV=0 (Fig. 3) | 0.2057 (802/3,898) | 0.2181 (810/3,714) | 0.1953 (802/4,107) | 0.0895 | 0.1137 | 0.7095 (24,796/34,949) | 0.9887, 0.9972, 0.9887 |
| 69a9964, LV=0, vcfwave `-I 1000000000` (no inversion check) | 0.9982 (3,891/3,898) | 1.0000 (3,714/3,714) | 0.9983 (4,100/4,107) | 0.0895 | 0.1137 | 0.9753 (34,087/34,949) | 0.9975, 0.9990, 0.9973 |
| 69a9964, LV=0 > 10 kb replaced by its LV=1 records | 0.9974 (3,888/3,898) | 0.9995 (3,712/3,714) | 0.9976 (4,097/4,107) | 0.9728 | 0.9690 | 0.9941 (34,744/34,949) | 0.9957, 0.9971, 0.9959 |
| 69a9964 graph from the PAF trimmed by at most 50 bp, LV=0 | 0.2057 | 0.2181 | 0.1953 | | | 0.7095 | |

The minimap2 calls have no bp inside the inversion (CR85: 0 calls in S288C 397,453-432,920), so no mode is evaluated there: CR85 gets 1 record there by default, 88 with `-I 1000000000` (36 SNVs, indels up to 6,178 bp), 3,952 with the LV=1 records (3,200 SNVs from the inverted traversal), and 57 with 32933b8.
vcfwave on the 108 kb record alone: default 31 min 35 s, 39.4 GB, 19,330 records; `-I 1000000000` 1 h 28 min, 65.6 GB, 35,107 records (`42-site108k-wave.sh`).
The LV=1 replacement lowers recall where vcfwave of the whole allele did better (ABA 0.9784 to 0.9469, CBS432 0.9992 to 0.9922, AIS#1 1.0000 to 0.9840) and is the only mode that recovers CIH; `-I 1000000000` changes only the three inverted alleles.

Fix options, cheapest first:
1. Evaluation: vcfwave `-I 1000000000` in 01-normalize.sh for both tools (measured above: CR85, IFO1802, ZP591 0.9982, 1.0000, 0.9983 in 380-500 kb; costs about 1 h and 26 GB more on this record; for PGGB we expect CR85 430-450 kb back, not run).
2. Evaluation: replace LV=0 records over 10 kb by their LV=1 records (measured: 0.9974, 0.9995, 0.9976, CIH 0.97; writes inverted-allele SNVs inside the inversion).
3. impg gfa2vcf: write the children of a site whose REF exceeds a cap or that has an inverted traversal (povu change, expected as option 2; not done).
4. Graph: stop the 330 bp repeat copies at 436, 449, 455 and 493.7 kb from joining (needs a sweepga or seqwish change; `--repeat-max 1` and record-end trimming did not move the boundary, measured above).

## vcflib b6f022c against b118a9b on Fig. 3d and y176 (2026-12-21, `46-vcflib-fig3d.sh`, `47-y176-vcfwave.sh`, results/vcflib-ab/)

We rebuilt vcflib b6f022c with `11-build-vcflib.sh` on octopus07 (/moosefs/guarracino/tmp/impg-paper/vcflib-ab/vcflib-b6f022c, md5 2e7ea6f40d8d) and ran the Fig. 3d strict step (impg 69a9964 chrV, PGGB -p 75, vcfbub -l 0 -a 10000, vcfwave -t 24 -p 0,19,39,3,39,3) once with the guix vcfwave b118a9b and once with b6f022c, one after the other on octopus07.
Both builds give the same calls: impg 196,686 vcfwave records and 198,278 strict records, PGGB 167,581 and 170,428, same md5 of CHROM, POS, REF, ALT and genotypes (results/vcflib-ab/fig3d/calls.md5.tsv), and strict.tsv is identical between the two builds and to experiments/figures/data/yeast12nd/graph/chrV/strict/strict.tsv, so Fig. 3d does not change.
vcfwave cost, b118a9b to b6f022c: impg 151.6 s, 0.22 GB to 119.1 s, 1.48 GB; PGGB 167.5 s, 0.22 GB to 238.8 s, 1.89 GB (peak RSS in kB / 10^6).
y176: impg 9d150ec chrV graph of 170 haplotypes (260 contigs) on lambda01, 32 threads: 1,485 s, 18.6 GB, 635,492 nodes; gfa2vcf 92,691 records, 38,023 at LV=0 (longest allele 352,960 bp, at most 157 ALTs); vcfbub -l 0 -a 10000 keeps 41,218 (longest allele 7,198 bp). `47-y176-vcfwave.sh` runs both builds on both inputs on octopus07 (cap 300 GB, limit 180 min each); octopus07 was shared with other jobs (load log in octopus07:/scratch/guarracino/tmp/impg-paper/vcflib-ab/y176/load.log), so wall times there are not clean.
y176 stopped (user 2026-12-21): b118a9b on the LV=0 input ran 9,811 s (13:58-16:41 CET) without finishing, peak RSS 8.90 GB, and we stopped all y176 runs (results/vcflib-ab/y176/runs.tsv, load.log: load up to 88.28 from other jobs); y176 files deleted. The measurement moves to sub48 chrV on octopus06 (`48-sub48-vcfwave.sh`, impg 9d150ec --deterministic, 24 threads).
