# syng-commands

Question: can `impg untangle`, `impg depth` and `impg similarity` take a SYNG index (`.syng`) as input, like `impg query`, and how do their results compare with the same commands on FastGA alignments?

Before (impg main 58263f5, 2026-12-11), all three exited 1 with `Unsupported alignment format` on a `.syng` (experiments/refine-syng, `tables/reproduce.base.tsv` there).
The change adds an `ImpgIndex` adapter over the one-hop SYNG query of `impg query` (seeds, chains, edge realignment), `src/syng_one_hop.rs`:
- untangle (PR #414): each homolog is realigned to the span of the segment it covers with BiWFA between the chain's syncmer anchors (63 bp exact matches), which gives the CIGAR that untangle scores.
- depth (PR #418): a raw alignment record is a piece of a chain, realigned and cut at each indel of 63 bp or more; `-x --use-BFS` uses the SYNG transitive query, which now returns the hop that reached each homolog.
- similarity: the homologs of the one-hop query (and of the transitive query with `-x`) give the sequences that similarity compares.

All runs are on lambda01 in `/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/syng-commands` (W), built with `yeast235/ci-tmp/env.sh`; scripts are copied to `W/scripts`.
Inputs: the SYNG index of the 7 S. cerevisiae haplotypes of yeast12 (`syng/yeast12-cer/yeast12-cer.syng`, 5 samples ABA, AIC, AIS, CIH, S288C) with the FastGA all-vs-all PAF of yeast12 (`align/yeast12/fastga/none/paf`) restricted to the same haplotypes, and the introgression control panel (ctl, 21 haplotypes, `ci-tmp/introgression-ctl`) with its SYNG index (`W/syng/ctl/ctl.syng`, 13.98 s, 478,568 kB) and its hs11 PAF (FastGA with haplotype seeds and `--num-mappings 1:1`, the paper's alignment for introgression).
Every SYNG query uses `--syng-max-chain-gap 30000`, as every SYNG query of the paper.

## Scripts, in run order

| script | what it does |
|---|---|
| `config.sh` | paths, `--syng-max-chain-gap 30000`, threads and cores (set from the idle cores at run time) |
| `00-build.sh` | builds a branch from a git bundle, in a copy of the refine-syng clone of main |
| `01-ctl-syng.sh` | SYNG index of the ctl panel |
| `02-test.sh` | rustfmt on the changed files, the SYNG integration tests, the unit tests of the touched modules, clippy (no warning in a changed file) |
| `03-untangle.sh` | untangle `-w 100 -n 0` of the 4 Alpechin queries on the ctl SYNG index, then the paper call rule and the run scores against the strict and the D'Angiolo-marker truth (scripts of experiments/introgression) |
| `04-untangle-diff.py` | false call bp of SYNG and hs11, interior and within 30 kb of a contig end, and the largest stretches each calls alone |
| `05-depth.sh`, `05-depth-compare.py` | depth over the 17 S288C#0 chromosomes, SYNG and PAF, per-base agreement |
| `06-similarity.sh`, `06-similarity-compare.py` | similarity `--gfa-engine poa -d 100` on the 20 regions of experiments/refine-syng, SYNG and PAF |
| `07-untangle-auto.sh` | untangle `-w auto -m 1k -n 5` of the 17 S288C#0 chromosomes, SYNG and PAF |
| `08-transitive-same.sh` | `impg query -x` on SYNG, main against the branch (must be identical), then depth `-x --use-BFS` and similarity `-x` |
| `09-untangle-time.sh` | untangle of each Alpechin query on hs11 and on SYNG back to back on the same cores; both outputs must equal the earlier runs |
| `10-untangle-windows.py` | the call-rule inputs per window of the runs SYNG misses, for both inputs |
| `11-untangle-perseq.sh` | SYNG untangle of one query, one sequence at a time |
| `12-similarity-perregion.sh` | similarity one region at a time, SYNG and PAF: intervals and bp fed to the POA, longest interval, time and peak memory |
| `13-gap-prof.sh` | depth and untangle `-w auto` over S288C#0#chrIII with a profiling build (local branch prof/gap-timing, never pushed) that logs each WFA gap, then time per gap class |

## Which homologs SYNG reports: two rules, fixed before scoring (2026-12-12)

Problem: SYNG returns homologs that an aligner does not, and they make every downstream command slow and big.
Example 1: the 22,047 bp query ASP3 (S288C#0#chrXII:464,291-486,338) gets a 148,377 bp homolog in AIS#1, because its chain hops along a tandem array with a 9.08 kb period (one 2 kb window of the query hits 31 copies in AIS#1). The FastGA PAF gives 2,533 bp.
Example 2: the query LEU2 (S288C#0#chrIII:91,467-102,883) gets 282 homologs, 262 of them on other chromosomes, all hit by its first 5 kb. The FastGA PAF gives 7, all on chrIII.

Rule 1, colinearity (one chain is one alignment). A chain may bridge an anchor-free stretch up to its chain gap G, the value SYNG already uses to join anchors (`min(max(query length + slop, 3 x budget, 63), --syng-max-chain-gap)`). So a chain cannot explain more net insertion or deletion than one such gap: along the chain, the diagonal (homolog position minus query position, mirrored on the reverse strand) must stay within G of the diagonal where the chain piece starts. We split the chain at the anchor that leaves this band, and each piece is a chain of its own, filtered by the existing minimum anchor count. G is not a new parameter.

Rule 2, one copy per haplotype (orthology). In one haplotype (PanSN `sample#haplotype`), a query base has one orthologous copy, the one with the most exact-match support. Chains to the same haplotype compete on the query axis, across all its sequences, with SweepGA's query-axis plane sweep (the wfmash algorithm, one mapping kept per position, the existing overlap threshold 0.95), scored by the bases its anchors cover. A chain that is best at no query position is dropped. A copy that covers query bases no better chain covers stays, so a paralog is kept where the orthologous copy is missing.

Expected losses, to measure and report: Rule 2 removes true extra copies in one haplotype (tandem and segmental duplications, CNV alleles), and Rule 1 splits homologs that carry net indels larger than G.

References not built by SYNG, all scored with both numbers: the FastGA PAF on the 20 regions (intervals, bp, bp overlap), untangle on the ctl panel against the published D'Angiolo intervals (`introgression-ctl/opt/published/intervals_hom.tsv`, scorer `33-runscore.py`, call rule (a) of `49-rule-a.py` and the hs11 rule), genotype refine on the gene regions (SYNG against PAF), and the costs (similarity ASP3 memory, LEU2 time, depth and `-w auto` on chrIII).

## Rule 2 failed on the holdout, Rule 2s (synteny) replaces it, fixed before scoring (2026-12-12)

Rule 2 (best exact-match support per haplotype) removed 93-95% of the SYNG-only paralogs, but on the 111 complex gene regions it created 68 intervals that FastGA aligns and SYNG no longer reports (343,004 bp). Example: at BCL1 it replaced the syntenic chrXIV copy by a Ty copy on another chromosome in 5 haplotypes, because a query that contains a repeat shares more exact matches with a repeat copy elsewhere than with its own flanks. The user decided to ship Rule 1 alone (impg PR #425) and to replace Rule 2 with a synteny rule.

Rule 2s, synteny. A copy is orthologous when it lies on the target sequence and diagonal that carry the query's flanking anchors. For each haplotype other than the query's own:
1. The syntenic sequence is the target sequence and strand whose chains reach furthest toward both ends of the query: the widest query extent, from the smallest to the largest query position of an anchor on it (ties: more exact-match bp).
2. Its flanking chains are the chain that holds its smallest query anchor and the chain that holds its largest. A chain on that sequence and strand is syntenic when its diagonal lies within G (Rule 1's band, the chain gap) of a flanking chain's diagonal. Tandem copies on the same sequence off those diagonals are not syntenic.
3. Every syntenic chain is kept. The other chains have no syntenic support: a chain whose query span is covered by syntenic chains (more than 0.95 of it, the overlap threshold of Rule 2) is dropped, and the rest compete among themselves with Rule 2's query-axis plane sweep (one copy per query position, scored by exact-match bp). So a paralog is kept only where the syntenic copy is missing, one per query position.
In the query's own haplotype the copy in place is the query itself, not a homolog, so that haplotype has no ortholog to prefer and its other copies are all kept.

Pass criterion (user, 2026-12-12): against both alignments (FastGA 1:1 and wfmash), Rule 1 + Rule 2s must add no PAF-only interval relative to Rule 1 alone, on the complex and all gene regions (holdout), and it should reduce SYNG-only intervals.

## Rule 2c, chain 1:1, replaces Rule 2s before it was scored (coordinator and user, 2026-12-12)

Rule 2s above was never scored. The coordinator asked for one definition shared with the SweepGA chain 1:1 that the user approved for FastGA (experiments/hapseeds README, impg-paper 57ae355), so SYNG and FastGA keep the same copies. Rule 2c:
- Chain: anchors between the query sequence and one target sequence, same strand, increasing on both, with gaps of at most 50 kb on each (SweepGA `--scaffold-jump` default) and a span of at least 10 kb (`--scaffold-mass` default). For SYNG we build these chains on the query region extended by 50 kb on each side (clipped to the sequence), so that a copy is judged by its syntenic block, not only by the query bases: a chain member within the region has its neighbour within 50 kb by definition.
- Competition: per target haplotype (PanSN `sample#haplotype`), the chains compete 1:1 on both axes across all its sequences with SweepGA's `plane_sweep_both` (one per query position, one per target position, overlap threshold 0.5, the `--scaffold-overlap` default), scored as SweepGA does: identity x ln(query span), identity = exact-match bp of the anchors / query span. Target positions of different sequences never overlap.
- A homolog that the query returns (Rule 1 chain in the region) is kept when it shares an anchor with a winning chain, dropped when it overlaps a winning chain on the query axis or on the target axis without being part of it (any overlap), and kept as today when no winning chain overlaps it.
- Own haplotype: the same 1:1 applies; the query's own copy in place always counts as a winning chain.
Difference from SweepGA, by design: the unit is one query region (plus its 50 kb flanks), not the whole genome pair, because SYNG answers queries; a copy that wins only outside the extended region is not seen.
Pass criterion unchanged: no PAF-only interval added against FastGA 1:1 and wfmash relative to Rule 1 alone, on the complex and all gene regions; fewer SYNG-only intervals.

## Rule 2c(A): own haplotype exempt (user, 2026-12-12), fixed before scoring

Rule 2c failed the holdout (complex: PAF-only 95 to 136 against FastGA 1:1; all: 604 to 679). 16 of the 41 new PAF-only intervals on complex were other copies in the query's own haplotype S288C#0, which FastGA 1:1 reports. The user chose (A): within the query's own haplotype all other copies are kept, because the copy in place is the query itself, not an ortholog to choose among copies; Rule 2c applies unchanged to every other haplotype. Measured on the same 20, 111 complex and 1,053 all regions against FastGA 1:1, wfmash, and the SweepGA chain 1:1 PAF (yeast12ch) when it exists. The 25 other new PAF-only intervals (subtelomeric families) are diagnosed, not tuned: syntenic chain span, whether the contig end cuts the 50 kb flank, and the paralog chain that won.

## Rule 2c(A), membership by containment (implementation fix, coordinator, 2026-12-12), noted before rescoring

The chain-end diagnosis (`19-chain-ends.sh`) found 11 of the 25 new PAF-only cases where the syntenic chain won but the region homolog was dropped: we tested membership in a winning chain by a shared anchor, and the extended-region chaining can pick other anchor blocks inside repeats (FLO11 in AIC: winner AIC#0#chrIX:324,714-424,624 contains the homolog AIC#0#chrIX:376,294-385,577 but shares no anchor). The definition says every member of the winning chain is kept, so membership is now containment: same target sequence and strand, inside the winning chain's query span and target span. No threshold changes. Rescored on the same holdouts against FastGA 1:1 and wfmash.

The first containment build (c2b) replaced the shared-anchor test instead of adding to it, so a homolog that shares anchors with a winning chain but reaches past its span was dropped (CUP1 in AIC: the homolog AIC#0#chrVIII:201,404-219,788 split into PAF-only pieces; PAF-only on the 20 regions rose from 20 to 53). Membership is now either test: a shared anchor, or containment. Rescored as c2c.

## Decision on Rule 2 (user, 2026-12-12): stop at Rule 1, Rule 2 tried and not shipped

We tried Rule 2 in four forms and none passed the holdout criterion (no new PAF-only interval on the 111 complex and 1,053 all gene regions). The prototypes stay on the unpushed branch proto/stack, with no PR.

PAF-only intervals against FastGA 1:1 [wfmash], per variant (Rule 1 alone is the shipped baseline):

| variant | 20 regions | 111 complex | 1,053 all |
|---|---|---|---|
| Rule 1 alone | 20 [0] | 95 (183,186 bp) [33] | 604 (1,290,732 bp) [79] |
| Rule 2 best support | 22 | 163 (526,190 bp) [89] | 684 [150] |
| Rule 2c chain 1:1 | 20 [0] | 136 (458,835 bp) [61] | 679 (1,691,491 bp) [134] |
| Rule 2c(A) own haplotype exempt | 20 [0] | 120 (329,161 bp) [61] | 649 (1,553,494 bp) [134] |
| Rule 2c(A), shared anchor or containment | 20 [0] | 114 (298,722 bp) [57] | 641 (1,519,615 bp) [129] |

SYNG-only intervals on another chromosome against FastGA 1:1: Rule 1 alone 8,060 (complex) and 11,164 (all), Rule 2c 847 and 970, Rule 2c(A) 2,677 and 3,561, Rule 2c(A) with containment 2,680 and 3,564.

Of the 25 new PAF-only cases of Rule 2c outside S288C#0 on complex, 14 sit where a contig end cuts the 50 kb flank, so the syntenic copy has no 10 kb chain or loses the competition (`19-chain-ends.sh`, `tables/chain-ends.diagnosis.tsv`); containment brought back 6 of the other 11.

Cost: Rule 2c runs a second seed query on the region plus 50 kb on each side, so untangle on the control panel took 1,059.63 s and 0.54 GB for one haplotype (AHL-0), against 12.7-13.6 s with Rule 1, about 80 times more. We stopped the published-truth runs of Rule 2c after that haplotype, so Rule 2c has no published-truth score.

## Limitation under Rule 1: paralog cost

Without Rule 2, SYNG reports every paralog copy that chains colinearly. Similarity on the 20 regions with the final stack (#425 + depth + similarity) gives 80,810 pairs in 2:47 and 78.8 GB, against 1,291 pairs in 0:57 and 51.5 GB from the FastGA PAF. Depth over all of S288C agrees with the PAF on 11,529,421 of 12,242,942 bp (0.9417) in 1:58 and 5.2 GB.

## -w auto cut points through the SYNG anchors (PR #429)

Number moved: wall time of `untangle -w auto -m 1k -n 5` of S288C#0#chrIII on the SYNG index (tuned case), with all 17 S288C#0 chromosomes as holdout (`20-auto-anchors.sh`, 16 threads). Profile of main 8590983 on chrIII: cut points 1/2 (one-hop query of 210 target sequences, no CIGAR) 14.59 s, cut points 2/2 (realigning 484 records to project the target cuts) 15.85 s, scoring 3.01 s. We replaced only the realignment of step 2/2 with a CIGAR built from the chain anchors (new `ImpgIndex::query_placement`).

| case | before | after | cut points 2/2 | rank-1 haplotype same as before | agreement with FastGA PAF, before / after |
|---|---|---|---|---|---|
| chrIII (tuned) | 34.51 s, 2.39 GB | 18.85 s, 0.63 GB | 15.85 s / 1.22 s | 326,563 of 341,580 bp (0.9560) | 0.4721 / 0.4812 |
| 17 chromosomes (holdout) | 1:32.04, 6.93 GB | 0:53.53, 3.37 GB | 41.85 s / 3.80 s | 11,773,636 of 12,242,942 bp (0.9617) | 0.5588 / 0.5585 |

On the holdout, 809 of the 983 new cut points lie within 100 bp of a cut point before (647 at the same position). The remaining time is step 1/2 (12-15 s), whose one-hop queries of whole target sequences return 26,784 records of which 26,334 go to non-query sequences.

### #429 on the published truth (`21-auto-truth.sh`, untangle -w auto -m 1k -n 0, same rules as `16-untangle-published.sh` and the introgression AIS scoring)

| build | D'Angiolo rule (a): found, recall, false interior + end bp | D'Angiolo hs11 rule | AIS rule (a), donors Sp,Sk |
|---|---|---|---|
| main (realigned placement) | 181/300, 0.6965, 356,045 + 389,538 | 190/300, 0.7955, 549,123 + 414,847 | 3 of 3, 0.9978, 433,025 + 67,561 |
| #429 (anchor placement) | 181/300, 0.6973, 354,098 + 386,046 | 191/300, 0.8025, 571,817 + 408,896 | 3 of 3, 0.9978, 413,696 + 56,522 |

With -w auto both builds find far fewer published intervals than -w 100 (288/300 rule (a) and 293/300 hs11 rule with Rule 1, `16-untangle-published.sh`).

Placement of the projected target cuts, anchor CIGAR against realigned CIGAR, logged by the unpushed diagnostic branch diag/placement (`tables/auto-truth/placement.*.tsv`, columns query, target, target cut, anchor position, realigned position, reverse): chrIII 305 cuts, 160 differ, 54 by more than 100 bp, 14 by more than 1 kb; chrV 219 cuts, 119 differ, 47 by more than 100 bp, 3 by more than 1 kb. Both CIGARs come from the same records (484 on chrIII, 389 on chrV). The largest differences sit in long anchor-free gaps: AIS#2#chrVII:28,535 lands at chrIII 165,397 with the anchors and 194,441 realigned (29,044 bp apart).

### syng-rs as a dependency (2026-12-18, AndreaGuarracino/syng-rs#1, pangenome/impg#452)
impg main cab6e47 vs syng-rs branch b393b42 (built on tux09, run on tux05 cores 48-79 in the ubuntu2404 container, -t 32, work dir tux05:/scratch/guarracino/tmp/impg-paper/syngrs, script compare.sh): 25 of 25 output files byte-identical (12 syng index files of yeast12-cer and its 16 chrV contigs, partition BED, map pack and GAF of 8,594,580 ERR8603840 reads, genotype-infer calls and mosaic), time and RSS per step at most 0.71 s and 5.0 MB apart; cargo test --release 1049 passed, 0 failed; CI green on Linux x86, Linux arm and macOS.
