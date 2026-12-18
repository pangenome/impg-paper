# povu LV=0: why the outermost site spans almost all of chrV with 176 haplotypes

Problem: on the 176-haplotype S. cerevisiae chrV graph built by impg, `impg gfa2vcf` (povu b9ac5d6) writes one outermost (LV=0) site over S288C 61,677-582,827 (REF 521,151 bp), while S288C plus BY4742 gives at most 1,098 bp and yeast12 94,844 bp.
Example: the fragment contig CLL#2#chrV_1 (47,353 bp) matches S288C 23,777-62,590 and then, through its last 8.4 kb (a repeat), matches S288C 443,968-449,522; povu turns that jump into one site of 381 kb, and every site it crosses is merged into it.

## What povu does (povu-rs/src/native_gfa.rs at b9ac5d6, the code `impg gfa2vcf` runs: impg 4c9ab4f src/lib.rs `gfa_to_vcf_string` calls `NativeGfa::to_vcf_document`)

1. `collinear_matches`: for every path, the longest common subsequence of its steps and the S288C steps (sparse LCS, every matched step counts 1, with no cost for skipping reference or path steps).
2. `candidate_sites`: every pair of consecutive matches whose steps between them differ is a candidate site (reference start step, reference end step).
3. `laminar_sites`: two candidates that cross (one starts inside the other and ends after it) are replaced by their union, until none cross.
4. `site_nesting`: LV = number of sites that enclose a site; LV=0 = no site encloses it.

So one S288C step is a boundary between LV=0 sites only if no candidate of any path strictly contains it, and one long candidate pulls every site it crosses into one union.
With one non-reference path no two candidates cross (they are consecutive windows of one chain), which is why S288C plus BY4742 has no merged sites (longest 1,098 bp).

## Method

`probe/` (lv0probe, Rust) copies `collinear_matches` and writes every candidate of every path with S288C and path coordinates (`01-probe.sh`); `analyze.py` ports `laminar_sites` and the LV=0 rule and rebuilds the sites.
Check: the rebuilt sites equal the VCF on all three graphs (y176 control 116,442 sites and 1,753 LV=0, y176 repeat-max-1 1,353 LV=0, yeast12 65,512 and 25,438 LV=0; LV=0 IDs only in VCF 0, only rebuilt 0).
`analyze.py` also rebuilds the LV=0 sites after dropping candidates longer than a threshold (`*.drop_long.tsv`); lv0probe with `LV0_BLOCKS=1` writes the block structure of one path's chain (`results/blocks.*.tsv`).
Graphs: lambda01:/scratch/guarracino/tmp/impg-paper/y176-hubs/{y176,yeast12}/fix-graphs/{control,repeat-max-1}/impg.gfa and their impg.vcf (impg 4c9ab4f, experiments/y176-hubs). Work dir lambda01:/scratch/guarracino/tmp/impg-paper/povu-lv0/.

## Result 1: a few dozen single-path candidates span 50 to 380 kb, and the union spreads them (results/*.base.drop_long.tsv)

| graph | candidates | longest candidate | longest LV=0, all candidates | drop > 100 kb | drop > 50 kb | drop > 20 kb |
|---|---|---|---|---|---|---|
| y176 control | 1,021,991 | 380,325 bp (CLL#2#chrV_6) | 521,152 bp | 521,152 (17 dropped) | 298,344 (45 dropped, 26 paths) | 75,195 (90 dropped, 36 paths) |
| y176 repeat-max-1 | 1,008,814 | | 521,417 | 521,417 (21) | 298,284 (34) | 87,162 (77) |
| yeast12 control | 164,637 | 38,536 bp | 94,849 | 94,849 (0) | 94,849 (0) | 30,863 (10) |

(Lengths here are from start-node to end-node first base, 1 bp more than the VCF REF of a SUB record.)
Inside the 521-kb site, 251,402 of 258,161 S288C steps lie strictly inside candidates of at least 10 paths; the whole S288C path has only 1,810 steps that no candidate contains.
40 of the 45 candidates over 50 kb have at most 31 bp of path sequence between their two matches: the path "deletes" 50-380 kb.

## Result 2: the long candidates are path stretches matched to a far repeat copy (results/blocks.*.tsv)

We split each path's chain into blocks where the S288C skip and the path skip between consecutive matches differ by more than 1,000 bp.
Three kinds:

- Staircase: BAF#1#chrV_2 (136,410 bp) matches its first 112 bp, all on 1-bp nodes that S288C visits 4 to 358 times (node 6273: 358), at S288C 62,191, 136,077, 138,534, 177,155, 249,125, 250,257 and 431,725 (blocks of 1-9 matches, 0 bp on nodes S288C visits once); its first block with sequence on S288C-unique nodes starts at 453,666.
- Repeat at a fragment end: CLL#2#chrV_1 matches S288C 23,777-62,590 (38,413 matched bp, 38,232 on unique nodes), then its last 5.6 kb at 443,968-449,522 (1,556 matched bp, 0 on unique nodes); ASN#2#chrV_1, AKR#1#chrV_1 and ADM#2#chrV_1 end the same way at 443,968 or 498,529 (blocks with 0 to 403 unique bp of 1,429 to 4,846).
- Repeat inside a full chromosome: CLL#1#chrV (605,850 bp) is collinear to S288C 354,592, then 3 consecutive 1-bp steps on nodes 6273 (358 S288C visits), 413110 (216) and 664781 (26) are matched at 354,024, 354,592 and 431,725, and a 5.5-kb repeat block at 443,968.

So the cause is in `collinear_matches`: it maximizes the number of matched steps, and a matched step costs nothing however far it is from the previous one, so a few bp of repeat at a path end, or 1-bp nodes shared by many repeat copies, are matched hundreds of kb away; each such jump is a candidate site, and `laminar_sites` merges every site it crosses into it.
The 1-bp hubs of experiments/y176-hubs make it worse (more far copies of each node) but are not needed: in the repeat-max-1 graph (S288C visits no node more than 28 times) the same Ty/LTR blocks place path ends far away, longest 521,417 bp.
yeast12 has the same artifact on a smaller scale: CIH#1#chrV_2, CIH#2#chrV_5 and CIH#2#chrV_6 jump 455,397 to 493,933 (38.5 kb, 0 path bp) through blocks of 19 and 105 matched bp.

Minimal real cases (`04-minimal.sh`, subgraphs of the y176 control graph, results/minimal.summary.tsv): S288C + BY4742 gives longest LV=0 1,098 bp; adding CLL#2#chrV_1 gives 295,888 bp; adding BAF#1#chrV_2 181,313 bp; adding CLL#2#chrV_1, BAF#1#chrV_2 and AIF#2#chrV (5 paths) 476,707 bp.
Minimal synthetic case: the test `native_gfa_to_vcf_skips_far_placed_path_ends` (3 nodes, 2 paths): H ends on a 10-bp node after skipping a 5,000-bp reference node; b9ac5d6 writes a 5-kb site, the fix writes none.

## Result 3: the fix (povu worktree /home/guarracino/git/povu-lv0, branch fix/lv0-chromosome-wide, commits 87bde53, ffd4f70, 21698f2, pangenome/povu#38)

`placed_blocks` after `collinear_matches`, used for both site discovery and genotyping: cut the chain into blocks where the skips differ by more than 1,000 bp, then keep the chain of blocks with the best score, matched bp minus, per join, 100 bp plus 0.05 per bp of skip difference (O(blocks²) DP per path).
A block is kept when it matches more sequence than the deletion it implies costs, so a 10-bp path end after a 5-kb skip goes, a 1,000-bp one stays.
We chose the rule with the probe prototype (`02-islands.sh`, results/islands.grid*.tsv): dropping blocks below 50-1,000 matched bp left 477,605 bp; dropping blocks with less than 50% bp on S288C-unique nodes left 441,282 bp; the DP with 0.01 per bp left 477,605 bp, with 0.02 to 0.1 per bp and 0, 100 or 1,000 bp per join 186,035 bp on y176 and 69,917 bp on yeast12 in every combination.
povu-rs tests: 15 of 15 native VCF tests and 12 of 12 library tests pass; the new test fails on b9ac5d6.

`03-fix-test.sh` (driver/ = `NativeGfa::parse`, `to_vcf_document`, as impg gfa2vcf; base driver output equals the impg VCF on all three graphs), results/fix-test.summary.tsv:

| graph | records base / fix | LV=0 base / fix | longest LV=0 REF base | longest LV=0 REF fix | time base / fix |
|---|---|---|---|---|---|
| y176 control | 116,442 / 116,320 | 1,753 / 15,038 | 521,151 bp (61,677-582,827) | 186,033 bp (353,248-539,280) | 91.4 / 89.1 s |
| y176 repeat-max-1 | 108,836 / 108,735 | 1,353 / 11,923 | 521,415 bp (61,677-583,091) | 186,009 bp (353,209-539,217) | 75.4 / 90.9 s |
| yeast12 control | 65,512 / 65,361 | 25,438 / 28,746 | 94,844 bp (410,422-505,265) | 69,895 bp (386,530-456,424) | 4.4 / 4.4 s |

## Result 4: what still holds the 186-kb site (results/y176-control.fix.long20k.ngaps.tsv, `ngaps.py`)

With the fix, 12 candidates span more than 20 kb; the 186-kb site is the union of:

- AIF#2#chrV 373,339 to 539,026 (165,684 bp of S288C), with 5,000 path bp between, all N: a scaffold gap (5 nodes of 500 to 1,200 N). The AIF#2 chrV scaffold is 432,013 bp. This is an assembly join, not sequence evidence of a deletion.
- CLL#1#chrV 354,592 to 449,555 (94,962 bp of S288C against 106,825 path bp, 0 N): a large region that does not align collinearly.
- CFC#0#chrV 354,915 to 443,647 (88,731 bp, 17 path bp, 0 N): a deletion; the CFC chrV path is 490,384 bp, 92,708 bp shorter than S288C.
- CR85, IFO1802 and ZP591 386,538 to 438,950 (52,409 bp against 52,471 to 52,840 path bp): divergent sequence (these three share less than half their steps with S288C, experiments/indel-concordance).
- ASN#2#chrV_4 449,496 to 498,529 (49,032 bp, 31 path bp), whose last 5.7-kb block is again a repeat block (kept because its matched bp exceed the join cost of about 2,550).

Dropping the 25 candidates whose path stretch contains N, on top of the fix, gives longest LV=0 152,195 bp (353,246-505,441, results/y176-control.fix-noN.drop_long.tsv); dropping also all candidates over 50 kb gives 75,195 bp.
So after the fix the outermost site is S288C 353-539 kb, a region where several strains carry 50-166-kb events (one of them a scaffold gap); povu's definition puts every haplotype's allele there in one site.

## Result 5: yeast12 record changes (`diffvcf.py`, results/fix-test.yeast12-control.nonest.diff.tsv)

Whole lines: 12,335 base-only and 12,184 fix-only of 65,512 / 65,361, nearly all because LV and PS change when the 94-kb site splits.
Without LV and PS: 245 base-only and 94 fix-only records; 65,267 identical.
285 candidates of 15 paths are only in base (124 of CIH#2#chrV_7, 33 IFO1802, 22 CIH#2#chrV_5, 20 CIH#1#chrV_2, ...; 41 over 1 kb, the longest the three CIH 38.5-kb jumps), 7 only in fix (the unions that replace them, e.g. CR85, IFO1802, ZP591 386,508-438,950 instead of two adjacent windows).
234 of 245 and 83 of 94 changed records overlap the span of a changed candidate; of all 339 changed records, 239 lie at S288C 380-510 kb, 99 within 20 kb of a chromosome end and 1 at 20-30 kb.
The other 11 + 11 lie at 582,908-583,026 and differ only in IFO1802's genotype (0 in base, missing in fix): IFO1802's last block (171 matched bp, S288C 582,900-583,092) follows its previous kept block with a skip difference of about 1,740 bp (cost about 187 bp), so the fix drops it. This is the rule as designed, and the one loss we found: a short real path end after a large indel becomes missing.
CIH#2#chrV_7: its block at S288C 498,516-500,499 (1,142 matched bp, 25 on unique nodes) after a 23.7-kb jump from its main block (S288C 455,801-474,781) is dropped, which removes 99 records at 490-500 kb that only it carried.

## Result 6: option to treat N gaps as missing data (povu 21698f2, `NativeGfa::with_n_gaps_as_missing`, off by default)

With the option on, a path stretch made only of N between two matches is no candidate site, and that path's allele is missing in every site that spans it.
`05-ngaps-test.sh`, results/ngaps-test.summary.tsv (pr = PR head 87bde53):

| graph | records pr / off / on | LV=0 pr / off / on | longest LV=0 REF on |
|---|---|---|---|
| y176 control | 116,320 / 116,320 / 116,324 | 15,038 / 15,038 / 17,250 | 152,193 bp (353,248-505,440), probe prediction 152,195 (353,246-505,441) |
| yeast12 control | 65,361 / 65,361 / 65,361 | 28,746 / 28,746 / 28,746 | 69,895 bp (386,530-456,424) |

Option off is byte-identical to the PR head on both graphs; on yeast12 option on is byte-identical too (no N gap changes a site).

## Commands (on lambda01)

```
P=/scratch/guarracino/tmp/impg-paper/povu-lv0; G=/scratch/guarracino/tmp/impg-paper/y176-hubs
(cd $P/src/probe && CARGO_TARGET_DIR=$P/target-probe cargo build --release)
$P/src/01-probe.sh $G/y176/fix-graphs/control $P/runs/y176-control      # also repeat-max-1, yeast12/control
TAG=2 GRID="1000:0:0:10 1000:0:0:50 1000:0:0:100 100:0:0:50" $P/src/02-islands.sh   # D:W:F:A[:G]
LV0_BLOCKS=1 LV0_D=1000 $P/target-probe/release/lv0probe $G/y176/fix-graphs/control/impg.gfa S288C#0#chrV 'CLL#2#chrV_1'
$P/src/03-fix-test.sh    # needs $P/povu-base (git archive b9ac5d6) and $P/povu-fix (rsync of the worktree)
$P/src/04-minimal.sh
$P/src/05-ngaps-test.sh  # needs $P/povu-pr (git archive 87bde53) and $P/povu-ngaps (rsync of the worktree)
$P/src/06-impg-bump.sh   # needs $P/impg-main (e0d46fc) and $P/impg-pr (cc31763), git clones with submodules
$P/src/07-topo-test.sh v3   # needs $P/povu-pr38 (git archive b7e7f06) and $P/povu-topo (rsync of /home/guarracino/git/povu-wt-topo)
python3 $P/src/07-vgonly.py runs/topo-test-v3/y176-control.topo.vcf runs/vg/y176-control.vcf runs/topo-test-v3/y176-control.vgonly.tsv
$P/src/08-timing.sh
$P/src/09-walk-test.sh v1 topo walk   # needs $P/povu-topo and $P/povu-walk (rsync of /home/guarracino/git/povu-wt-walk); v2 both (walk + anchor patch), v3 memory
python3 $P/src/10-cpp-compare.py runs/cpp/yeast12-control.cpp.vcf runs/walk-test-v1/yeast12-control.walk.vcf runs/vg/yeast12-control.vcf
python3 $P/src/11-indel-pos.py runs/walk-test-v2/y176-control.both.vcf runs/vg/y176-control.vcf y176
python3 $P/src/diffvcf.py runs/fix-test/yeast12-control.{base,fix}.vcf runs/yeast12-control/cands.tsv runs/islands/yeast12-control.D1000.W0.F0.A50.G100/cands.tsv runs/fix-test/yeast12-control.nonest ignore
python3 $P/src/ngaps.py $G/y176/fix-graphs/control/impg.gfa runs/islands/y176-control.D1000.W0.F0.A50.G100/cands.tsv 20000
cd $P/povu-fix/povu-rs && cargo test --no-default-features --test native_gfa_vcf_tests --lib
```

## Result 7: vg deconstruct on the same y176 control graph

vg 1.72.0, `vg deconstruct -p S288C_chrV -a -t 32` (S288C#0#chrV renamed to S288C_chrV in the GFA so vg loads it as a reference path, since PanSN names load as haplotypes): 91.6 s, 1.89 GB peak, 89,189 records, 49,527 LV=0, longest LV=0 REF 13,234 bp (265,998-279,231). povu b9ac5d6 on the same graph: 116,442 records, 1,753 LV=0, longest 521,151 bp, 11.4 GB peak. Output in lambda01:/scratch/guarracino/tmp/impg-paper/povu-lv0/runs/vg-deconstruct/.

## Result 8: impg with povu b7e7f06 and `gfa2vcf --n-gaps-as-missing` (pangenome/impg#445)

Branch deps/povu-b7e7f06-ngaps (cc31763, worktree /home/guarracino/git/impg-wt-povu-ngaps): povu pinned to b7e7f06 (#38 merged into fast-native-flubble-decomposition) and a `--n-gaps-as-missing` flag for `impg gfa2vcf`, off by default.
`06-impg-bump.sh`, results/impg-bump.summary.tsv, `impg gfa2vcf -r S288C#0#chrV`:

| graph | records main / off / on | LV=0 main / off / on | longest LV=0 REF main / off / on |
|---|---|---|---|
| yeast12 control | 65,512 / 65,361 / 65,361 | 25,438 / 28,746 / 28,746 | 94,844 / 69,895 / 69,895 bp |
| y176 control | 116,442 / 116,320 / 116,324 | 1,753 / 15,038 / 17,250 | 521,151 / 186,033 / 152,193 bp |

Records without LV and PS, yeast12: 245 only in main, 94 only in the PR (as Result 5); y176: 3,115 and 2,993.
The PR VCFs (off and on) have the same body as the povu driver VCFs of Result 6 on both graphs.

## Result 9: sites from the graph structure (povu branch feat/native-vcf-topological-sites, ff4f1fc, pangenome/povu#39)

Problem: povu finds sites from each path's matches to S288C, so one far-placed match makes a site of hundreds of kb; vg deconstruct takes sites from the graph (snarls) and gets at most 13,234 bp on y176.
What povu has: the C++ core (src/povu/algorithms/flubbles.cpp) computes flubbles from cycle-equivalence classes of a DFS spanning tree of the bi-edged graph, with every tip joined to one dummy vertex; povu main adds only Lean proofs and C++ instrumentation of that algorithm (docs/lean4-proof/flubble_linear_status.md); povu-rs has a port of the last step only (`detect_flubble_stack`, given the classes).
We ported the class computation to Rust (`segment_classes` in povu-rs/src/native_gfa.rs) with two changes, so impg keeps a C++-free build:
- Classes: two edges are cycle equivalent if they have the same set of brackets (back edges spanning them, Johnson, Pearson and Pingali 1994). We give each back edge a random 128-bit label and each tree edge the XOR of the labels below it, in one iterative DFS (O(V+E)). Segments in no cycle (bridges) form the top-level chain.
- Tips: we do not join tips to a dummy vertex, because a fragment end inside a bubble would then split the bubble (reasoning, not measured), and we do not close the reference into a cycle, as vg (attempt v1 closed it, v2 did not: same records on both graphs, 59,930 on yeast12 and 87,726 on y176).
- Sites: consecutive S288C steps of the same class, skipping a pair whose end segment the reference visited before its start segment (a wrap around a repeat). Without this rule (v1, v2), such pairs, merged by `laminar_sites`, gave 6 nested sites of 579-582 kb on yeast12 (34 LV=0 records) and a 582,246-bp LV=0 site on y176 (47 LV=0 records); with it (v3), the numbers below.
- Each path is still genotyped inside each site from its placed collinear matches; LV and PS count written records only, as vg.

`07-topo-test.sh v3`, results/topo-test.summary.tsv, compared with vg deconstruct 1.72.0 `-a` on the same GFA (S288C renamed S288C_chrV); time and peak memory are medians of 3 runs on cores 0-31 (`08-timing.sh`, results/timing.summary.tsv, load 7 to 20):

| graph | | records | LV=0 | longest LV=0 REF | longest REF any level | time | peak RSS |
|---|---|---|---|---|---|---|---|
| y176 control | povu b7e7f06 | 116,320 | 15,038 | 186,033 bp | 186,033 bp | 74.8 s | 11.4 GB |
| y176 control | topological | 87,513 | 48,257 | 13,233 bp (265,999) | 13,233 bp | 53.4 s | 9.8 GB |
| y176 control | vg | 89,189 | 49,527 | 13,234 bp (265,998) | 13,234 bp | 62.6 s | 1.9 GB |
| yeast12 control | povu b7e7f06 | 65,361 | 28,746 | 69,895 bp | 69,895 bp | 3.8 s | 0.8 GB |
| yeast12 control | topological | 59,911 | 23,790 | 170,337 bp (80,833) | 170,337 bp | 3.8 s | 0.7 GB |
| yeast12 control | vg | 60,292 | 24,133 | 170,338 bp (80,832) | 170,338 bp | 8.6 s | 0.5 GB |

Shared site boundaries (`07-compare.py`, ID >start>end with orientation normalized): y176, all 87,207 topological sites are vg sites (vg 88,660), and all 47,993 topological LV=0 sites are vg LV=0 sites (vg 49,077); yeast12, 59,870 of 59,871 sites and 23,773 of 23,773 LV=0 sites are shared (vg 60,197 and 24,065). povu b7e7f06 shares 86,296 of 113,812 sites with vg on y176.
The longest LV=0 site is the same in both tools; the 1-bp difference is the anchor base (povu writes a SUB without it).
vg records whose site we do not write (`07-vgonly.py`, results/topo-test.*.vgonly.tsv): y176 1,494 (1,119 LV=0), 736 of them with no ALT carrier (AC=0 for every ALT); yeast12 361 (325 LV=0), 33 with AC=0.
The ones with a carrier are genotyping differences, not site differences: at S288C 442,903-442,978 we write the same sites as vg, but with AN=122 against 136 in vg, so the single carrier of the SNV at 442,938 (vg >7477>7480) is missing in povu and the site has no ALT.
povu-rs tests: 16 of 16 native VCF tests and 12 of 12 library tests pass; one test changes, the shared-boundary case, where vg 1.72.0 writes one record (>1>3 on the same graph with nodes renumbered from 1, runs/tiny/) and so do we now.

## Result 10: where the Rust native VCF differs from povu C++ (povu b3a3588)

Problem: `impg gfa2vcf` runs only the Rust path (povu-rs/src/native_gfa.rs), and we wanted to know where it departs from `povu gfa2vcf` (C++: decompose, then call).
Example: on yeast12 control, C++ writes 79,860 records with 12,584 IDs on more than one record, Rust 60,188 records with unique IDs, vg deconstruct 60,292 (`10-cpp-compare.py`, results/cpp-compare.yeast12-control.tsv, C++ built from b3a3588, `povu gfa2vcf -P S288C --stdout`, 7.8 s, 0.78 GB).
Sites agree: 59,554 of the 59,611 C++ flubbles (its ES field) are vg sites and 59,516 are Rust sites.
We read both code bases (a subagent read them, we checked items 1, 2, 4 and 14 in the C++ source). Differences that change the VCF:

1. Records: C++ calls only the lowest reference-anchored flubbles (src/ita/variation/color.cpp:104-163) and splits each into pairwise minimal contexts between the reference and each haplotype (overlay.cpp:109-149, 424-528), so contexts overlap and share IDs. Rust writes one record per site with an ALT, enclosing sites included (native_gfa.rs flubble_calls).
2. Variant type: C++ calls INS or DEL by comparing node counts of the two walks (allele.hpp:462-475), Rust only when one interior is empty.
3. Mixed types: C++ writes up to three records (INS, SUB, DEL) with the same ID, Rust one SUB record anchored on the last base.
4. INS/DEL anchor: C++ and vg use the last base of the start node (allele.hpp:161-209), Rust used the whole start node. Fixed in Result 12.
5. Genotypes: C++ uses each path's first lap through the region, Rust used collinear matches. Rust now walks, as vg (Result 11).
6. Ploidy: C++ and vg give one GT field per PanSN haplotype (refs.hpp:333-412), Rust one per path, so a haplotype split in 6 contigs gets 6 fields.
7. Reference: C++ uses every path matching the prefix, with one contig each, Rust only the first match.
8. Inversions: Rust writes a single SUBR record for the whole path and nothing else when one path is the exact reverse of the reference (native_gfa.rs `try_hairpin_call`), C++ writes SUBR records per inverted context (sne.cpp).
9. TANGLED: C++ sets it when a path visits a boundary twice (allele.hpp:853), Rust always writes F and gives repeated reference passes `_2`, `_3` IDs.
10. LV, PS, ES: C++ LV is the flubble tree depth over all flubbles (pvst.hpp:808-836) and it has no PS, Rust counts written sites, as vg.
11. ALT order, AF format (C++ `{:.1f}`, vcf.hpp:310-332), record order and header also differ.

Rust-only steps: `laminar_sites`, `try_hairpin_call`, `n_gaps_as_missing`, `_n` pass IDs, PS.

## Result 11: genotypes from path walks (povu branch fix/native-vcf-walk-genotypes, 35a8371, pangenome/povu#40)

Problem: povu read each path's allele from its collinear matches to S288C, so a path that crosses a site but whose matches skip it was missing (S288C 442,938: AN 122 in povu, 136 in vg, the only carrier missing).
We now walk each path from every step on the site's start node to its end node, forward or backward, stopping at nodes next to the site outside it (vg `PathTraversalFinder`, traversal_finder.cpp:893-990 at v1.72.0). A path with walks of two different alleles is missing (a vg conflict with ploidy 1). When the reference passes a site more than once, each walk goes to the pass with the highest Jaccard of node context within 10 kb (vg `-c 10000`). We removed the collinear matching and `placed_blocks`.
`09-walk-test.sh v1 topo walk`, results/walk-test.v1.summary.tsv, genotypes compared per PanSN haplotype on the sites both tools write once (`09-gtcompare.py`: a haplotype's povu allele is the one non-missing allele of its paths, alleles compared as node walks):

| graph | | records | LV=0 | same GT, all haplotypes | same ALT carriers | vg-only records with an ALT carrier | time | peak RSS |
|---|---|---|---|---|---|---|---|---|
| yeast12 control | b3a3588 | 59,911 | 23,790 | 59,111 of 59,810 | 59,374 | 328 | 5.5 s | 0.76 GB |
| yeast12 control | walk | 60,188 | 24,066 | 59,847 of 60,017 | 59,865 | 54 | 5.0 s | 0.80 GB |
| y176 control | b3a3588 | 87,513 | 48,257 | 80,155 of 86,850 | 84,538 | 758 | 77.1 s | 9.9 GB |
| y176 control | walk | 88,222 | 48,926 | 86,125 of 87,425 | 86,434 | 93 | 64.2 s | 10.1 GB |
| y176 control | vg 1.72.0 | 89,189 | 49,527 | | | | 116.2 s | 1.9 GB |

Longest LV=0 REF is unchanged (13,233 bp at 265,999 on y176, 170,337 bp at 80,833 on yeast12), and every site we write is a vg site (y176 87,798 of 87,798).
At S288C 442,938 we now write the site with AN 138 (one field per path, S288C included) and its carrier.
Of the 93 y176 vg-only records with a carrier, 36 lie in the first 20 kb and 20 after 560 kb. They are sites we do not find (site finding, not genotyping), e.g. vg >605033>605036 at 535,310.
Tests: 16 of 16 pass. The repeated-bubble test now puts 10 kb between the two passes (vg 1.72.0 on the old 7-node graph writes both samples as conflicts, runs/tiny-walk/), and the far-placed path end is now genotyped.

## Result 12: INS/DEL anchored on one base (fix/native-vcf-indel-anchor, pangenome/povu#41)

Problem: an insertion of G after node CAA was written REF=CAA ALT=CAAG at the node start, vg and C++ write REF=A ALT=AG two bases later.
INS/DEL records with the same POS and REF as vg on the same site ID (`11-indel-pos.py`, results/indel-pos.tsv): yeast12 545 before, 2,531 after, of 2,531; y176 1,050 before, 3,274 after, of 3,274. Records and genotypes are unchanged (results/walk-test.v2.summary.tsv). One test added.

## Result 13: peak memory (fix/native-vcf-memory, stacked on #40, pangenome/povu#42)

We measured memory after each stage on y176 (`driver-mem/main.rs`, results/mem-stages.*.tsv): reading the GFA text 0.39 GB, parsing 3.7 GB (one `String` per path step, 45.8 M steps), `to_vcf_document` 7.96 GB, `to_vcf_string` 9.73 GB.
We keep genotypes only for sites with an ALT, as one vector per sample, and render records one at a time: 7.08 and 7.23 GB at the last two stages, output byte-identical.
`povu-vcf` on y176: peak 10.1 to 7.6 GB, time 63.7-67.7 s to 68.8-72.2 s (3 runs each, interleaved, load 88 to 136). vg uses 1.9 GB. Going lower needs other public types (`Step` with an integer segment, `GenotypeColumn` without a sample name per record), which impg also uses.
