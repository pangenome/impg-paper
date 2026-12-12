# refine-syng

Question: can `impg refine` take a SYNG index (`.syng`) as input, like `impg query`, and how do its refined boundaries and spanning-haplotype counts compare with refine on the FastGA alignments?

`impg refine` moves the two edges of a region outward, in steps (`--extension-step`, default 1 kb) up to a maximum (`--max-extension`, default 50% of the region length), and keeps the window where the most haplotypes span both edges (`--pansn-mode haplotype`; a haplotype spans when one of its homologs covers at least `--span-bp`, default 1 kb, inside each edge).
Before the change, refine on a `.syng` exited 1 with `Unsupported alignment format` (impg main e2283cd1).
The change (impg branch `feat/refine-syng`) runs, for each candidate window, the one-hop SYNG query of `impg query` (seeds, chains, edge realignment) and records, for each homolog, the part of the window it covers: an edge of the window counts as reached when the realignment from the outermost syncmer anchor reaches it, which needs the edge within `--syng-extend-budget` (1 kb) of that anchor.

All runs are on lambda01 in `/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/refine-syng` (W); scripts are copied to `W/scripts`, and `tables/` here holds copies of the result tables.
Inputs: the SYNG index of the 7 S. cerevisiae haplotypes of yeast12 (`syng/yeast12-cer/yeast12-cer.syng`, built from `input/yeast12-cer.fa`) and the FastGA all-vs-all PAF of the 12 yeast12 haplotypes (`align/yeast12/fastga/none/paf`), restricted to the contigs of the same 7 haplotypes with `--subset-sequence-list` (`paf.cer`), and unrestricted (`paf.all`).

## Scripts, in run order

| script | what it does |
|---|---|
| `config.sh` | paths, builds, `--syng-max-chain-gap 30000` (as every SYNG query of the paper), `-d 10k` (as `05-region.sh`), 32 threads on cores 0-31 |
| `00-build.sh` | builds impg main e2283cd1 (`base`) and main plus `feat/refine-syng` (`fix`, from a git bundle) |
| `01-reproduce.sh` | refine, similarity, depth and untangle of one build on the SYNG index, CUP1 region `S288C#0#chrVIII:208042-238213`; exit code, wall time, stderr |
| `02-regions.py` | the 20 S288C#0 regions: the 5 candidate regions of `05-region.sh` (gene span plus 5 kb per side), their 5 gene spans (`.core`), and 10 genes placed on S288C#0 by exact match of the SGD R64 gene sequence, plus 5 kb per side |
| `03-compare.sh` | refine on the 20 regions: SYNG (`fix`), `paf.cer` and `paf.all` (`fix` and `base`, which must give identical outputs) |
| `compare.py` | joins the refine tables and support BEDs of two or more runs by region |
| `04-edges.sh` | refine without extension on each whole region, its first 2 kb and its last 2 kb, on SYNG and `paf.cer`, to find which edge a haplotype misses |
| `05-test.sh` | the branch's new test, the refine and syng_transitive unit tests, clippy (`05-test.sh merge` for the merge-rule branch, `05-test.sh joint` for the joint-search branch, with its toy PAF on both builds) |
| `06-merge.sh` | refine merge rule: impg main 58263f5 (`main`) vs main plus `fix/refine-merge-homolog-axis` (`merge`), on the 20 regions, SYNG (with `-d 10k` and with `--no-merge`), `paf.cer` and `paf.all` |
| `07-joint.sh` | refine edge search: impg main 06b0462 (`seq`, #414) vs main 6ac82b0 (`joint`, #415; first run: e05ef8f vs the branch cada6d7), on the 20 regions, SYNG, `paf.cer` and `paf.all`, 3 repeats each plus one debug run for the pair counts |
| `rebuild-rerun.sh` | rebuilds `seq` and `joint` at the commits of `config.sh` and re-runs `07-joint.sh` |
| `launch.sh` | runs a script in the background on lambda01, with its exit code in `logs/<name>.done` |

## Results (2026-12-11, impg main e2283cd1 and fix 7618b815)

Before: on the SYNG index, `refine` exits 1 (`ERROR impg] Unsupported alignment format: .../yeast12-cer.syng`), and exits 2 when given `--syng-max-chain-gap` (`unexpected argument`); `similarity`, `depth` and `untangle` exit 1 with the same `Unsupported alignment format` (`tables/reproduce.base.tsv`).
After: `refine` exits 0 on CUP1 (6 of 6 haplotypes span `S288C#0#chrVIII:208042-238213`, no extension, 0.94 s); `similarity`, `depth` and `untangle` still exit 1 (`tables/reproduce.fix.tsv`).
On the PAF, the fix build gives byte-identical refine tables and support BEDs to main (`paf.cer` and `paf.all`, `tables/compare.runs.tsv`).

Refine on the 20 regions (support = haplotypes other than S288C#0 that span both edges, at most 6; refined window with the left and right extension in bp; `tables/compare.tsv`):

| region | input region (S288C#0) | SYNG refined | SYNG support before → after | PAF refined | PAF support before → after |
|---|---|---|---|---|---|
| ACT1 | chrVI:49092-61032 | 48092-61032 (-1000, +0) | 2 → 5 | 49092-61032 (-0, +0) | 5 → 5 |
| ACT1.core | chrVI:54092-56032 | 54092-56032 (-0, +0) | 5 → 5 | 54092-56032 (-0, +0) | 6 → 6 |
| ASP3 | chrXII:464291-486338 | 464291-486338 (-0, +0) | 0 → 0 | 464291-486338 (-0, +0) | 0 → 0 |
| ASP3.core | chrXII:469291-481338 | 469291-481338 (-0, +0) | 0 → 0 | 469291-481338 (-0, +0) | 0 → 0 |
| CUP1 | chrVIII:208042-238213 | 208042-238213 (-0, +0) | 6 → 6 | 208042-238213 (-0, +0) | 6 → 6 |
| CUP1.core | chrVIII:213042-233213 | 212042-233213 (-1000, +0) | 5 → 6 | 212042-234213 (-1000, +1000) | 0 → 6 |
| ENA | chrIV:522366-551182 | 522366-551182 (-0, +0) | 6 → 6 | 522366-551182 (-0, +0) | 6 → 6 |
| ENA.core | chrIV:527366-546182 | 527366-546182 (-0, +0) | 6 → 6 | 527366-546182 (-0, +0) | 6 → 6 |
| MAL1 | chrVII:1065456-1083832 | 1064456-1086832 (-1000, +3000) | 0 → 2 | 1065456-1083832 (-0, +0) | 2 → 2 |
| MAL1.core | chrVII:1070456-1078832 | 1066456-1081832 (-4000, +3000) | 2 → 4 | 1067456-1078832 (-3000, +0) | 2 → 4 |
| URA3 | chrV:111300-122351 | 111300-122351 (-0, +0) | 6 → 6 | 111300-122351 (-0, +0) | 6 → 6 |
| HIS3 | chrXV:716953-727948 | 716953-727948 (-0, +0) | 6 → 6 | 716953-727948 (-0, +0) | 6 → 6 |
| LEU2 | chrIII:91467-102883 | 88467-102883 (-3000, +0) | 2 → 6 | 88467-102883 (-3000, +0) | 0 → 5 |
| TRP1 | chrIV:456596-467866 | 456596-467866 (-0, +0) | 6 → 6 | 456596-467866 (-0, +0) | 6 → 6 |
| ADE2 | chrXV:559429-571274 | 559429-571274 (-0, +0) | 6 → 6 | 559429-571274 (-0, +0) | 6 → 6 |
| GAL1 | chrII:274353-286786 | 274353-286786 (-0, +0) | 6 → 6 | 274353-286786 (-0, +0) | 6 → 6 |
| CDC28 | chrII:555309-566967 | 554309-566967 (-1000, +0) | 5 → 6 | 555309-566967 (-0, +0) | 6 → 6 |
| TDH3 | chrVII:877544-890293 | 877544-890293 (-0, +0) | 4 → 4 | 877544-890293 (-0, +0) | 4 → 4 |
| PGK1 | chrIII:137913-149493 | 132913-149493 (-5000, +0) | 5 → 6 | 137913-149493 (-0, +0) | 6 → 6 |
| ADH1 | chrXV:154483-166726 | 154483-167726 (-0, +1000) | 3 → 6 | 154483-166726 (-0, +0) | 6 → 6 |

Summary: the same refined window in 13 of 20 regions, the same support before refine in 12, the same support after refine in 18 (ACT1.core 5 vs 6, LEU2 6 vs 5).
SYNG refine took 5.08 s wall and 37.6 s CPU for the 20 regions, the PAF refine 0.05 s.

Why they differ (`04-edges.sh`, `tables/edges.haps.tsv`, and `impg query` on the edge windows):

1. SYNG misses an edge that the PAF covers (ACT1, CDC28, PGK1, ADH1 before refine). In the first 2 kb of ACT1, SYNG finds no homolog of ABA#0, AIC#0 and AIS#1; with `--syng-seed-walk-anchors 1` it finds all three (2002 bp each), so the default walk seed of 5 consecutive syncmers misses them. In the last 2 kb of ADH1, the SYNG homologs of AIC#0, AIS#1 and AIS#2 end 772 bp before the PAF projection of the edge (AIC#0 136935 vs 137707), and in CDC28 the AIC#0 homolog starts 451 bp after it (538356 vs 537905): the outermost anchor lies more than the 1 kb realignment budget from the edge. Refine then moves that edge by 1 kb and reaches the PAF support.
2. In PGK1, the CIH#2 homolog ends at 137843 for the input window and at 137958 (the PAF value) when the left edge moves 5 kb, with the right edge unchanged: the SYNG query of one edge depends on the window length (chain gap and minimum anchor count scale with it). I did not find which parameter causes it.
3. ACT1.core: AIS#2 spans in the PAF, not in SYNG; the FastGA identity of AIS#2 over ACT1 is 0.837 (`analysis/yeast12/region/haplotypes.tsv`), too low for exact 63 bp syncmers.
4. CUP1.core: the FastGA records of every haplotype stop at 213.7-214.8 kb and restart at 232.76 kb, with no record inside the CUP1 array, so no haplotype covers 1 kb inside the core edges (PAF 0); SYNG chains continue into the array (5). After 1 kb both reach 6.
5. Repeats with paralogs (LEU2 next to a Ty element, MAL1 subtelomeric): SYNG returns every copy, and refine merges pieces of the same contig that overlap on the region axis. So AIS#1 at LEU2 (input window) and ABA#0 at MAL1 (refined window) count only through paralog chains merged with the ortholog: with `--no-merge`, LEU2 support drops from 2 to 1 (AIC#0 alone, homolog 103059-114891) and MAL1 from 2 to 1 (AIC#0 alone). The support BED then reports merged ranges of 1.1 Mb (ABA#0#chrVII:3660-1109607) and 213 kb (AIS#1#chrIII:89421-302160). The refined LEU2 window (88467-102883) keeps 6 haplotypes with `--no-merge`, with orthologous ranges. The merge rule (overlap on either axis) is refine's own and also applies to PAF input; `impg query -d 10k` of the LEU2 region on the FastGA PAF (7 haplotypes) returns one chrIII homolog per haplotype, while on SYNG it returns 16 (AIS#2) to 48 (CIH#2) homologs per haplotype, on 9 to 39 contigs.

## Merge rule (2026-12-11, impg main 58263f5 and fix 9d5cc6e, merged as e05ef8f in pangenome/impg#412)

Problem: refine joined two pieces of the same homolog contig when they overlapped, or were within `-d`, on the region axis alone, however far apart they were on the homolog, so a paralog chain could join the ortholog and count the haplotype as spanning.
Example: at LEU2 (S288C#0#chrIII:91467-102883, `-d 10k`), main counts AIS#1 through a merged range AIS#1#chrIII:89421-302160 (213 kb).
The fix (impg branch `fix/refine-merge-homolog-axis`, one line in `should_merge` of `src/commands/refine.rs`) merges two pieces only when they overlap, or are within `-d`, on the homolog axis, the axis on which `impg query -d` merges.
The rule is shared by the PAF and the SYNG paths, and the PAF path had the same problem (below).
`06-merge.sh` writes `out/merge/` on lambda01; copies are in `tables/merge.*`.

Refine on the 20 regions, support before → after refine (`tables/merge.syng.tsv`, `tables/merge.main.paf.cer.tsv`, `tables/merge.merge.paf.cer.tsv`); the 17 regions not listed have identical outputs in main and fix, on SYNG and on the PAF:

| region | SYNG main | SYNG fix | SYNG `--no-merge` | PAF (paf.cer) main | PAF (paf.cer) fix |
|---|---|---|---|---|---|
| LEU2 | 2 → 6 | 1 → 6 | 1 → 6 | 0 → 5 | 0 → 5 |
| MAL1 | 0 → 2 (window 1064456-1086832) | 0 → 0 (no extension) | 0 → 0 | 2 → 2 | 1 → 1 |
| MAL1.core | 2 → 4 | 1 → 4 | 0 → 3 | 2 → 4 | 0 → 3 |

Widest support ranges (support BED): main SYNG ABA#0#chrVII:3660-1109607 (1,105,947 bp, MAL1), AIS#1#chrIII:89421-302160 (212,739 bp, LEU2), AIC#0#chrIII:2866-200598 (197,732 bp, LEU2); fix SYNG ABA#0#chrVII:1072415-1109054 (36,639 bp, MAL1.core), AIS#1#chrIII:89421-98216 at LEU2 (8,795 bp).
At LEU2 the fix drops AIS#1 before refine, as `--no-merge` does; the refined window (88467-102883) keeps 6 haplotypes, with orthologous ranges.
At MAL1, the fix gives support 1 (AIC#0) on main's refined window 1064456-1086832, as `--no-merge` does, but refine does not reach that window: it extends the left edge alone, then the right edge alone, and neither one-sided extension gains support.
SYNG with `--no-merge` gives identical outputs with main and fix.

PAF: `paf.cer` and `paf.all` change only at MAL1 and MAL1.core, where main counted ABA#0 and AIS#1 through two FastGA records that abut on S288C#0 at 1076381 and lie 21,249 bp (ABA#0#chrVII 938191-1082349 and 1103598-1111813) and 11,733 bp (AIS#1#chrVII 1053504-1056520 and 1068253-1073995) apart on the homolog, more than `-d 10k`.
`impg query -d 10k` of MAL1.core on the same PAF reports each as two ranges (ABA#0 1076425-1082349 and 1103598-1106052, AIS#1 1050801-1056520 and 1068253-1070705), so main's refine counted as one homolog what `impg query` with the same `-d` keeps as two.
Without extension, PAF MAL1.core support goes from 2 (ABA#0, AIS#1) to 0, and MAL1 from 2 (ABA#0, CIH#1) to 1 (CIH#1).

On SYNG, ABA#0 still spans the refined MAL1.core window with one range of 36,639 bp: `impg query -d 10k` returns ABA#0#chrVII:1072415-1109054 as one chain, `--no-merge` as two pieces 19,908 bp apart, because the SYNG chain gap grows with `-d` and the region length up to `--syng-max-chain-gap` 30000; refine's merge rule does not take part.

## Joint edge search (2026-12-11, impg main 06b0462 and 6ac82b0, pangenome/impg#415)

Problem: refine searched one edge at a time (left edge alone, then right edge with the best left fixed, then left again with the best right fixed), keeping a step only if it gained support, so it missed windows that need both edges moved.
Example: MAL1 (S288C#0#chrVII:1065456-1083832) on SYNG stayed at support 0 with no extension, while main before #412 counted 2 on the window extended 1 kb left and 3 kb right, and #412 counts 1 (AIC#0) on that window.
COSIGT (Genome Biology 27:286, 2026, Methods, "Region-of-interest extraction") describes refine as "iteratively expanding flanks (10 kb steps, up to 50% of locus length) and selecting coordinates where the most haplotypes span both edges"; it calls refine with `--extension-step 10000` and the default `--max-extension` 0.5 (`cosigt_smk/workflow/rules/refine.smk`).
The fix (impg branch `feat/refine-joint-flanks`, `src/commands/refine.rs`) evaluates every (left, right) pair of the same step grid, both sides up to the same maximum and clipped to the sequence ends, and keeps the pair with the most support, then the smallest total extension, then the smallest left extension.
Once a pair reaches the maximum possible support, pairs with a larger total extension are skipped, since they cannot win; the outputs of 3 repeats were byte-identical for every run.
Each pair is still one query of its own window, not a slice of one query on the widest window: on SYNG the query of a window depends on its length (chain gap and minimum anchor count scale with it, point 2 above) and an edge counts only when the realignment reaches it, and on the PAF the homolog coordinates of a record are clipped to the window and used by the merge rule of #412, so a slice of the widest query would not give the support of the window queried alone.

Refine on the 20 regions (`tables/joint.compare.syng.tsv`, `tables/joint.compare.paf.cer.tsv`, `tables/joint.compare.paf.all.tsv`): `paf.cer` and `paf.all` give byte-identical tables and support BEDs with seq and joint; SYNG changes in 2 regions, the other 18 are identical.
The first run (main e05ef8f vs the branch cada6d7, before #414 was merged; `out/joint-e05ef8f` on lambda01, `tables/joint.runs.e05ef8f.tsv`) gave byte-identical refine tables and support BEDs for all 6 runs, so #414 changes no refine output on these regions.

| region | input region (S288C#0) | SYNG seq window (left, right), support | SYNG joint window (left, right), support | why |
|---|---|---|---|---|
| MAL1 | chrVII:1065456-1083832 | 1065456-1083832 (-0, +0), 0 → 0 | 1064456-1085832 (-1000, +2000), 0 → 1 (AIC#0#chrVII:1045682-1065509) | needs both edges moved; 1 kb left and 2 kb right is the smallest total with support 1 |
| PGK1 | chrIII:137913-149493 | 132913-149493 (-5000, +0), 5 → 6 | 137913-150493 (-0, +1000), 5 → 6 | the left pass reached the maximum 6 at 5 kb and the search stopped there; 1 kb on the right alone also gives 6 |

Time for the 20 regions on lambda01, median of 3 repeats on cores 0-31 with `-t 32`, load average 228 to 290 on 256 cores during the runs (`tables/joint.runs.tsv`; the first run, at load 297 to 329, gave SYNG 7.58 s and 17.29 s wall, 37.93 s and 167.07 s user):

| input | seq wall s | joint wall s | seq user s | joint user s |
|---|---|---|---|---|
| SYNG | 4.69 | 11.19 | 33.38 | 178.49 |
| paf.cer | 0.02 | 0.02 | 0.05 | 0.09 |
| paf.all | 0.02 | 0.03 | 0.12 | 0.31 |

The joint search evaluated 603 of 828 (left, right) pairs on SYNG (564 in the first run: which pairs start before another pair reaches the maximum depends on thread timing, so the count varies between runs while the outputs do not) (12 regions searched, 8 already at the maximum before refine), 547 of 666 on `paf.cer` (8 regions) and 1746 of 1746 on `paf.all` (20 regions; no region starts at the maximum support) (`tables/joint.*.pairs.txt`).
The pair count grows with the square of the steps per side: n steps per side give n² pairs instead of at most about 3n, e.g. 11 steps (a 20 kb region at 1 kb steps) give 120 pairs.
Tests (`05-test.sh joint`): the new `test_refine_joint_flanks` (three PAF records with gaps inside both edges of T:3000-7000; e05ef8f gives T:3000-7000 support 0, joint T:2000-8000 support 1), the refine and syng_transitive unit tests, the SYNG refine and query tests, `test_refine_approximate` pass; clippy reports no warning in the changed files.

