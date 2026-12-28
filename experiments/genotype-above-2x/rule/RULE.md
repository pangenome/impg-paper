# One rule for impg genotype, fixed before the holdout

impg genotype today counts how often the reads of a person touch each node of the graph (or each syncmer of the SYNG index) and picks the two candidate sequences whose counts have the highest cosine with the counts of the reads.
The counts lose which nodes one read pair touches together, how many edits it needs and how many read pairs a sequence should have.
The rule keeps the read pairs.
Example: a person has the sequences A and B, and a third candidate C differs from A by one base. The cosine of A+B and C+B can be equal or in the wrong order, but the read pairs over this base fit A and need one edit on C.

"Candidate" = a sequence of the panel in the region. "Fit" = a number from 0 to 1 that says how well a read pair lies on a candidate compared with the best candidate. "nat" = unit of the cost, a cost of c multiplies the fit by e^-c.

## The rule for one input (FastGA graph, wfmash graph or SYNG index, the same formula and the same constants)

1. Places. Every read is placed on every candidate.
   Graph: the node path of the read is looked up on the walk of the candidate, in both directions, at every occurrence. Cost = 2 per mismatch + (4 + 0.4 per base) for a gap + (4 + 0.4 per base) for each end of the read that is clipped although the candidate goes on there.
   SYNG: the syncmers of the read are looked up on the walk of the candidate, a place is a set of syncmers that lie as far apart as in the read. Cost = 3 per syncmer of the read that the place lacks. Only syncmers that impg uses (not those that it masks).
2. Fit S of a read pair to a candidate k = sum over the pairs of places of the two mates on k that face each other at 100 to 1000 bases (outer ends) of e^-(cost - lowest cost of each mate on any candidate). A mate without a place, or two mates that do not face each other, count as e^-4 (one constant "the pair is broken"). S is divided by the largest single term over all candidates. C = the lowest cost of the two mates, summed.
3. Groups. Read pairs that fit the same set of candidates (S of at least 0.3) are one group G. n_G = read pairs of the person in the group.
   E_G(k) = number of bases of candidate k where a read pair of the group G can start. We get it from virtual read pairs without errors (2 x 150 bases, 450 bases from end to end, one every 30 bases of every candidate) that go through steps 1 to 3. For a graph, bases that no virtual pair covers go to one more group.
4. Read pairs per base of one haplotype: lambda = depth / 2 x read pairs / bases of the reads in the region. Depth = mean coverage of the nodes (syncmers) that every candidate has once.
5. SCORE(i, j) = sum over G of 1 / (1 + 0.2 n_G) x [ sum over the read pairs q of G of ln(0.01 e^(0.15 C_q) + S_q(i) + S_q(j)) - 0.5 lambda (E_G(i) + E_G(j)) ]. i = j is allowed. C_q is rounded down to whole nats, at most 25.
6. Choice. Every pair gets the probability e^(SCORE - highest SCORE), normalized over the 400 best pairs. The call is the pair with the highest expected closeness: the sum over all pairs of probability x closeness of its two sequences to that pair, closeness = e^(-1000 x share of bases that differ), the differing bases come from the node counts of the two candidates (for SYNG one changed base takes 2.5 syncmers away). Equal values: higher SCORE, then the cosine and the order of impg today. If a person has no read pair in the region the call is that of impg today.

## The rule for both inputs

SCORE = SCORE of the graph + 0.1 x SCORE of SYNG, steps 1 to 5 on each input, step 6 on the candidates of the graph. The SYNG candidate of a graph candidate is the one that overlaps it most on the same contig. A graph candidate without SYNG candidate gets the lowest SYNG score of the region.
On the tune regions, measured with a group weight of 0.1, this gives 17 right haplotypes more than the FastGA graph alone (48,088 against 48,071, of 4 x 12,318), so for a user with both inputs the graph alone is the recommendation and the weight 0.1 is only the best of the mixtures that we tried.

## Parameters

| parameter | value | what happens on tune without it or with another value (right haplotypes, sum of 1X, 2X, 5X, 30X, of 49,272) |
|---|---|---|
| cost of a mismatch | 2 | 3, with 0.5 per base of a gap or clip and no opening: FastGA 48,020. No edits and no gaps at all: FastGA 48,034 instead of 48,080 |
| cost of a missing syncmer | 3 | 2: SYNG 46,836 instead of 47,036 |
| "broken": gap, clipped end, missing or wrong mate | 4 | mates without strand and distance: FastGA 47,939, SYNG 46,907. Every mate alone, no group weight: FastGA 47,713 instead of 48,020, SYNG 46,397 instead of 46,961 |
| each base of a gap or clipped end | 0.4 | no cost for the opening: FastGA 48,041 |
| background 0.01 e^(0.15 C) | 0.01, 0.15 | 0.15 -> 0: FastGA 47,924, SYNG 47,037 |
| weight of the length term kappa | 0.5 | 0: FastGA 47,665, SYNG 46,547 |
| weight of a group phi | 0.2 | 0: FastGA 48,020, SYNG 46,961 |
| closeness | 1000 | highest SCORE instead: FastGA 47,843, SYNG 46,612 |
| set of candidates of a group | S of at least 0.3 | not varied here, taken from the idea reads |
| weight of SYNG beside a graph | 0.1 | 0.3: 48,062, 1: 47,972, 0: 48,071 |

All attempts: tables/attempts.tsv. We chose every value on the 163 tune regions of cmrg-1X, cmrg-2X, cmrg-5X and cmrg-hprc (30X) with the FastGA graph and with SYNG, 12,318 haplotypes at each depth. We did not tune on wfmash.
Where two settings differed by less than 20 right haplotypes we took the one with fewer constants. The columns out_ of the table count the right haplotypes when the two own sequences of the person are taken out of the panel, as for a new person.
The numbers above come from virtual read pairs every 10 bases (lab scripts). The final script takes one every 30 bases, which halves the time of the virtual pairs: FastGA 48,071 instead of 48,080, SYNG 47,008 instead of 47,036. Every 50 and 100 bases were also run (calls/step50.*, calls/step100.*).

## Controls on the tune regions

- Files that the calls open: features, reads, graph and syncmer positions only (scripts/audit.py, logs/audit.log). No true sequence, no quality value.
- The calls of each person against the true sequences of the next person: 2,109 to 2,167 right of 12,258 with FastGA (own person 11,702 to 12,221).
- A control without groups, "simple": phi = 0, no virtual read pairs, length term kappa x lambda x (length i + length j). It gives 48,021 (FastGA) and 46,843 (SYNG) with the final script.

## What we look at in the holdout, fixed now

One run of this rule (and of "simple", which shares its loop and is not a candidate for the choice) on the 163 hold regions of the four CMRG depths, and on all regions of cmrg-hgsvc, cmrg-new, sv-hprc, sv-hgsvc and sv-new, for impgd (FastGA), impgw (wfmash), syng and both graphs + syng.
Main number: right haplotypes (QV over 33) of the rule against those of the present impg on the same input. Beside: haplotypes with QV up to 17, person-regions repaired and spoiled, regions under and over 12 kb.
The constants do not change after the look. The holdout results of the four parent ideas were already in the text of our task, so the family of the rule was not chosen blind to the holdout, only its constants and pieces were.

# Results of the holdout, written after the look

Everything above this line was fixed on 28 December 2026 at 02:14 UTC (03:14 CET), md5 of the file at that time 604bbfe0003c1b883908891c4ed6766e (tables/RULE.md5).
We ran the rule once. The first count was at 06:08 UTC (07:08 CET), the tests whose features came later were added to the same tables. No constant changed after it.

Two changes of scripts, none of the rule. (1) fit.cpp was too slow in SV regions with many repeats, so we indexed the places by candidate before any count: its files are byte-identical in 12 comparisons (logs/fast3.log), and all calls of the four CMRG depths and of cmrg-new are identical with both versions (calls/v.*). (2) A called SYNG sequence that overlaps no COSIGT sequence was first counted as not right. After the first count we computed its real QV (scripts/own.py), as the project does for impg today. This moved SYNG by 0 to 29 right haplotypes in the tests that we counted both ways. own.py gives the QVs of the paper for 378 person-regions with a known answer (largest difference of the sum of two QVs 0.06, the same number over QV 33 in each test, logs/own-check.log).

## Right haplotypes (QV over 33), all regions and people

The four CMRG depths contain the tune regions. The hold regions alone are in the next table. "FastGA + SYNG" is the rule for both inputs.

| test | haplotypes | COSIGT | Locityper | FastGA today | wfmash today | SYNG today | FastGA rule | wfmash rule | SYNG rule | FastGA + SYNG rule | wfmash + SYNG rule |
|---|---|---|---|---|---|---|---|---|---|---|---|
| cmrg-1X | 24,648 | 19,605 | 17,154 | 20,516 | 20,622 | 19,577 | 23,372 | 23,369 | 22,364 | 23,392 | 23,384 |
| cmrg-2X | 24,648 | 21,369 | 21,130 | 21,932 | 21,974 | 21,415 | 23,989 | 23,994 | 23,431 | 23,998 | 24,008 |
| cmrg-5X | 24,648 | 22,526 | 23,414 | 22,789 | 22,821 | 22,756 | 24,330 | 24,325 | 23,991 | 24,334 | 24,329 |
| cmrg-hprc | 24,648 | 23,113 | 24,190 | 23,239 | 23,279 | 23,530 | 24,436 | 24,439 | 24,210 | 24,434 | 24,443 |
| cmrg-hgsvc | 39,338 | 35,778 | 37,952 | 36,512 | 36,496 | 36,865 | 38,579 | 38,596 | 37,886 | 38,594 | 38,612 |
| cmrg-new | 22,050 | 13,435 | 14,447 | 13,629 | 13,632 | 14,016 | 14,604 | 14,606 | 14,157 | 14,606 | 14,617 |
| sv-hprc | 19,964 | 19,600 | 19,688 | 19,786 | 19,861 | 19,853 | 19,907 | 19,909 | 19,921 | 19,913 | 19,914 |
| sv-hgsvc | 30,142 | 29,213 | 29,644 | 29,887 | 29,842 | 29,948 | 30,010 | 30,009 | 29,889 | 30,017 | 30,017 |
| sv-new | 27,266 | 11,342 | 11,384 | 11,429 | 11,477 | 11,523 | 11,467 | 11,469 | 11,460 | 11,466 | 11,473 |

## The same on the 163 hold regions of the four CMRG depths

| test | haplotypes | COSIGT | Locityper | FastGA today | wfmash today | SYNG today | FastGA rule | wfmash rule | SYNG rule | FastGA + SYNG rule | wfmash + SYNG rule |
|---|---|---|---|---|---|---|---|---|---|---|---|
| cmrg-1X | 12,330 | 9,766 | 8,475 | 10,234 | 10,265 | 9,725 | 11,670 | 11,668 | 11,172 | 11,684 | 11,679 |
| cmrg-2X | 12,330 | 10,698 | 10,538 | 10,970 | 10,966 | 10,683 | 12,004 | 12,010 | 11,718 | 12,005 | 12,014 |
| cmrg-5X | 12,330 | 11,294 | 11,698 | 11,398 | 11,401 | 11,403 | 12,167 | 12,171 | 11,999 | 12,170 | 12,171 |
| cmrg-hprc | 12,330 | 11,570 | 12,081 | 11,623 | 11,641 | 11,818 | 12,215 | 12,228 | 12,099 | 12,211 | 12,230 |

## Very wrong (QV up to 17) or no call

| test | haplotypes | COSIGT | Locityper | FastGA today | wfmash today | SYNG today | FastGA rule | wfmash rule | SYNG rule | FastGA + SYNG rule | wfmash + SYNG rule |
|---|---|---|---|---|---|---|---|---|---|---|---|
| cmrg-1X | 24,648 | 734 | 2,642 | 503 | 493 | 830 | 169 | 173 | 274 | 169 | 172 |
| cmrg-2X | 24,648 | 509 | 1,125 | 326 | 330 | 618 | 97 | 93 | 191 | 92 | 91 |
| cmrg-5X | 24,648 | 356 | 202 | 209 | 208 | 501 | 48 | 49 | 147 | 50 | 51 |
| cmrg-hprc | 24,648 | 245 | 119 | 167 | 161 | 437 | 47 | 43 | 134 | 45 | 44 |
| cmrg-hgsvc | 39,338 | 675 | 285 | 397 | 438 | 900 | 152 | 135 | 381 | 149 | 138 |
| cmrg-new | 22,050 | 1,092 | 816 | 941 | 949 | 1,137 | 825 | 821 | 949 | 822 | 820 |
| sv-hprc | 19,964 | 226 | 246 | 58 | 49 | 41 | 46 | 45 | 37 | 42 | 41 |
| sv-hgsvc | 30,142 | 558 | 313 | 147 | 135 | 54 | 94 | 96 | 133 | 89 | 89 |
| sv-new | 27,266 | 1,809 | 1,791 | 2,017 | 1,988 | 2,055 | 2,147 | 2,142 | 2,158 | 2,147 | 2,139 |

Person-regions repaired/spoiled by the rule against impg today on the same input: FastGA cmrg-1X 2785/232, cmrg-2X 1964/122, cmrg-5X 1434/75, cmrg-hprc 1098/57, cmrg-hgsvc 2055/280, cmrg-new 1203/355, sv-hprc 117/29, sv-hgsvc 179/64, sv-new 434/411. wfmash cmrg-1X 2695/236, cmrg-2X 1931/119, cmrg-5X 1412/72, cmrg-hprc 1071/63, cmrg-hgsvc 2074/267, cmrg-new 1205/357, sv-hprc 71/29, sv-hgsvc 188/67, sv-new 393/402. SYNG cmrg-1X 3011/417, cmrg-2X 2157/280, cmrg-5X 1355/199, cmrg-hprc 779/159, cmrg-hgsvc 1581/658, cmrg-new 756/613, sv-hprc 88/25, sv-hgsvc 133/193, sv-new 371/430.
The control "simple" (no groups, no virtual pairs) has fewer right haplotypes than the rule in all nine tests with each input (tables/all.tsv, allw.tsv), and fewer than impg today in the three SV tests with FastGA (sv-hprc 19,756 against 19,786, sv-hgsvc 29,801 against 29,887, sv-new 11,258 against 11,429).

By length: tables/nine.over33.under_12kb.tsv, nine.over33.over_12kb.tsv, nine.to17.under_12kb.tsv, nine.to17.over_12kb.tsv (41 of the 326 CMRG regions have less than 12 kb, all SV regions have more).

## Where the rule is worse than impg today

All regions: tables/all.worse.tsv (FastGA, SYNG, FastGA + SYNG) and tables/allw.worse.tsv (wfmash).

1. SYNG on SV regions: sv-hgsvc 29,948 -> 29,889 right haplotypes and 54 -> 133 very wrong, sv-new 11,523 -> 11,460 right. SYNG with the rule is also behind the present SYNG in 51 regions of cmrg-hgsvc and 103 of cmrg-new, although the sums are higher.
   Measured cause (tables/used.tsv): impg masks a syncmer that the panel also has outside of the candidates. Where this leaves less than 10% of the syncmers of the candidates, the rule loses 118 right haplotypes in 17 regions of cmrg-hgsvc, 87 in the same 17 of cmrg-new and 102 in 10 regions of sv-hgsvc. In the other regions of these three tests it wins 1,139, 228 and 43.
   In chr19_7636881_7647873, for example, 2,686 of 3,044 mates of one person have only masked syncmers, and the call is decided by the few others.
2. Very wrong haplotypes of new people in SV regions (sv-new): 2,017 -> 2,147 with FastGA, 1,988 -> 2,142 with wfmash, 2,055 -> 2,158 with SYNG. The right haplotypes change by +38, -8 and -63.
   Measured cause (tables/very-wrong.tsv): the called pairs are too long. In the 454 person-regions where the rule with FastGA has more very wrong haplotypes than impg today, the called pair is 14,176 bases longer than the two true sequences (median) and the pair of today 4 bases shorter, and 302 of the 454 are over 1 kb too long. In the 315 person-regions where the rule has fewer, the pair of today is 6,069 bases too short.
3. The same in duplicated regions with a graph, for example FastGA in chr16_2532529_2682668 (103 -> 75 of 108 in cmrg-hgsvc) and in chr22_42122284_42152960 with CYP2D6 (121 -> 112 of 124). In 41 of the 46 spoiled person-regions that we looked at in cmrg-hgsvc the called pair is over 1 kb longer than the pair of today: the reads give it more than the length term takes away, because this term has the weight 0.5. With the weight 1 the pair of today would score higher in 41 of the 46 (tables/why.tsv). On the tune regions 0.5 was better than 1 (48,080 against 47,977 with phi 0.1), so this is a finding for the next holdout, not a change of the rule.

## Note for the implementation in impg (line numbers of impg main 5816381)

What impg must compute that it does not compute today:
1. The place of every read on every candidate with mate and edits. src/commands/genotype.rs, read_gaf_edges (line 380) reads only the path of a GAF record today. The GAF of gfainject has no mate number and no edits (12 columns and a cg:Z: with M only), so either gfainject writes both, or impg reads the SAM of bwa-mem2 on the candidates. In the SAM a place on candidate k is a record or XA entry on path k. For SYNG, `impg map -o gaf` writes the positions (qp:B:I), and src/commands/infer.rs has the walk matching (build_read_walk_evidence 1010, add_consistent_hits 958), candidates have positions in HaplotypeCandidate.oriented_walk (genotype.rs line 32). Without the edits the rule loses 46 of 48,080 right haplotypes on tune with FastGA, without the mates 307.
2. Fits, groups, virtual read pairs and SCORE: a new scorer beside run_dense_cosine_search in src/genotyping.rs (line 345), called from compute_graph_cosigt (genotype.rs 2561) and compute_syng_cosigt (1419). The mask of SYNG is nodes_outside_candidates (638). The number of operations of SCORE is (different fits of the person) x H x (H + 1) / 2, H = candidates.
3. The choice by expected closeness needs the pairwise distance of the candidates from their node counts, once per region.

Options that would change: `--score` accepts only "cos" today (src/main.rs line 5558), it gets a second value. `--gaf` or `--proj` becomes needed for it. `--node-weight` and `--no-edge-features` stay for "cos" and for the ties. `--ploidy` other than 2: the formula extends to sums over more candidates, we measured only 2. The read length (150) and the insert (450) of the virtual pairs should come from the reads.

Time and memory of fit.cpp, the part of our script that places the reads, one processor (tables/one-person.tsv, 17 CMRG and 12 SV regions, one person each at 30X):

| input, regions | reads of one person, seconds, median (max) | virtual pairs, once per region, seconds, median (max) | peak memory, MB, median (max) |
|---|---|---|---|
| FastGA, CMRG | 0.10 (0.30) | 0.54 (2.10) | 29 (170) |
| SYNG, CMRG | 0.24 (1.22) | 1.29 (11.49) | 35 (198) |
| FastGA, SV | 0.90 (95.98) | 9.04 (267.93) | 306 (10,623) |
| SYNG, SV | 3.08 (4.35) | 52.06 (78.59) | 507 (872) |

Over all 12,388 person-regions of cmrg-hprc (logs/verify.log) with FastGA: reads 0.142 s and SCORE 0.021 s per person-region, virtual pairs 0.88 s and the rest 0.07 s per region. For comparison, `impg genotype` today with the GAF took 0.84 s wall per call and 368 MB at 30X (genotype-human/tables/cnvar.time.tsv, graph.cn.b, 3,260 calls in 0.757 h, other nodes and another version).
The virtual pairs depend only on the panel, so they can be stored with the graph. One pair every 100 bases instead of 30 costs 2.5 times less and loses 76 of 48,071 right haplotypes on tune with FastGA, 234 of 47,008 with SYNG (tables/steps.tsv).
The largest value is chr19_36095680_36409928, where a read has many places on every candidate: an implementation needs a limit on the places of a read, which we did not test.
