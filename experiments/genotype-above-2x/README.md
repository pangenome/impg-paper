# Can `impg genotype` call more right haplotypes above 2X?

## The problem

Above 2X Locityper passes `impg genotype` in the medically relevant regions (CMRG), for example 24,190 against 23,239 right haplotypes of 24,648 at 30X with a FastGA graph.
impg today compares two lists of counts, how many reads touch each node of the graph and how many copies of the node each pair of haplotypes has.
A read that fits only one haplotype counts there as much as a read that fits all of them, and the two mates of a pair are not used together.

## The new rule

For every read pair we ask how well it fits each haplotype of the panel, with a cost for every mismatch and gap.
Then we choose the pair of haplotypes that explains all read pairs, and that should have given as many read pairs as we see.
`rule/RULE.md` holds the formula, which we fixed at 03:14 CET on 2026-12-28, before the count on the regions that we had set apart.
The tables below come from the Python and C++ prototype in `rule/final/`. The same rule in impg is `impg genotype --sam` (PR 476, in main since 65e4065, with kappa 0.75 since 80a4638).

## Result

Right haplotypes (QV above 33):

| Test | Haplotypes | COSIGT | Locityper | FastGA today | FastGA new | SYNG today | SYNG new |
|---|---:|---:|---:|---:|---:|---:|---:|
| CMRG 1X | 24,648 | 19,605 | 17,154 | 20,516 | 23,372 | 19,577 | 22,364 |
| CMRG 2X | 24,648 | 21,369 | 21,130 | 21,932 | 23,989 | 21,415 | 23,431 |
| CMRG 5X | 24,648 | 22,526 | 23,414 | 22,789 | 24,330 | 22,756 | 23,991 |
| CMRG 30X | 24,648 | 23,113 | 24,190 | 23,239 | 24,436 | 23,530 | 24,210 |
| CMRG, 63 people | 39,338 | 35,778 | 37,952 | 36,512 | 38,579 | 36,865 | 37,886 |
| CMRG, 34 new people | 22,050 | 13,435 | 14,447 | 13,629 | 14,604 | 14,016 | 14,157 |
| SV, 38 people | 19,964 | 19,600 | 19,688 | 19,786 | 19,907 | 19,853 | 19,921 |
| SV, 63 people | 30,142 | 29,213 | 29,644 | 29,887 | 30,010 | 29,948 | 29,889 |
| SV, 57 new people | 27,266 | 11,342 | 11,384 | 11,429 | 11,467 | 11,523 | 11,460 |

Very wrong haplotypes (QV of 17 or less, or no call):

| Test | Haplotypes | COSIGT | Locityper | FastGA today | FastGA new | SYNG today | SYNG new |
|---|---:|---:|---:|---:|---:|---:|---:|
| CMRG 1X | 24,648 | 734 | 2,642 | 503 | 169 | 830 | 274 |
| CMRG 2X | 24,648 | 509 | 1,125 | 326 | 97 | 618 | 191 |
| CMRG 5X | 24,648 | 356 | 202 | 209 | 48 | 501 | 147 |
| CMRG 30X | 24,648 | 245 | 119 | 167 | 47 | 437 | 134 |
| CMRG, 63 people | 39,338 | 675 | 285 | 397 | 152 | 900 | 380 |
| CMRG, 34 new people | 22,050 | 1,092 | 816 | 941 | 824 | 1,137 | 948 |
| SV, 38 people | 19,964 | 226 | 246 | 58 | 46 | 41 | 37 |
| SV, 63 people | 30,142 | 558 | 313 | 147 | 94 | 54 | 133 |
| SV, 57 new people | 27,266 | 1,809 | 1,791 | 2,017 | 2,145 | 2,055 | 2,157 |

Two reviewers that did not write the rule counted everything again (`check/`, `losses/`).
The first wrote the program again from the start, and 615,186 of 615,220 calls are the same.

- In the CMRG regions the gain is real: at 30X it is +1,197 with FastGA (95% interval 977 to 1,423), 178 regions gain and 2 lose. When we compare each person with the assembly of another one, the gain at 30X is -10.
- In the SV regions the gain is small and sits in few regions. Without the five best regions it is +3 for the 38 people, +11 for the 63 people and -37 for the 57 new people.
- For the 57 new people in the SV regions there is no gain: +38 of 27,266 haplotypes with FastGA (95% interval -66 to 164), while the very wrong ones rise by 128.
- SYNG with the new rule is still behind Locityper in two tests, and below SYNG today in two SV tests.
- A second input adds nothing: FastGA with SYNG changes FastGA alone by -2 to +20 right haplotypes.

## Where impg with the new rule still loses, and why

`losses/tables/where.top.tsv` lists the regions, `losses/tables/cause.sum.tsv` the causes for all 356,028 pairs of person and region.

- PDPK1 (chr16:2532529-2682668): 75 right of 108 in the 63 people, against 103 today. CYP2D6 (chr22:42122284-42152960): 112 of 124, against 121 today. GOLGA6L4 (chr15:84069272-84428216): 91 of 116, against 110 today. The called sequences are too long there: one more copy gains 0.69 per read pair and pays 0.5 per expected read pair.
- C1QTNF3 (chr5:33974170-34186479): 63 of 76, against 71 today. The called sequences are too short, and more reads are missing than in the people with a right call (26% against 18%).
- SYNG loses where its mask leaves less than 10% of the syncmers, for example 118 haplotypes in 17 regions in the 63 people. We do not know why the few syncmers that are left give a wrong call.

The same holds for the rule in impg (`length.py`, FastGA, all 118,676 pairs of person and region of the nine tests).
Where the rule has fewer right haplotypes than the cosine, the called pair is longer than the true one by about 82 kb in all 30 people for PDPK1 (cmrg-hgsvc), by about 12 kb in all 12 people for CYP2D6 (cmrg-hgsvc), and by more than 1 kb in 15 of 18 people for GOLGA6L4 (sv-hgsvc).
In sv-new it is more than 1 kb too long in 304 of the 453 calls with more very wrong haplotypes than the cosine, and more than 1 kb too short in 121.
C1QTNF3 is the opposite: in sv-hprc the called pair is more than 1 kb too short in all 9 people.

## Cross-validation of the constants

We chose the constants on 163 of the 326 CMRG regions and counted on the other 163.
A ten-fold cross-validation uses all of them: we ran 3,888 combinations of the constants on every region at 1X, 2X, 5X and 30X with the FastGA graphs (`cv/grid.py`), and for each fold of whole chromosomes we took the combination with the most right haplotypes in the other nine folds (`cv/cv.py`, `cv/folds.tsv`, `cv/tests.tsv`).

| Right haplotypes of 98,592 | |
|---|---:|
| cross-validation | 96,130 |
| our constants | 96,127 |
| best of the 3,888 combinations | 96,192 |
| median combination | 95,711 |
| worst combination | 94,658 |
| impg today | 88,476 |
| COSIGT | 86,613 |
| Locityper | 85,888 |

Eight of the ten folds choose the same combination: 0.8 instead of 0.4 per base of a gap and a closeness of 300 instead of 1,000, the other constants as ours.
Every fold has more right haplotypes than impg today, COSIGT and Locityper.
The cross-validation covers the constants, not the choice of the kind of rule, which we made after looking at all the regions.
The group limit 0.3, the distance of the mates and the step of the virtual pairs did not vary.

## Time and memory

`cost.sh` runs both scores with the same binary (impg 1fce338), alignments, node (tux09) and one thread per case, 48 cases at a time.
The cosine is the sum of gfainject, `impg project` and `impg genotype`.
For the 12,324 pairs of person and CMRG region at 30X, the cosine takes 3.3 processor seconds and at most 0.31 GB, the rule in impg 1.5 seconds and 0.53 GB.
For the 2,102 pairs of 8 people and the SV regions, 18.5 seconds and 0.59 GB against 8.7 seconds and 1.33 GB (`cost/`).

## A correction for called haplotypes that are too long

`copies/grid.py` runs 351 settings of three corrections on all nine tests (prototype, FastGA): a larger weight kappa of the expected read pairs (0.5, 0.75, 1), more weight for a second copy inside a group, and the total length that the reads give.
`copies/cv.py` chooses by ten-fold cross-validation over chromosomes, by right minus very wrong haplotypes (`copies/families.tsv`, `copies/folds.tsv`, `copies/tests.tsv`).

| Allowed corrections | Settings | Right of 237,352 | Very wrong |
|---|---:|---:|---:|
| none (kappa 0.5) | 1 | 210,694 | 3,625 |
| kappa | 3 | 210,903 | 3,443 |
| second copy | 9 | 210,784 | 3,394 |
| total length | 13 | 210,661 | 3,654 |
| kappa and second copy | 27 | 210,932 | 3,411 |
| kappa and total length | 39 | 210,898 | 3,450 |
| all | 351 | 210,868 | 3,466 |

With kappa alone all ten folds choose 0.75: +209 right haplotypes (95% interval over regions 45 to 386) and 182 fewer very wrong ones (interval -384 to 15), 175 regions gain and 95 lose.
PDPK1 goes from 75 to 106 of 108 in cmrg-hgsvc, GOLGA6L4 from 91 to 106 of 116 in sv-hgsvc, CYP2D6 from 112 to 122 of 124 in cmrg-hgsvc.
C1QTNF3, where the calls are already too short, falls from 95 to 74 of 114 in sv-hgsvc and from 63 to 54 of 76 in sv-hprc.
We looked at PDPK1, GOLGA6L4 and CYP2D6 before we chose these three kinds of correction.

On the wfmash graphs (`copies/wfmash/`) all ten folds again choose 0.75 when only kappa is allowed: 210,917 right and 3,452 very wrong against 210,716 and 3,597.
There the second copy alone does more, 210,941 and 3,368, and C1QTNF3 falls only from 94 to 90 of 114.
On the FastGA graphs the second copy alone gives 210,784 and 3,394, so kappa is the correction that gives more right haplotypes on FastGA and the second copy on wfmash.

### impg itself with kappa 0.75

We ran all nine tests again with impg (123,044 cases on FastGA graphs and as many on wfmash graphs, no failed case, 118,676 of them with two true haplotypes and scored, `copies/impg.py`, `copies/impg.impgd.txt`, `copies/impg.impgw.txt`).

| Graphs | Right, 0.75 | Right, 0.5 | Very wrong, 0.75 | Very wrong, 0.5 | Interval of the gain in right |
|---|---:|---:|---:|---:|---:|
| FastGA | 210,935 | 210,741 | 3,486 | 3,611 | 31 to 373 |
| wfmash | 210,931 | 210,757 | 3,504 | 3,593 | 8 to 352 |

COSIGT has 195,981 right and 6,204 very wrong, Locityper 199,003 and 7,539.
The interval of the very wrong haplotypes includes zero on both graphs (-342 to 97, -302 to 134).
At 1X, 2X and 5X the new weight loses 5, 11 and 2 right haplotypes on FastGA graphs.
The lengths of the called pairs are in `copies/length.txt` (`length.py`, FastGA): at 30X 194 of 12,324 person-regions are wrong in cmrg-hprc, 28 of them more than 1 kb too short and 15 more than 1 kb too long, and all 31 wrong ones of C1QTNF3 in sv-hgsvc are more than 1 kb too short.

## Limits

- The regions that we set apart were not blind: the simpler idea in `idea-reads/` already had 12,207 right haplotypes at 30X on them, and the final rule has 12,215.
- We tested only two haplotypes per person and reads of 150 bases.
- The text of `RULE.md` alone does not give the same calls. The code also has these details: a mate without a place costs e^-4 on top of the broken pair, virtual pairs start 300 bases before the candidate, two places within 2 bases are one, only pairs with a probability above 1e-4 can be called, the closeness has 6 decimals, the depth uses only the nodes without a mask, S has steps of 5%, and two scores within 0.1 are equal.

## Folders

- `features-graph/`, `features-syng/`: the read and node tables behind every call, and the proof that they give the stored calls of impg today.
- `ties/`, `depth/`, `idea-reads/`, `two-inputs/`: the four ideas, one at a time.
- `rule/`: the final rule, its tables and its attempts. `check/` and `losses/`: the two reviews.
- `harness.py`, `qv.sh`, `qvmatrix.py`: count the right haplotypes of a table of calls.
- The large files are in `octopus01:/moosefs/guarracino/impg-paper/genotype-above-2x/`.
