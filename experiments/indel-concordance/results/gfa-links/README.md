# Paths that step one node twice with no self-loop link (2026-12-19)

The problem: impg graph wrote GFAs where a path steps the same node twice in a row (`>175374 >175374` in ABA#0#chrV) but no `L 175374 + 175374 + 0M` line exists, so `impg gfa2vcf` and `vg validate` reject the file.

Example (`tandem.gfa`): nodes 1=A, 2=C, 3=G, 4=T, path 1,2,3,2,3,4, links 1-2, 2-3, 3-2, 3-4; `vg validate` says valid.
Unchop (merge of linear chains) merges 2 and 3 into one node CG, and the path becomes 1,CG,CG,4.
gfasort's unchop (pangenome/gfasort `src/graph_ops.rs`, `merge_component_v2`, lines 388-390 at 1023568) drops every edge whose two ends are in the merged chain as "internal", also the 3->2 edge that closes the loop, so the output (`tandem.u.gfa`) has no CG->CG link and `vg validate` says invalid.
The GFA is invalid, so the bug is in the producer (gfasort unchop, called by impg `unchop_gfa`, `src/graph.rs:929` at a7afac0, for every engine), not in gfa2vcf.

The fix (`gfasort-unchop-loop.patch`, merged as pangenome/gfasort#9, a46516f) maps each edge end that leaves the chain's last handle or enters its first handle to the new node, so 3->2 becomes CG->CG (`tandem.u.fixed.gfa`, valid), and drops only edges that touch inner chain handles.
We added one gfasort test (`test_unchop_keeps_loop_over_chain`): it fails without the fix and passes with it, and all 13 gfasort integration tests and 20 unit tests pass.

We built impg a7afac0 on octopus01 as is (base) and with the fixed gfasort (fix, local `[patch]`), and built five yeast12nd chrV graphs with each (`run.sh` as of fa5e6f1, `--deterministic`, 24 threads, `a7afac0/gfa-links.tsv`).

| graph | path step pairs without link, base / fix | vg validate base / fix | gfa2vcf base / fix (records) |
|---|---|---|---|
| default | 0 / 0 | valid / valid | ok 59,758 / ok 59,758 |
| `--scaffold-filter 1:1` | 14 / 0 | invalid / valid | fails / ok 58,606 |
| `--gfa-engine seqwish` | 20 / 0 | invalid / valid | fails / ok 11,750 |
| PAF flank_d1000 (`--paf-file --no-filter`) | 1 / 0 | invalid / valid | fails / ok 58,873 |
| PAF pafchainer longest per pair | 1 / 0 | invalid / valid | fails / ok 56,180 |

The default graph is byte-identical (md5 a17835e2d9e9e9c880128b318d33ce27 in base and fix).
In the four fixed graphs the node count and node bp are unchanged, the links grow by 1 or 3 (the missing self-loops), and all 21 paths spell the same sequence (`a7afac0/base-vs-fix.tsv`, `compare.py`); node ids differ because the sort sees the new self-loop edges.
`cargo test --release` of impg fails the same 3 tests in base and fix (`local_compression_*` in `tests/test_local_compression_testbed.rs`, the PGGB control tool is not available on octopus01), all other 30 suites pass in both (`a7afac0/cargo-test-*.summary.txt`).

## impg PR #458 (gfasort a46516f) against impg main 69a9964

We built impg main 69a9964 (base, after #457 changed smoothing) and pangenome/impg#458 (fix, 286d948, the same code with gfasort a46516f) on octopus01 and reran the five graphs (`run.sh 69a9964 286d948...`, `69a9964/gfa-links.tsv`, `69a9964/base-vs-fix.tsv`).

| graph | path step pairs without link, base / fix | vg validate base / fix | gfa2vcf base / fix (records) | GFA md5 base = fix |
|---|---|---|---|---|
| default | 0 / 0 | valid / valid | ok 60,316 / ok 60,316 | yes (6086fd2f...) |
| `--scaffold-filter 1:1` | 0 / 0 | valid / valid | ok 60,656 / ok 60,656 | yes |
| `--gfa-engine seqwish` | 20 / 0 | invalid / valid | fails / ok 11,705 | no (links 100,079 to 100,082, same 74,447 nodes and 1,768,790 bp, all 21 path spellings equal) |
| PAF flank_d1000 | 0 / 0 | valid / valid | ok 60,289 / ok 60,289 | yes |
| PAF pafchainer longest per pair | 0 / 0 | valid / valid | ok 56,382 / ok 56,382 | yes |

On 69a9964 only the seqwish-engine graph still hits the bug: the new smoothing of #457 gives the other three graphs other chains, and none of them has a loop over a merged chain.
