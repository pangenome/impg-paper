# Title

index: write trees in target id order, so the same input gives the same file

# Body

`impg index` on the same PAF gave different files from run to run: on a 50-sequence yeast PAF, 5 runs of main (4c02c5c) gave 2 different md5s (`3c47b5f3`, `f911a468`).

`serialize_with_forest_map` wrote the trees in the iteration order of the tree map, and that order depends on how the parallel build inserted them. This PR sorts the trees by target id before writing them. The format does not change: readers find each tree by its offset in the forest map, and `target_ids()` reads the forest map keys, not the file order.

Results, 5 paired runs per dataset, 16 threads:

| | main | this PR |
|---|---|---|
| distinct index md5s, yeast 50 sequences | 2 | 1 (`18b1e0e8`) |
| distinct index md5s, yeast 11 sequences | 1 | 1 (`c9f47dc0`) |
| index md5 with trees reordered by target id | `bd5614de` | `bd5614de` |
| query outputs (5 queries, md5 of sorted lines) | identical | identical |
| `serialize_with_forest_map`, median s, yeast 50 | 0.092 | 0.080 |
| `serialize_with_forest_map`, median s, yeast 11 | 0.0045 | 0.0040 |
| sorting the trees, median s, yeast 50 (1,853 trees) | | 0.00007 |

The write step takes about 2% of the 4.3 s index build, and the sort takes 0.07 ms of it.

One test (`serialized_index_writes_trees_in_target_id_order`) builds an index of 20 targets and checks that the trees are written in target id order. It fails on main and passes here. `cargo test --release`: 1025 passed, 0 failed, 22 ignored.
