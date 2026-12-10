# Make deliberately wrong copies of the branch, to show the property check catches errors.
# Usage: python3 03b-mutants.py FILE KIND ; KIND = root-after-permute | no-left-remap
import sys
p, kind = sys.argv[1], sys.argv[2]
s = open(p).read()
if kind == "root-after-permute":
    a = "    let root_idx = revidx[root_idx.to_usize()].to_usize();\n\n"
    b = "    // eprintln!(\"ordering: {}s\", now.elapsed().as_millis() as f64 / 1000.0);\n    debug_assert!(compute_tree_size(&nodes, root_idx) == n);"
    assert s.count(a) == 1 and s.count(b) == 1
    s = s.replace(a, "").replace(b, "    let root_idx = revidx[root_idx.to_usize()].to_usize(); // MUTANT\n" + b)
elif kind == "no-left-remap":
    a = "                node.left = revidx[node.left.to_usize()];\n"
    assert s.count(a) == 1
    s = s.replace(a, "                // MUTANT: left pointer not remapped\n")
else:
    raise SystemExit(f"unknown kind {kind}")
open(p, "w").write(s)
print(f"mutated {p}: {kind}")
