# Add per-phase timers and RSS/HWM readings to a copy of coitrees src/nosimd.rs (profiling only, never committed).
# Each phase prints "[veb-phase]\tNAME\tseconds\tVmRSS_kib\tVmHWM_kib" to stderr when it ends.
# Phases: collect (intervals -> nodes), sort, traverse, idx_setup, recursion, revidx, then the variant's own
# reorder phases, marked in its source by "// PHASE: name" comments (branch: remap, permute).
# Usage: python3 03c-instrument.py FILE
import sys
p = sys.argv[1]
s = open(p).read()
macro = '''macro_rules! phase {
    ($t:ident, $name:expr) => {{
        let st = std::fs::read_to_string("/proc/self/status").expect("read /proc/self/status");
        let g = |k: &str| st.lines().find(|l| l.starts_with(k)).expect("status key").split_whitespace().nth(1).expect("value").to_string();
        eprintln!("[veb-phase]\\t{}\\t{:.6}\\t{}\\t{}", $name, $t.elapsed().as_secs_f64(), g("VmRSS:"), g("VmHWM:"));
        $t = std::time::Instant::now();
    }};
}
'''
def rep(a, b):
    global s
    if s.count(a) != 1:
        raise SystemExit(f"anchor found {s.count(a)} times in {p}: {a!r}")
    s = s.replace(a, b)
u = s.index("\nuse ") + 1   # after the file's inner doc comments and attributes, which must come first
s = s[:u] + macro + s[u:]
rep("        let nodes: Vec<IntervalNode<T, I>> = intervals\n", "        #[allow(unused_assignments)]\n        let mut tp = std::time::Instant::now();\n        let nodes: Vec<IntervalNode<T, I>> = intervals\n")
rep("        let (nodes, root_idx, height) = veb_order(nodes);\n", "        phase!(tp, \"collect\");\n        let (nodes, root_idx, height) = veb_order(nodes);\n")
start = "    #[allow(unused_assignments)]\n    let mut now = std::time::Instant::now();\n"
clone = "    // let now = Instant::now();\n    let mut veb_nodes = nodes.clone();\n"
if clone in s:  # base: time the clone on its own
    rep(clone, start + "    let mut veb_nodes = nodes.clone();\n    phase!(now, \"clone\");\n")
else:
    rep("    // let now = Instant::now();\n    let n = nodes.len();\n", start + "    let n = nodes.len();\n")
rep('    // eprintln!("sorting nodes: {}s", now.elapsed().as_millis() as f64 / 1000.0);\n', '    phase!(now, "sort");\n')
rep('    // eprintln!("traversing: {}s", now.elapsed().as_millis() as f64 / 1000.0);\n', '    phase!(now, "traverse");\n')
rep('    // let now = Instant::now();\n    let root_idx = veb_order_recursion(', '    phase!(now, "idx_setup");\n    let root_idx = veb_order_recursion(')
rep('    // eprintln!("computing order: {}s", now.elapsed().as_millis() as f64 / 1000.0);\n', '    phase!(now, "recursion");\n')
# phase markers for the base and branch sources, which have none of their own
known = [
    ("    // put nodes in vEB order\n", "    // PHASE: revidx\n    // put nodes in vEB order\n"),
    ("        veb_nodes[i.to_usize()] = node;\n    }\n", "        veb_nodes[i.to_usize()] = node;\n    }\n    // PHASE: scatter\n"),
    ("    // Put nodes in vEB order in place, instead", "    // PHASE: revidx\n    // Put nodes in vEB order in place, instead"),
    ("        }\n    }\n\n    let root_idx = revidx[root_idx.to_usize()].to_usize();\n\n    // Element k", "        }\n    }\n    // PHASE: remap\n\n    let root_idx = revidx[root_idx.to_usize()].to_usize();\n\n    // Element k"),
    ("            revidx.swap(i, j);\n        }\n    }\n", "            revidx.swap(i, j);\n        }\n    }\n    // PHASE: permute\n"),
    # variants.py: fused, holdone
    ("    let root_idx = revidx[root_idx.to_usize()].to_usize();\n\n    // Put nodes in vEB order in place, in one pass.", "    // PHASE: revidx\n    let root_idx = revidx[root_idx.to_usize()].to_usize();\n\n    // Put nodes in vEB order in place, in one pass."),
    ("            remap_children(&mut nodes[k], revidx);\n            if s == i {\n                break;\n            }\n            k = s;\n        }\n    }\n", "            remap_children(&mut nodes[k], revidx);\n            if s == i {\n                break;\n            }\n            k = s;\n        }\n    }\n    // PHASE: fused_permute_remap\n"),
    ("    for node in nodes.iter_mut() {\n        remap_children(node, revidx);\n    }\n", "    // PHASE: revidx\n    for node in nodes.iter_mut() {\n        remap_children(node, revidx);\n    }\n    // PHASE: remap\n"),
    ("            std::ptr::write(p.add(k), held);\n        }\n    }\n", "            std::ptr::write(p.add(k), held);\n        }\n    }\n    // PHASE: permute\n"),
    # variants.py: hybrid, orderlist
    ("    let root_idx = revidx[root_idx.to_usize()].to_usize();\n\n    // When a node is no larger", "    // PHASE: revidx\n    let root_idx = revidx[root_idx.to_usize()].to_usize();\n\n    // When a node is no larger"),
    ("        debug_assert!(compute_tree_size(&veb_nodes, root_idx) == n);\n        return", "        // PHASE: gather\n        debug_assert!(compute_tree_size(&veb_nodes, root_idx) == n);\n        return"),
    ("    drop(seen);\n", "    // PHASE: cycle_list\n    drop(seen);\n"),
    ("                std::ptr::copy_nonoverlapping(p.add(s), p.add(k), 1);\n            }\n        }\n    }\n", "                std::ptr::copy_nonoverlapping(p.add(s), p.add(k), 1);\n            }\n        }\n    }\n    // PHASE: move\n"),
]
for a, b in known:
    if s.count(a) == 1:
        s = s.replace(a, b)
import re
s, k = re.subn(r'\n(\s*)// PHASE: (\w+)\n', lambda m: f'\n{m.group(1)}phase!(now, "{m.group(2)}");\n', s)
if k == 0:
    raise SystemExit("no '// PHASE: name' markers in " + p)
open(p, "w").write(s)
print(f"instrumented {p}: {k} variant phase markers")
