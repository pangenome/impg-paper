# Debug-only patch of gfasort e9d9e99 src/graph_ops.rs (never committed): log each compact() round (components found,
# components merged, live nodes, seconds) to stderr.
# Usage: python3 stall-instr.py <gfasort checkout>/src/graph_ops.rs
import sys
p = sys.argv[1]; s = open(p).read()
def rep(a, b):
    global s
    assert s.count(a) == 1, a
    s = s.replace(a, b)
rep("""        let mut compacted = true;

        // Keep compacting until no more changes
        while compacted {
            compacted = false;
""", """        let mut compacted = true;
        let mut round = 0usize;

        // Keep compacting until no more changes
        while compacted {
            compacted = false;
            round += 1;
            let t = std::time::Instant::now();
            let mut merged = 0usize;
""")
rep("""            let components = self.find_simple_components();
""", """            let components = self.find_simple_components();
            let n_comp = components.len();
""")
rep("""                if component.len() >= 2 && self.merge_component_v2(&component, &mut index) {
                    compacted = true;
                }
            }
            index.write_paths(&mut self.paths);
""", """                let ok = component.len() >= 2 && self.merge_component_v2(&component, &mut index);
                if round >= 10 && round <= 12 {
                    eprintln!("[compact-dbg] round {} len {} first {:?} last {:?} merged {}", round, component.len(), component[0], component[component.len() - 1], ok);
                }
                if ok {
                    compacted = true;
                    merged += 1;
                }
            }
            index.write_paths(&mut self.paths);
            eprintln!("[compact-dbg] round {} components {} merged {} live_nodes {} {:.2}s", round, n_comp, merged, self.nodes.iter().filter(|n| n.is_some()).count(), t.elapsed().as_secs_f64());
""")
open(p, "w").write(s)
