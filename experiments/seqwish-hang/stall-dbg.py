# Debug-only patch of impg 77172f9 src/smooth.rs (never committed to impg): with IMPG_DUMP_PASS_GFA=<dir>, write each
# smoothing pass input GFA to <dir>/pass-<target_poa_length>.gfa, and log the time of unchop and of sort in step 1.
# Usage: python3 stall-dbg.py <impg checkout>/src/smooth.rs
import sys
p = sys.argv[1]; s = open(p).read()
a = """        sort_gfa(&unchop_gfa(gfa_content)?, config.num_threads)?
"""
b = """        if let Ok(d) = std::env::var("IMPG_DUMP_PASS_GFA") {
            let f = format!("{d}/pass-{target_poa_length}.gfa");
            std::fs::write(&f, gfa_content)?;
            info!("[smooth-dbg] wrote {f} ({} bytes)", gfa_content.len());
        }
        let t = std::time::Instant::now();
        let u = unchop_gfa(gfa_content)?;
        info!("[smooth-dbg] unchop {:.1}s ({} -> {} bytes)", t.elapsed().as_secs_f64(), gfa_content.len(), u.len());
        let t = std::time::Instant::now();
        let r = sort_gfa(&u, config.num_threads)?;
        info!("[smooth-dbg] sort {:.1}s", t.elapsed().as_secs_f64());
        r
"""
assert s.count(a) == 1
open(p, "w").write(s.replace(a, b))
