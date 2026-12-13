# Add [instr] eprintln lines to seqwish src/transclosure.rs (rust-3 0a7e580): seed counts per batch, each worker exit
# (idle counter, queue lengths), and the manager queue state every 5 s. Debug copy only, never committed to seqwish.
# Usage: python3 instr.py <seqwish checkout>/src/transclosure.rs
import sys
p=sys.argv[1]; s=open(p).read()
def rep(a,b):
    global s
    assert s.count(a)==1, a
    s=s.replace(a,b)
rep("""        // Parallel BFS — discovery only, spanning tree edges only
""","""        eprintln!("[instr] {}-{} seeds: todo_out={} todo(manager-private)={}", chunk_start, chunk_end, todo_out.len(), todo.len());
        // Parallel BFS — discovery only, spanning tree edges only
""")
rep("""                                if empty_count > 1000 {
                                    break;""","""                                if empty_count > 1000 {
                                    eprintln!("[instr] {:.3}s worker {} exits: empty_count={} todo_out={} todo_in={}", start_time.elapsed().as_secs_f64(), _worker_idx, empty_count, todo_out.len(), todo_in.len());
                                    break;""")
rep("""                let mut empty_count = 0;
                loop {
                    let mut did_work = false;""","""                let mut empty_count = 0;
                let mut last = std::time::Instant::now();
                loop {
                    if last.elapsed().as_secs() >= 5 {
                        last = std::time::Instant::now();
                        eprintln!("[instr] {:.3}s manager: todo={} todo_in={} todo_out={} active={}", start_time.elapsed().as_secs_f64(), todo.len(), todo_in.len(), todo_out.len(), active_workers_mgr.load(Ordering::SeqCst));
                    }
                    let mut did_work = false;""")
open(p,"w").write(s)
