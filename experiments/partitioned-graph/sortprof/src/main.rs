// Usage: sortprof GFA THREADS [det|hogwild] [OUT.gfa]. Time each step of impg's final sort (gfasort "Ygs") on one GFA, as impg runs it:
// YgsParams::from_graph, path SGD with SGD_THREADS threads, groom, topological sort, GFA write.
use std::time::Instant;
fn main() -> std::io::Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let (path, threads): (&str, usize) = (&a[1], a[2].parse().expect("threads"));
    let deterministic = a.get(3).is_some_and(|x| x == "det");
    let out_path = a.get(4).cloned();
    let t = Instant::now();
    let text = std::fs::read_to_string(path)?;
    let mut g = gfasort::load_gfa_from_str(&text).map_err(|e| std::io::Error::other(format!("{e}")))?;
    drop(text);
    eprintln!("load {:.1}s nodes {}", t.elapsed().as_secs_f64(), g.nodes.iter().filter(|n| n.is_some()).count());
    let t = Instant::now();
    let mut p = gfasort::YgsParams::from_graph(&g, 0, threads);
    p.path_sgd.deterministic = deterministic;
    eprintln!("params {:.1}s min_term_updates {} iter_max {} space {}", t.elapsed().as_secs_f64(), p.path_sgd.min_term_updates, p.path_sgd.iter_max, p.path_sgd.space);
    let t = Instant::now();
    gfasort::sgd_sort_only(&mut g, p.path_sgd.clone(), 0);
    eprintln!("Y sgd threads {} {:.1}s", threads, t.elapsed().as_secs_f64());
    let t = Instant::now();
    gfasort::groom_only(&mut g, 0);
    eprintln!("g groom {:.1}s", t.elapsed().as_secs_f64());
    let t = Instant::now();
    gfasort::topological_sort_only(&mut g, 0);
    eprintln!("s topo {:.1}s", t.elapsed().as_secs_f64());
    let t = Instant::now();
    let mut out = Vec::new();
    g.write_gfa(&mut out).map_err(|e| std::io::Error::other(format!("{e}")))?;
    eprintln!("write {:.1}s {} bytes", t.elapsed().as_secs_f64(), out.len());
    if let Some(o) = out_path { std::fs::write(o, &out)?; }
    Ok(())
}
