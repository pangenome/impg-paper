//! Debug driver for impg 9d150ec: the `impg graph` pggb engine at the CLI defaults and --deterministic,
//! with a GFA after each stage. Built as an example of an unmodified impg checkout (no impg source change).
//! Usage: stage_dump9 <fasta> <outdir> <threads>
//! Writes <outdir>/debug/filtered.paf (alignments after the filter) and the GFAs
//! 1-seqwish (transitive closure, compaction, links, unchop), 2-sorted (line sort + Ygs), 3-pass1 (POA 700 bp + lace),
//! 3-pass2-in (unchop + Ygs of pass 1, the input of pass 2), 3-pass2 (POA 1,100 bp + lace),
//! 4a-gfaffix, 4b-selfloop (self-loop run normalization), 4c-unchop, 4-final (Ygs) = `impg graph` output.
use gfasort::{gfa_parser::load_gfa_from_str, ygs::unchop_only};
use impg::commands::{align::AlnOpts, count_sequences_and_genomes, graph::{build_graph, GraphBuildConfig}};
use impg::graph::{normalize_self_loop_runs, run_gfaffix, set_deterministic_sort, sort_gfa, POA_SCORING_DEFAULT};
use impg::smooth::{smooth_gfa, SmoothConfig};
use log::info;
use std::{io, time::Instant};

// same as impg::graph::unchop_gfa (pub(crate) in 9d150ec, src/graph.rs:921-938)
fn unchop(gfa: &str) -> io::Result<String> {
    let mut g = load_gfa_from_str(gfa).map_err(|e| io::Error::other(format!("unchop: {e}")))?;
    if g.nodes.iter().filter(|n| n.is_some()).count() <= 1 {
        return Ok(gfa.to_string());
    }
    unchop_only(&mut g, 0);
    let mut out = Vec::new();
    g.write_gfa(&mut out).map_err(|e| io::Error::other(format!("unchop write: {e}")))?;
    String::from_utf8(out).map_err(io::Error::other)
}

fn main() -> io::Result<()> {
    env_logger::Builder::new().filter_level(log::LevelFilter::Info).format_timestamp_secs().init();
    let a: Vec<String> = std::env::args().collect();
    if a.len() != 4 {
        return Err(io::Error::new(io::ErrorKind::InvalidInput, "usage: stage_dump9 <fasta> <outdir> <threads>"));
    }
    let (fasta, out, threads) = (a[1].clone(), a[2].clone(), a[3].parse::<usize>().map_err(io::Error::other)?);
    let tmp = format!("{out}/tmp");
    std::fs::create_dir_all(&tmp)?;
    std::fs::create_dir_all(format!("{out}/debug"))?;
    // as main.rs initialize_threads_and_log, the temp dir setup and --deterministic
    rayon::ThreadPoolBuilder::new().num_threads(threads).stack_size(16 * 1024 * 1024).build_global().map_err(io::Error::other)?;
    set_deterministic_sort(true);
    std::env::set_var("TMPDIR", &tmp);
    seqwish::tempfile::set_dir(&tmp);
    let config = GraphBuildConfig {
        aln: AlnOpts::default().sweepga_config(threads, Some(tmp.clone()))?,
        show_progress: true,
        debug_dir: Some(format!("{out}/debug")),
        ..GraphBuildConfig::default()
    };
    let (_, n_haps) = count_sequences_and_genomes(&[fasta.clone()])?;
    info!("[stage_dump9] fasta {fasta}, out {out}, threads {threads}, n_haps {n_haps}, min_match_len {}, repeat_max {}, min_repeat_dist {}",
        config.min_match_len, config.repeat_max, config.min_repeat_dist);
    let t = Instant::now();
    let write = |name: &str, gfa: &str| -> io::Result<()> {
        std::fs::write(format!("{out}/{name}.gfa"), gfa)?;
        info!("[stage_dump9] {:.1}s wrote {name}.gfa: {} bytes, {} S lines", t.elapsed().as_secs_f64(), gfa.len(),
            gfa.lines().filter(|l| l.starts_with("S\t")).count());
        Ok(())
    };
    let mut buf = Vec::new();
    build_graph(&[fasta.clone()], &mut buf, &config)?;
    let raw = String::from_utf8(buf).map_err(io::Error::other)?;
    write("1-seqwish", &raw)?;
    // as commands::graph::pggb_from_fasta
    let mut lines: Vec<&str> = raw.lines().collect();
    lines.sort_unstable();
    let sorted = sort_gfa(&(lines.join("\n") + "\n"), threads)?;
    write("2-sorted", &sorted)?;
    let sc = |len: usize| SmoothConfig {
        target_poa_lengths: vec![len],
        max_node_length: 100,
        poa_padding_fraction: 0.001,
        scoring_params: POA_SCORING_DEFAULT,
        num_threads: threads,
        temp_dir: Some(tmp.clone()),
        pre_sorted: true,
        ..SmoothConfig::new(n_haps.max(1))
    };
    let p1 = smooth_gfa(&sorted, &sc(700))?;
    write("3-pass1", &p1)?;
    // smooth_gfa_pass with pre_sorted false runs sort_gfa(unchop_gfa(..)) first (src/smooth.rs:313-317)
    let p2in = sort_gfa(&unchop(&p1)?, threads)?;
    write("3-pass2-in", &p2in)?;
    let p2 = smooth_gfa(&p2in, &sc(1100))?;
    write("3-pass2", &p2)?;
    // as impg::graph::normalize_and_sort (src/graph.rs:948-951)
    let fx = run_gfaffix(&p2, threads)?;
    write("4a-gfaffix", &fx)?;
    let sl = normalize_self_loop_runs(fx)?;
    write("4b-selfloop", &sl)?;
    let un = unchop(&sl)?;
    write("4c-unchop", &un)?;
    write("4-final", &sort_gfa(&un, threads)?)?;
    info!("[stage_dump9] done in {:.1}s", t.elapsed().as_secs_f64());
    Ok(())
}
