//! Debug driver: the `impg graph` pggb engine (commands::graph::pggb_from_fasta) at the CLI defaults,
//! with a GFA written after each stage. Built as an example of an impg checkout (no impg source change).
//! Usage: stage_dump <fasta> <outdir> <threads> <target_poa_lengths, e.g. 700,1100>
//! Writes <outdir>/1-seqwish.gfa (seqwish + unchop), 1n-seqwish-norm.gfa (1 + gfaffix + sort, control),
//! 2-sorted.gfa (sorted lines + Ygs sort), 3-pass<i>.gfa (after smoothing pass i), 4-final.gfa (gfaffix + sort),
//! and <outdir>/debug/{raw,filtered}.paf from GraphBuildConfig::debug_dir.
use impg::commands::{align::AlnOpts, count_sequences_and_genomes, graph::{build_graph, GraphBuildConfig}};
use impg::graph::{normalize_and_sort, sort_gfa, POA_SCORING_DEFAULT};
use impg::smooth::{smooth_gfa, SmoothConfig};
use log::info;
use std::{io, time::Instant};

fn main() -> io::Result<()> {
    env_logger::Builder::new().filter_level(log::LevelFilter::Info).format_timestamp_secs().init();
    let a: Vec<String> = std::env::args().collect();
    if a.len() != 5 {
        return Err(io::Error::new(io::ErrorKind::InvalidInput, "usage: stage_dump <fasta> <outdir> <threads> <target_poa_lengths>"));
    }
    let (fasta, out, threads) = (a[1].clone(), a[2].clone(), a[3].parse::<usize>().map_err(io::Error::other)?);
    let lengths: Vec<usize> = a[4].split(',').map(|s| s.parse().map_err(io::Error::other)).collect::<io::Result<_>>()?;
    let tmp = format!("{out}/tmp");
    std::fs::create_dir_all(&tmp)?;
    std::fs::create_dir_all(format!("{out}/debug"))?;
    // as main.rs initialize_threads_and_log, aln_config/setup_temp_dir and `--deterministic`
    rayon::ThreadPoolBuilder::new().num_threads(threads).stack_size(16 * 1024 * 1024).build_global().map_err(io::Error::other)?;
    impg::graph::set_deterministic_sort(true);
    std::env::set_var("TMPDIR", &tmp);
    seqwish::tempfile::set_dir(&tmp);
    let config = GraphBuildConfig {
        aln: AlnOpts::default().sweepga_config(threads, Some(tmp.clone()))?,
        show_progress: false,
        debug_dir: Some(format!("{out}/debug")),
        ..GraphBuildConfig::default()
    };
    let (_, n_haps) = count_sequences_and_genomes(&[fasta.clone()])?;
    info!("[stage_dump] fasta {fasta}, out {out}, threads {threads}, target_poa_lengths {lengths:?}, n_haps {n_haps}, min_match_len {}", config.min_match_len);
    let t = Instant::now();
    let write = |name: &str, gfa: &str| -> io::Result<()> {
        std::fs::write(format!("{out}/{name}"), gfa)?;
        info!("[stage_dump] {:.1}s wrote {name}: {} bytes, {} S lines", t.elapsed().as_secs_f64(), gfa.len(), gfa.lines().filter(|l| l.starts_with("S\t")).count());
        Ok(())
    };
    let mut buf = Vec::new();
    build_graph(&[fasta.clone()], &mut buf, &config)?;
    let raw = String::from_utf8(buf).map_err(io::Error::other)?;
    write("1-seqwish.gfa", &raw)?;
    write("1n-seqwish-norm.gfa", &normalize_and_sort(raw.clone(), threads)?)?;
    let mut lines: Vec<&str> = raw.lines().collect();
    lines.sort_unstable();
    let mut cur = sort_gfa(&(lines.join("\n") + "\n"), threads)?;
    write("2-sorted.gfa", &cur)?;
    for (i, &len) in lengths.iter().enumerate() {
        let sc = SmoothConfig {
            target_poa_lengths: vec![len],
            max_node_length: 100,
            poa_padding_fraction: 0.001,
            scoring_params: POA_SCORING_DEFAULT,
            num_threads: threads,
            temp_dir: Some(tmp.clone()),
            pre_sorted: i == 0,
            ..SmoothConfig::new(n_haps)
        };
        cur = smooth_gfa(&cur, &sc)?;
        write(&format!("3-pass{}.gfa", i + 1), &cur)?;
    }
    write("4-final.gfa", &normalize_and_sort(cur, threads)?)?;
    info!("[stage_dump] done in {:.1}s", t.elapsed().as_secs_f64());
    Ok(())
}
