// Mash distance between every two PanSN haplotypes (SAMPLE#HAP) of a FASTA, with the sketches sweepga 81ee448 uses for
// `--sparsify tree/giant`: one sketch per contig (KmerSketch::from_sequence), merged per haplotype (merge_sketches).
// Usage: mashdist FASTA [K=15] [SKETCH=1000] > TSV (hap1, hap2, jaccard, mash_distance)
use anyhow::{ensure, Context, Result};
use rayon::prelude::*;
use std::io::{BufRead, BufReader};
use sweepga::{knn_graph::merge_sketches, mash::KmerSketch};

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 2, "usage: mashdist FASTA [K=15] [SKETCH=1000]");
    let k: usize = a.get(2).map_or(Ok(15), |s| s.parse())?;
    let s: usize = a.get(3).map_or(Ok(1000), |s| s.parse())?;
    let mut recs: Vec<(String, Vec<u8>)> = Vec::new();
    for line in BufReader::new(std::fs::File::open(&a[1]).with_context(|| format!("opening {}", a[1]))?).lines() {
        let line = line?;
        if let Some(h) = line.strip_prefix('>') {
            let n = h.split_whitespace().next().unwrap_or("");
            ensure!(n.split('#').count() >= 3, "contig {n} is not SAMPLE#HAP#CONTIG");
            recs.push((n.to_string(), Vec::new()));
        } else {
            recs.last_mut().context("sequence before the first header")?.1.extend_from_slice(line.trim_end().as_bytes());
        }
    }
    eprintln!("[mashdist] {}: {} contigs, {} bp, k {k}, sketch {s}", a[1], recs.len(), recs.iter().map(|r| r.1.len()).sum::<usize>());
    let sk: Vec<KmerSketch> = recs.par_iter().map(|(_, q)| KmerSketch::from_sequence(q, k, s)).collect();
    let mut haps: Vec<(String, Vec<&KmerSketch>)> = Vec::new();
    for ((n, _), x) in recs.iter().zip(&sk) {
        let h = n.split('#').take(2).collect::<Vec<_>>().join("#");
        match haps.iter_mut().find(|(g, _)| *g == h) {
            Some(g) => g.1.push(x),
            None => haps.push((h, vec![x])),
        }
    }
    let hs: Vec<KmerSketch> = haps.iter().map(|(_, p)| merge_sketches(p, s)).collect();
    eprintln!("[mashdist] {} haplotypes, {} pairs", hs.len(), hs.len() * (hs.len() - 1) / 2);
    println!("hap1\thap2\tjaccard\tmash_distance");
    for i in 0..hs.len() {
        for j in i + 1..hs.len() {
            println!("{}\t{}\t{:.6}\t{:.6}", haps[i].0, haps[j].0, hs[i].jaccard(&hs[j]), hs[i].mash_distance(&hs[j]));
        }
    }
    Ok(())
}
