// lv0probe GRAPH.gfa REF_PATH_NAME > cands.tsv
// Writes every candidate site of povu b9ac5d6 native gfa2vcf (povu-rs/src/native_gfa.rs `candidate_sites`): for each
// non-reference path, consecutive pairs of its collinear matches to the reference path (`collinear_matches`, the same
// sparse LCS) whose internal steps differ. Columns: path, ref start step, ref end step, S288C bp of the start node's first
// base and of the end node's first base, path start step, path end step, ref internal bp, path internal bp, path bp before
// the start node, path bp after the end node, path length bp, S288C bp of the path's first and last collinear match.
// Also writes, to stderr, the per-path counts and timing. collinear_matches is a line-by-line copy of povu b9ac5d6.
use std::collections::HashMap;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::time::Instant;

fn collinear_matches(reference_index: &HashMap<u64, Vec<usize>>, path: &[u64]) -> Vec<(usize, usize)> {
    #[derive(Clone, Copy)]
    struct T { ref_idx: usize, path_idx: usize, prev: Option<usize> }
    let (mut trace, mut tail_ref, mut tail_trace) = (Vec::<T>::new(), Vec::<usize>::new(), Vec::<usize>::new());
    for (path_idx, step) in path.iter().enumerate() {
        let Some(ref_positions) = reference_index.get(step) else { continue };
        for &ref_idx in ref_positions.iter().rev() {
            let len = tail_ref.partition_point(|&tail| tail < ref_idx);
            let prev = if len > 0 { Some(tail_trace[len - 1]) } else { None };
            let trace_idx = trace.len();
            trace.push(T { ref_idx, path_idx, prev });
            if len == tail_ref.len() { tail_ref.push(ref_idx); tail_trace.push(trace_idx); }
            else if ref_idx < tail_ref[len] { tail_ref[len] = ref_idx; tail_trace[len] = trace_idx; }
        }
    }
    let mut matches = Vec::with_capacity(tail_trace.len());
    let mut cursor = tail_trace.last().copied();
    while let Some(i) = cursor { matches.push((trace[i].ref_idx, trace[i].path_idx)); cursor = trace[i].prev; }
    matches.reverse();
    matches
}

/// Prototype filter: split the chain into blocks where consecutive matches skip reference and path bp that differ by more
/// than `d` bp, and drop the blocks whose matched nodes hold fewer than `w` bp, unless the block is the whole chain.
/// With `f` > 0, also drop the blocks where nodes the reference visits once hold less than `f` percent of the matched bp.
fn drop_islands(m: Vec<(usize, usize)>, pos: &[u64], ppos: &[u64], len: impl Fn(usize) -> u64, uniq: impl Fn(usize) -> bool, d: u64, w: u64, f: u64) -> Vec<(usize, usize)> {
    if d == 0 || m.is_empty() { return m; }
    let mut blocks: Vec<Vec<(usize, usize)>> = vec![vec![m[0]]];
    for x in m.windows(2) {
        let (dr, dp) = (pos[x[1].0] - pos[x[0].0], ppos[x[1].1] - ppos[x[0].1]);
        if dr.abs_diff(dp) > d { blocks.push(Vec::new()); }
        blocks.last_mut().unwrap().push(x[1]);
    }
    if blocks.len() == 1 { return m; }
    blocks.into_iter().filter(|b| {
        let mb = b.iter().map(|&(r, _)| len(r)).sum::<u64>();
        let ub = b.iter().filter(|&&(r, _)| uniq(r)).map(|&(r, _)| len(r)).sum::<u64>();
        mb >= w && ub * 100 >= f * mb
    }).flatten().collect()
}

/// Prototype B: split the chain into blocks as `drop_islands`, then keep the subsequence of blocks that maximizes matched bp
/// minus `alpha_permille`/1000 per bp of |reference skip - path skip| between consecutive kept blocks (O(blocks^2) DP).
/// `open` bp are also charged once per gap between two kept blocks.
fn chain_blocks(m: Vec<(usize, usize)>, pos: &[u64], ppos: &[u64], len: impl Fn(usize) -> u64, d: u64, alpha_permille: u64, open: u64) -> Vec<(usize, usize)> {
    if alpha_permille == 0 || m.is_empty() { return m; }
    let mut cuts = vec![0];
    for i in 1..m.len() {
        let (dr, dp) = (pos[m[i].0] - pos[m[i - 1].0], ppos[m[i].1] - ppos[m[i - 1].1]);
        if dr.abs_diff(dp) > d { cuts.push(i); }
    }
    cuts.push(m.len());
    if cuts.len() == 2 { return m; }
    // block k = m[cuts[k]..cuts[k+1]]: (ref start bp, ref end bp, path start bp, path end bp, matched bp)
    let b: Vec<(u64, u64, u64, u64, f64)> = cuts.windows(2).map(|w| {
        let (f, l) = (m[w[0]], m[w[1] - 1]);
        (pos[f.0], pos[l.0 + 1], ppos[f.1], ppos[l.1 + 1], m[w[0]..w[1]].iter().map(|&(r, _)| len(r)).sum::<u64>() as f64)
    }).collect();
    let a = alpha_permille as f64 / 1000.0;
    let mut best = vec![0f64; b.len()];
    let mut prev = vec![usize::MAX; b.len()];
    for k in 0..b.len() {
        best[k] = b[k].4;
        for l in 0..k {
            let s = best[l] + b[k].4 - open as f64 - a * (b[k].0 - b[l].1).abs_diff(b[k].2 - b[l].3) as f64;
            if s > best[k] { best[k] = s; prev[k] = l; }
        }
    }
    let mut k = (0..b.len()).max_by(|&x, &y| best[x].total_cmp(&best[y])).unwrap();
    let mut keep = vec![false; b.len()];
    loop { keep[k] = true; if prev[k] == usize::MAX { break; } k = prev[k]; }
    (0..b.len()).filter(|&k| keep[k]).flat_map(|k| m[cuts[k]..cuts[k + 1]].iter().copied()).collect()
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    assert!(a.len() == 3 || a.len() == 4, "usage: lv0probe GRAPH.gfa REF_PATH_NAME [PATH_TO_DUMP]");
    let t0 = Instant::now();
    let mut seg_id = HashMap::<String, u64>::new();
    let mut seg_len = Vec::<u64>::new();
    let mut paths = Vec::<(String, Vec<String>)>::new();
    for line in BufReader::with_capacity(1 << 24, std::fs::File::open(&a[1]).expect("open GFA")).lines() {
        let line = line.expect("read GFA");
        let f: Vec<&str> = line.splitn(4, '\t').collect();
        match f[0] {
            "S" => { seg_id.insert(f[1].to_string(), seg_len.len() as u64); seg_len.push(f[2].len() as u64); }
            "P" => paths.push((f[1].to_string(), f[2].split(',').map(str::to_string).collect())),
            _ => {}
        }
    }
    let enc = |t: &str| -> u64 {
        let (name, o) = t.split_at(t.len() - 1);
        (seg_id[name] << 1) | (o == "-") as u64
    };
    let paths: Vec<(String, Vec<u64>)> = paths.into_iter().map(|(n, s)| (n, s.iter().map(|t| enc(t)).collect())).collect();
    eprintln!("[lv0probe] {} segments, {} paths, parsed in {:.1} s", seg_len.len(), paths.len(), t0.elapsed().as_secs_f64());
    let r = paths.iter().position(|(n, _)| n.starts_with(&a[2])).expect("reference path not found");
    let reference = &paths[r].1;
    let mut pos = Vec::with_capacity(reference.len() + 1);
    let mut next = 1u64;
    for s in reference { pos.push(next); next += seg_len[(s >> 1) as usize]; }
    pos.push(next);
    let mut index = HashMap::<u64, Vec<usize>>::new();
    for (i, s) in reference.iter().enumerate() { index.entry(*s).or_default().push(i); }
    let env = |k: &str| std::env::var(k).map(|v| v.parse::<u64>().expect("integer")).unwrap_or(0);
    let (d, w, f) = (env("LV0_D"), env("LV0_W"), env("LV0_F"));
    eprintln!("[lv0probe] island filter LV0_D={d} LV0_W={w} LV0_F={f} (0 = off)");
    let plen = |p: &[u64]| -> u64 { p.iter().map(|s| seg_len[(s >> 1) as usize]).sum() };
    let mut out = BufWriter::new(std::io::stdout().lock());
    if a.len() == 3 { writeln!(out, "path\tref_start\tref_end\tref_start_bp\tref_end_bp\tpath_start\tpath_end\tref_internal_bp\tpath_internal_bp\tpath_bp_before\tpath_bp_after\tpath_len_bp\tfirst_match_bp\tlast_match_bp").unwrap(); }
    for (pi, (name, steps)) in paths.iter().enumerate() {
        if pi == r || (a.len() == 4 && *name != a[3]) { continue; }
        let m = collinear_matches(&index, steps);
        let mut ppos = Vec::with_capacity(steps.len() + 1);
        let mut acc = 0u64;
        for s in steps { ppos.push(acc); acc += seg_len[(s >> 1) as usize]; }
        ppos.push(acc);
        let m = drop_islands(m, &pos, &ppos, |r| seg_len[(reference[r] >> 1) as usize], |r| index[&reference[r]].len() == 1, d, w, f);
        let m = chain_blocks(m, &pos, &ppos, |r| seg_len[(reference[r] >> 1) as usize], d, env("LV0_A"), env("LV0_G"));
        let (fm, lm) = m.first().zip(m.last()).map(|(f, l)| (pos[f.0], pos[l.0])).unwrap_or((0, 0));
        if a.len() == 4 && *name == a[3] {
            // dump mode: every collinear match of this path (to stdout), then stop
            if std::env::var("LV0_BLOCKS").is_ok() {
                // block mode: the chain split where reference and path skips differ by more than LV0_D bp
                println!("block\tmatches\tref_start_bp\tref_end_bp\tpath_start_bp\tpath_end_bp\tmatched_bp\tmatched_bp_on_ref_unique_nodes");
                let mut b = 0;
                let mut i = 0;
                while i < m.len() {
                    let mut j = i;
                    while j + 1 < m.len() && (pos[m[j + 1].0] - pos[m[j].0]).abs_diff(ppos[m[j + 1].1] - ppos[m[j].1]) <= d.max(1) { j += 1; }
                    let mb: u64 = m[i..=j].iter().map(|&(r, _)| seg_len[(reference[r] >> 1) as usize]).sum();
                    let ub: u64 = m[i..=j].iter().filter(|&&(r, _)| index[&reference[r]].len() == 1).map(|&(r, _)| seg_len[(reference[r] >> 1) as usize]).sum();
                    println!("{b}\t{}\t{}\t{}\t{}\t{}\t{mb}\t{ub}", j - i + 1, pos[m[i].0], pos[m[j].0 + 1] - 1, ppos[m[i].1], ppos[m[j].1 + 1] - 1);
                    b += 1;
                    i = j + 1;
                }
                return;
            }
            println!("ref_step\tpath_step\tref_bp\tpath_bp\tnode\tnode_bp\tref_visits_of_node");
            let names: HashMap<u64, &String> = seg_id.iter().map(|(k, v)| (*v, k)).collect();
            for &(ri, pj) in &m {
                let s = steps[pj];
                println!("{ri}\t{pj}\t{}\t{}\t{}{}\t{}\t{}", pos[ri], ppos[pj], names[&(s >> 1)], if s & 1 == 1 { '-' } else { '+' }, seg_len[(s >> 1) as usize], index[&s].len());
            }
            return;
        }
        let mut n = 0;
        for w in m.windows(2) {
            let ((rs, ps), (re, pe)) = (w[0], w[1]);
            if re <= rs || pe <= ps || reference[rs + 1..re] == steps[ps + 1..pe] { continue; }
            n += 1;
            writeln!(out, "{name}\t{rs}\t{re}\t{}\t{}\t{ps}\t{pe}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", pos[rs], pos[re], plen(&reference[rs + 1..re]), plen(&steps[ps + 1..pe]),
                ppos[ps], acc - ppos[pe + 1], acc, fm, lm).unwrap();
        }
        eprintln!("[lv0probe] path {name}: {} steps, {} collinear matches (first ref step {:?}, last {:?}), {n} candidates, {:.1} s",
            steps.len(), m.len(), m.first().map(|x| x.0), m.last().map(|x| x.0), t0.elapsed().as_secs_f64());
    }
    eprintln!("[lv0probe] reference {} has {} steps, {} bp", paths[r].0, reference.len(), next - 1);
}
