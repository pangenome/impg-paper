// Compare two coitrees builds linked into one binary: `cb` (base, 05a282d) and `cn` (a candidate).
//   harness prop SCALE SEEDS          property check: identical nodes, root_idx, height, queries, iteration
//   harness bench IMPL TREE META N SEED NQ   one build + NQ queries; prints one TSV row
// IMPL: base|new. TREE: basic|simd (simd = AVXCOITree under avx2, NeonCOITree under neon).
// META: unit (no metadata) | qm (40-byte struct laid out like impg's QueryMetadata) | u32.
use rand::{rngs::StdRng, Rng, SeedableRng};
use std::fmt::Debug;
use std::time::Instant;

#[derive(Clone, Copy, Default, PartialEq, Debug)]
pub struct Qm {
    query_id: u32,
    target_start: i32,
    target_end: i32,
    query_start: i32,
    query_end: i32,
    alignment_file_index: u32,
    strand_and_data_offset: u64,
    data_bytes: usize,
}

pub trait Meta: Clone + Copy + Default + PartialEq + Debug + Send + Sync + 'static {
    fn make(i: usize) -> Self;
    fn key(&self) -> u64;
}
impl Meta for () {
    fn make(_: usize) -> Self {}
    fn key(&self) -> u64 { 1 }
}
impl Meta for u32 {
    fn make(i: usize) -> Self { i as u32 }
    fn key(&self) -> u64 { *self as u64 }
}
impl Meta for Qm {
    fn make(i: usize) -> Self {
        Qm { query_id: i as u32, target_start: 1, target_end: 2, query_start: 3, query_end: 4, alignment_file_index: 5, strand_and_data_offset: i as u64 * 7, data_bytes: i }
    }
    fn key(&self) -> u64 { self.strand_and_data_offset }
}

#[derive(Clone)]
pub struct Iv<T> {
    first: i32,
    last: i32,
    meta: T,
}

pub type Hit<T> = (i32, i32, T);
// trees (base or candidate) whose iterator yielded a different number of items than len()
pub static ITER_LEN_MISMATCH: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

macro_rules! crate_impls {
    ($c:ident) => {
        impl<T: Clone> $c::GenericInterval<T> for Iv<T> {
            fn first(&self) -> i32 { self.first }
            fn last(&self) -> i32 { self.last }
            fn metadata(&self) -> &T { &self.meta }
        }
    };
}
crate_impls!(cb);
crate_impls!(cn);

// One module per (crate, tree type): build, dump, query, sorted query, iterate.
macro_rules! tree_impls {
    ($m:ident, $c:ident, $tree:ident, $querent:ident) => {
        pub mod $m {
            use super::*;
            use $c::{IntervalTree, SortedQuerent};
            pub type Tree<T, I> = $c::$tree<T, I>;
            pub fn build<T: Meta, I: $c::IntWithMax>(ivs: &[Iv<T>]) -> Tree<T, I> { Tree::<T, I>::new(ivs) }
            pub fn dump<T: Meta, I: $c::IntWithMax>(t: &Tree<T, I>) -> String { format!("{:?}", t.raw_dump()) }
            pub fn query<T: Meta, I: $c::IntWithMax>(t: &Tree<T, I>, q: &[(i32, i32)]) -> (Vec<Vec<Hit<T>>>, Vec<usize>, Vec<(usize, usize)>) {
                let mut hits = Vec::with_capacity(q.len());
                for &(a, b) in q {
                    let mut h = Vec::new();
                    t.query(a, b, |n| h.push((n.first, n.last, n.metadata.clone())));
                    hits.push(h);
                }
                let counts = q.iter().map(|&(a, b)| t.query_count(a, b)).collect();
                let cov = q.iter().map(|&(a, b)| t.coverage(a, b)).collect();
                (hits, counts, cov)
            }
            pub fn sorted_query<T: Meta, I: $c::IntWithMax>(t: &Tree<T, I>, q: &[(i32, i32)]) -> Vec<Vec<Hit<T>>> {
                let mut qs = q.to_vec();
                qs.sort();
                let mut s = $c::$querent::new(t);
                qs.iter().map(|&(a, b)| { let mut h = Vec::new(); s.query(a, b, |n| h.push((n.first, n.last, n.metadata.clone()))); h }).collect()
            }
            // next() in a loop, not collect(): the SIMD iterators of 05a282d can yield more items than len(),
            // and then size_hint() underflows (a bug present in base, see ITER_LEN_MISMATCH)
            pub fn iter<T: Meta, I: $c::IntWithMax>(t: &Tree<T, I>) -> Vec<Hit<T>> {
                let (mut v, mut it, cap) = (Vec::new(), t.iter(), 2 * t.len() + 16);
                while let Some(x) = it.next() {
                    v.push((x.first, x.last, x.metadata.clone()));
                    if v.len() > cap { break; }
                }
                if v.len() != t.len() { ITER_LEN_MISMATCH.fetch_add(1, std::sync::atomic::Ordering::Relaxed); }
                v
            }
            pub fn bench_query<T: Meta, I: $c::IntWithMax>(t: &Tree<T, I>, q: &[(i32, i32)]) -> u64 {
                let mut s = 0u64;
                for &(a, b) in q {
                    t.query(a, b, |n| s = s.wrapping_add(n.metadata.key()).wrapping_add(n.first as u64));
                    s = s.wrapping_add(t.query_count(a, b) as u64);
                }
                s
            }
        }
    };
}
tree_impls!(base_basic, cb, BasicCOITree, BasicSortedQuerent);
tree_impls!(new_basic, cn, BasicCOITree, BasicSortedQuerent);
#[cfg(target_feature = "avx2")]
tree_impls!(base_simd, cb, AVXCOITree, AVXSortedQuerent);
#[cfg(target_feature = "avx2")]
tree_impls!(new_simd, cn, AVXCOITree, AVXSortedQuerent);
#[cfg(target_feature = "neon")]
tree_impls!(base_simd, cb, NeonCOITree, NeonSortedQuerent);
#[cfg(target_feature = "neon")]
tree_impls!(new_simd, cn, NeonCOITree, NeonSortedQuerent);

fn simd_name() -> &'static str {
    if cfg!(target_feature = "avx2") { "AVXCOITree(avx.rs)" } else if cfg!(target_feature = "neon") { "NeonCOITree(neon.rs)" } else { "none" }
}

// Interval sets of several shapes. Regimes 1-3 make many intervals with equal first and last.
fn gen<T: Meta>(rng: &mut StdRng, n: usize, regime: u32) -> Vec<Iv<T>> {
    (0..n)
        .map(|i| {
            let (a, len) = match regime {
                0 => (rng.gen_range(0..10_000_000), rng.gen_range(0..10_000)),
                1 => (rng.gen_range(0..20), rng.gen_range(0..5)),
                2 => (7, 3),
                3 => (rng.gen_range(-1000..1000), rng.gen_range(0..2_000_000)),
                4 => ((i as i32) * 10, 15),
                _ => (((n - i) as i32) * 3, rng.gen_range(0..4)),
            };
            Iv { first: a, last: a + len, meta: T::make(i) }
        })
        .collect()
}

fn queries(rng: &mut StdRng, k: usize, lo: i32, hi: i32, maxlen: i32) -> Vec<(i32, i32)> {
    (0..k).map(|_| { let a = rng.gen_range(lo..hi); (a, a + rng.gen_range(0..maxlen)) }).collect()
}

fn brute<T: Meta>(ivs: &[Iv<T>], a: i32, b: i32) -> Vec<(i32, i32, u64)> {
    let mut v: Vec<_> = ivs.iter().filter(|x| x.first <= b && x.last >= a).map(|x| (x.first, x.last, x.meta.key())).collect();
    v.sort();
    v
}

macro_rules! check_pair {
    ($b:ident, $n:ident, $T:ty, $I:ty, $ivs:expr, $q:expr, $label:expr, $fail:ident, $checked:ident) => {{
        let tb = $b::build::<$T, $I>($ivs);
        let tn = $n::build::<$T, $I>($ivs);
        let mut bad = Vec::new();
        if $b::dump(&tb) != $n::dump(&tn) { bad.push("nodes/root_idx/height"); }
        let (hb, cb_, vb) = $b::query(&tb, $q);
        let (hn, cn_, vn) = $n::query(&tn, $q);
        if hb != hn { bad.push("query hits (order included)"); }
        if cb_ != cn_ { bad.push("query_count"); }
        if vb != vn { bad.push("coverage"); }
        if $b::sorted_query(&tb, $q) != $n::sorted_query(&tn, $q) { bad.push("sorted querent"); }
        if $b::iter(&tb) != $n::iter(&tn) { bad.push("iteration"); }
        // candidate against brute force, so a bug shared by base and candidate also shows
        for (k, &(a, b)) in $q.iter().enumerate() {
            let mut got: Vec<_> = hn[k].iter().map(|h| (h.0, h.1, h.2.key())).collect();
            got.sort();
            if got != brute($ivs, a, b) || cn_[k] != got.len() { bad.push("candidate vs brute force"); break; }
        }
        $checked += 1;
        if !bad.is_empty() { eprintln!("FAIL {} {:?}", $label, bad); $fail += 1; }
    }};
}

fn prop(scale: usize, seeds: u64) {
    let mut sizes: Vec<usize> = vec![0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 15, 16, 17, 23, 24, 25, 31, 32, 33, 63, 64, 65, 100, 127, 128, 129, 255, 256, 257, 511, 512, 513, 1000, 1023, 1024, 1025, 4095, 4096, 4097, 10_000];
    for &s in &[100_000usize, 1_000_000] { if s <= scale { sizes.push(s); } }
    eprintln!("[prop] simd tree: {}, debug_assertions: {}, sizes {:?}, seeds {}", simd_name(), cfg!(debug_assertions), sizes, seeds);
    let (mut fail, mut checked) = (0usize, 0usize);
    let t0 = Instant::now();
    for &n in &sizes {
        for seed in 0..(if n >= 100_000 { 1 } else { seeds }) {
            for regime in 0..6u32 {
                let mut rng = StdRng::seed_from_u64(seed * 1000 + regime as u64 + n as u64 * 7919);
                let q: Vec<(i32, i32)> = { let mut v = queries(&mut rng, if n >= 100_000 { 200 } else { 300 }, -2000, 10_000_100, 20_000); v.extend(queries(&mut rng, 100, -5, 30, 6)); v };
                let iu: Vec<Iv<u32>> = gen(&mut rng, n, regime);
                let lab = format!("n={n} seed={seed} regime={regime}");
                check_pair!(base_basic, new_basic, u32, u32, &iu, &q, format!("basic u32/u32 {lab}"), fail, checked);
                check_pair!(base_basic, new_basic, u32, usize, &iu, &q, format!("basic u32/usize {lab}"), fail, checked);
                let iq: Vec<Iv<Qm>> = iu.iter().enumerate().map(|(i, x)| Iv { first: x.first, last: x.last, meta: Qm::make(i) }).collect();
                check_pair!(base_basic, new_basic, Qm, u32, &iq, &q, format!("basic Qm/u32 {lab}"), fail, checked);
                #[cfg(any(target_feature = "avx2", target_feature = "neon"))]
                {
                    check_pair!(base_simd, new_simd, u32, u32, &iu, &q, format!("simd u32/u32 {lab}"), fail, checked);
                    check_pair!(base_simd, new_simd, Qm, u32, &iq, &q, format!("simd Qm/u32 {lab}"), fail, checked);
                }
            }
        }
        eprintln!("[prop] {:>8.1}s n={n} done, checked {checked} tree pairs, failed {fail}, trees with iterator count != len so far {}", t0.elapsed().as_secs_f64(), ITER_LEN_MISMATCH.load(std::sync::atomic::Ordering::Relaxed));
    }
    println!("PROP checked={checked} failed={fail} simd={} debug_assertions={} iter_len_mismatch_trees={}", simd_name(), cfg!(debug_assertions), ITER_LEN_MISMATCH.load(std::sync::atomic::Ordering::Relaxed));
    if fail > 0 { std::process::exit(1); }
}

fn status_kib(key: &str) -> u64 {
    let s = std::fs::read_to_string("/proc/self/status").expect("read /proc/self/status");
    let l = s.lines().find(|l| l.starts_with(key)).unwrap_or_else(|| panic!("{key} not in /proc/self/status"));
    l.split_whitespace().nth(1).unwrap().parse().unwrap()
}

macro_rules! bench_one {
    ($m:ident, $T:ty, $n:expr, $seed:expr, $nq:expr, $tag:expr) => {{
        let mut rng = StdRng::seed_from_u64($seed);
        let ivs: Vec<Iv<$T>> = (0..$n).map(|i| { let a = rng.gen_range(0..1_000_000_000); Iv { first: a, last: a + rng.gen_range(0..10_000), meta: <$T>::make(i) } }).collect();
        let q = queries(&mut rng, $nq, 0, 1_000_000_000, 10_000);
        // reset the high-water mark, so peak minus the RSS before construction is what construction added
        std::fs::write("/proc/self/clear_refs", "5").expect("reset VmHWM via /proc/self/clear_refs");
        let rss0 = status_kib("VmRSS:");
        let t = Instant::now();
        let tree = $m::build::<$T, u32>(&ivs);
        let build_s = t.elapsed().as_secs_f64();
        let hwm = status_kib("VmHWM:");
        let t = Instant::now();
        let ck = $m::bench_query::<$T, u32>(&tree, &q);
        let query_s = t.elapsed().as_secs_f64();
        let meta_bytes = std::mem::size_of::<$T>();
        println!("{}\t{}\t{}\t{:.6}\t{}\t{}\t{}\t{:.6}\t{}\t{}", $tag, $n, std::mem::size_of_val(&ivs[0]), build_s, rss0, hwm, hwm - rss0, query_s, ck, meta_bytes);
    }};
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    match a.get(1).map(|s| s.as_str()) {
        Some("prop") => prop(a[2].parse().unwrap(), a[3].parse().unwrap()),
        Some("bench") => {
            let (imp, tree, meta) = (a[2].as_str(), a[3].as_str(), a[4].as_str());
            let n: usize = a[5].parse().unwrap();
            let seed: u64 = a[6].parse().unwrap();
            let nq: usize = a[7].parse().unwrap();
            let tag = format!("{imp}\t{tree}\t{meta}");
            eprintln!("[bench] {} start {tag} n={n} seed={seed} nq={nq} simd={}", chrono_now(), simd_name());
            match (imp, tree, meta) {
                ("base", "basic", "unit") => bench_one!(base_basic, (), n, seed, nq, tag),
                ("new", "basic", "unit") => bench_one!(new_basic, (), n, seed, nq, tag),
                ("base", "basic", "qm") => bench_one!(base_basic, Qm, n, seed, nq, tag),
                ("new", "basic", "qm") => bench_one!(new_basic, Qm, n, seed, nq, tag),
                #[cfg(any(target_feature = "avx2", target_feature = "neon"))]
                ("base", "simd", "unit") => bench_one!(base_simd, (), n, seed, nq, tag),
                #[cfg(any(target_feature = "avx2", target_feature = "neon"))]
                ("new", "simd", "unit") => bench_one!(new_simd, (), n, seed, nq, tag),
                #[cfg(any(target_feature = "avx2", target_feature = "neon"))]
                ("base", "simd", "qm") => bench_one!(base_simd, Qm, n, seed, nq, tag),
                #[cfg(any(target_feature = "avx2", target_feature = "neon"))]
                ("new", "simd", "qm") => bench_one!(new_simd, Qm, n, seed, nq, tag),
                x => panic!("unknown bench combination {x:?} (simd tree in this build: {})", simd_name()),
            }
            eprintln!("[bench] {} end {tag} n={n}", chrono_now());
        }
        Some("which") => println!("simd tree: {}", simd_name()),
        _ => panic!("usage: harness prop SCALE SEEDS | harness bench IMPL TREE META N SEED NQ | harness which"),
    }
}

fn chrono_now() -> String {
    let d = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).unwrap();
    format!("epoch={:.3}", d.as_secs_f64())
}
