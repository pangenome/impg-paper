// Temporary: FastGA-type TPA from a PAF with one indel, trace spacing 100
use std::process::Command;
fn dna(len: usize, seed: u64) -> Vec<u8> { let mut s = seed; (0..len).map(|_| { s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); b"ACGT"[((s >> 33) % 4) as usize] }).collect() }
#[test]
fn report() {
    use tpa::{ComplexityMetric as M, TracepointType as T};
    for (tn, tt, mm, mx) in [("EB", T::Standard, M::EditDistance, 32), ("DB", T::Standard, M::DiagonalDistance, 32), ("EBvar", T::Variable, M::EditDistance, 32), ("DBvar", T::Variable, M::DiagonalDistance, 32), ("EBmix", T::Mixed, M::EditDistance, 32), ("DBmix", T::Mixed, M::DiagonalDistance, 32), ("FL", T::Fastga, M::EditDistance, 100)] {
    for strand in ['+', '-'] { for (op, n) in [('D', 90), ('D', 150), ('D', 300), ('I', 90), ('I', 150), ('I', 300)] {
        let d = tempfile::TempDir::new().unwrap(); let p = d.path();
        let t = dna(3000, 7); let ins = dna(n, 9);
        let (a, b) = (1000, if op == 'D' { 1000 + n } else { 1000 });
        let mut q = t[..a].to_vec(); if op == 'I' { q.extend(&ins); } q.extend(&t[b..]);
        let ql = q.len();
        if strand == '-' { q.reverse(); for c in q.iter_mut() { *c = match *c { b'A' => b'T', b'C' => b'G', b'G' => b'C', _ => b'A' }; } }
        std::fs::write(p.join("s.fa"), format!(">q\n{}\n>t\n{}\n", String::from_utf8_lossy(&q), String::from_utf8_lossy(&t))).unwrap();
        std::fs::write(p.join("a.paf"), format!("q\t{ql}\t0\t{ql}\t{strand}\tt\t3000\t0\t3000\t{}\t{}\t60\tcg:Z:1000={n}{op}{}=\n", 3000 - (b - a), ql.max(3000), 3000 - b)).unwrap();
        tpa::paf_to_tpa(p.join("a.paf").to_str().unwrap(), p.join("a.tpa").to_str().unwrap(), tpa::CompressionConfig { tp_type: tt, complexity_metric: mm, max_complexity: mx, ..tpa::CompressionConfig::default() }).unwrap();
        for r in ["t:0-3000", "t:500-800", "t:2000-2500"] {
            let run = |f: &str| { let o = Command::new(env!("CARGO_BIN_EXE_impg")).current_dir(p).args(["query", "-a", f, "--sequence-files", "s.fa", "-r", r, "--no-merge", "-o", "bed", "-v", "0"]).output().unwrap(); let s = String::from_utf8_lossy(&o.stdout).lines().filter(|l| l.starts_with("q\t")).map(|l| l.split('\t').take(3).collect::<Vec<_>>().join(" ")).collect::<Vec<_>>().join("; "); if o.status.success() { s } else { format!("FAIL {}", String::from_utf8_lossy(&o.stderr).lines().last().unwrap_or("")) } };
            let (x, y) = (run("a.paf"), run("a.tpa")); println!("ROW {tn} {strand} {n}{op} {r} PAF [{x}] TPA [{y}] {}", if x == y { "same" } else { "DIFF" });
        } } }
    }
}
