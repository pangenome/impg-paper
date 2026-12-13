//! Rebuild the CIGAR of every FastGA alignment from its own tracepoints (the T and X lines of a .1aln, as ONEview
//! prints them), with the tracepoints crate code that impg uses (tracepoints_to_cigar_fastga_with_aligner), under a
//! chosen WFA2 distance. Writes a PAF: columns 1-12 copied from the ALNtoPAF -x PAF of the same .1aln (same record
//! order), the rebuilt CIGAR as cg:Z:. Checks that each rebuilt CIGAR spans exactly the record's a and b intervals.
//! For reverse records the CIGAR is reversed (complement=true), as impg does, to match the ALNtoPAF orientation.
//! Sequences are uppercased (the FASTA is soft-masked; FastGA ignores case, WFA does not).
//! Usage: tp-realign ONEVIEW.txt FASTA.gz ALNTOPAF.paf edit|affine:X,O,E > out.paf
use lib_wfa2::affine_wavefront::Distance;
use std::{collections::HashMap, io::{BufRead, BufReader, Read, Write}};

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|&c| match c.to_ascii_uppercase() { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', _ => b'N' }).collect()
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    assert!(a.len() == 5, "usage: tp-realign ONEVIEW.txt FASTA.gz ALNTOPAF.paf edit|affine:X,O,E");
    let dist = match a[4].as_str() {
        "edit" => Distance::Edit,
        s => {
            let v: Vec<i32> = s.strip_prefix("affine:").expect("distance must be edit or affine:X,O,E").split(',').map(|x| x.parse().unwrap()).collect();
            Distance::GapAffine { mismatch: v[0], gap_opening: v[1], gap_extension: v[2] }
        }
    };
    eprintln!("[tp-realign] start: {} {} {} distance {:?}", a[1], a[2], a[3], dist);
    let mut txt = String::new();
    flate2::read::MultiGzDecoder::new(std::fs::File::open(&a[2]).unwrap()).read_to_string(&mut txt).unwrap();
    let mut seqs: HashMap<String, Vec<u8>> = HashMap::new();
    for rec in txt.split('>').skip(1) {
        let (h, s) = rec.split_once('\n').unwrap();
        seqs.insert(h.split_whitespace().next().unwrap().to_string(), s.bytes().filter(|c| !c.is_ascii_whitespace()).map(|c| c.to_ascii_uppercase()).collect());
    }
    eprintln!("[tp-realign] {} sequences", seqs.len());
    let mut names: Vec<String> = Vec::new();
    let mut spacing = 0u32;
    let mut recs: Vec<(usize, usize, usize, usize, usize, usize, bool, Vec<usize>, Vec<usize>)> = Vec::new();
    for l in BufReader::new(std::fs::File::open(&a[1]).unwrap()).lines() {
        let l = l.unwrap();
        let f: Vec<&str> = l.split(' ').collect();
        match f[0] {
            "t" => spacing = f[1].parse().unwrap(),
            "S" => names.push(f[2].to_string()),
            "G" => panic!("scaffold with a gap: contig offsets are not handled"),
            "A" => { let n: Vec<usize> = f[1..7].iter().map(|x| x.parse().unwrap()).collect(); recs.push((n[0], n[1], n[2], n[3], n[4], n[5], false, vec![], vec![])) }
            "R" => recs.last_mut().unwrap().6 = true,
            "T" => recs.last_mut().unwrap().7 = f[2..].iter().map(|x| x.parse().unwrap()).collect(),
            "X" => recs.last_mut().unwrap().8 = f[2..].iter().map(|x| x.parse().unwrap()).collect(),
            _ => {}
        }
    }
    assert!(spacing > 0, "no trace spacing (t line)");
    eprintln!("[tp-realign] {} records, trace spacing {}", recs.len(), spacing);
    let paf: Vec<String> = BufReader::new(std::fs::File::open(&a[3]).unwrap()).lines().map(|l| l.unwrap()).collect();
    assert!(paf.len() == recs.len(), "{} PAF lines, {} .1aln records", paf.len(), recs.len());
    let mut aligner = dist.create_aligner(None, None);
    let out = std::io::stdout();
    let mut out = out.lock();
    for (i, (ai, ab, ae, bi, bb, be, rev, t, x)) in recs.iter().enumerate() {
        let p: Vec<&str> = paf[i].split('\t').collect();
        let (an, bn) = (&names[*ai], &names[*bi]);
        let blen = seqs[bn].len();
        let (pbb, pbe) = if *rev { (blen - be, blen - bb) } else { (*bb, *be) };
        assert!(p[0] == an && p[5] == bn && p[2].parse::<usize>().unwrap() == *ab && p[3].parse::<usize>().unwrap() == *ae
            && p[7].parse::<usize>().unwrap() == pbb && p[8].parse::<usize>().unwrap() == pbe && (p[4] == "-") == *rev,
            "record {i}: PAF line does not match the .1aln record");
        assert!(t.len() == x.len(), "record {i}: {} trace points, {} diff counts", t.len(), x.len());
        let aseq = &seqs[an][*ab..*ae];
        let bfull = if *rev { revcomp(&seqs[bn]) } else { seqs[bn].clone() };
        let bseq = &bfull[*bb..*be];
        let segs: Vec<(usize, usize)> = x.iter().zip(t).map(|(&d, &b)| (d, b)).collect();
        let cg = tracepoints::tracepoints_to_cigar_fastga_with_aligner(&segs, spacing, aseq, bseq, *ab, *bb, *rev, &mut aligner, false);
        let (mut ca, mut cb) = (0usize, 0usize);
        for (n, op) in tracepoints::cigar_str_to_cigar_ops(&cg) {
            match op { '=' | 'X' | 'M' => { ca += n; cb += n } 'I' => ca += n, 'D' => cb += n, o => panic!("record {i}: op {o}") }
        }
        assert!(ca == ae - ab && cb == be - bb, "record {i}: CIGAR spans {ca},{cb}, record spans {},{}", ae - ab, be - bb);
        writeln!(out, "{}\tcg:Z:{}", p[..12].join("\t"), cg).unwrap();
        if (i + 1) % 1000 == 0 { eprintln!("[tp-realign] {} records", i + 1) }
    }
    eprintln!("[tp-realign] done: {} records, every CIGAR spans its record's a and b intervals", recs.len());
}
