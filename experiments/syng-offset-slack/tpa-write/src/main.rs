//! PAF (cg:Z) to TPA with the tpa crate defaults that `impg align --format tpa` uses, except the tracepoint type and max complexity.
//! Usage: tpa-write IN.paf OUT.tpa TYPE(standard|mixed|variable) MAX_COMPLEXITY
fn main() -> std::io::Result<()> {
    let a: Vec<String> = std::env::args().collect();
    if a.len() != 5 {
        eprintln!("usage: tpa-write IN.paf OUT.tpa TYPE MAX_COMPLEXITY");
        std::process::exit(2);
    }
    let config = tpa::CompressionConfig {
        tp_type: tpa::TracepointType::from_str(&a[3]).map_err(std::io::Error::other)?,
        max_complexity: a[4].parse().map_err(std::io::Error::other)?,
        ..tpa::CompressionConfig::default()
    };
    eprintln!("tpa-write: {} -> {} with {:?}", a[1], a[2], config.tp_type);
    tpa::paf_to_tpa(&a[1], &a[2], config)
}
