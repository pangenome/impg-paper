// Temporary: TPA of a PAF with each tracepoint type and metric
#[test]
fn mktpa() {
    use tpa::{ComplexityMetric as M, TracepointType as T};
    let (paf, out) = (std::env::var("PAF").unwrap(), std::env::var("OUT").unwrap());
    let jobs = [("eb", T::Standard, M::EditDistance, 32), ("db", T::Standard, M::DiagonalDistance, 32), ("eb-variable", T::Variable, M::EditDistance, 32), ("db-variable", T::Variable, M::DiagonalDistance, 32), ("eb-mixed", T::Mixed, M::EditDistance, 32), ("db-mixed", T::Mixed, M::DiagonalDistance, 32), ("fl", T::Fastga, M::EditDistance, 100), ("fl-nodiff", T::FastgaNoDiff, M::EditDistance, 100)];
    std::thread::scope(|s| { for (n, tp_type, complexity_metric, max_complexity) in jobs { let (paf, out) = (&paf, &out); s.spawn(move || {
        tpa::paf_to_tpa(paf, &format!("{out}/{n}.tpa"), tpa::CompressionConfig { tp_type, complexity_metric, max_complexity, ..tpa::CompressionConfig::default() }).unwrap(); println!("made {n}"); }); } });
}
