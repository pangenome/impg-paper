// Usage: povu-mem GRAPH.gfa REFERENCE_NAME > out.vcf : povu-vcf with VmRSS and VmHWM (kB) after each stage on stderr
fn mem(stage: &str) {
    let s = std::fs::read_to_string("/proc/self/status").unwrap();
    let get = |k: &str| s.lines().find(|l| l.starts_with(k)).unwrap().split_whitespace().nth(1).unwrap().to_string();
    eprintln!("{stage}\tVmRSS {} kB\tVmHWM {} kB", get("VmRSS:"), get("VmHWM:"));
}
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let text = std::fs::read_to_string(&a[1]).expect("read GFA");
    mem("read text");
    let graph = povu::NativeGfa::parse(&text).expect("parse GFA");
    mem("parse");
    drop(text);
    mem("drop text");
    let doc = graph.to_vcf_document(&[a[2].clone()]).expect("native VCF");
    mem("to_vcf_document");
    let out = doc.to_vcf_string().expect("serialize VCF");
    mem("to_vcf_string");
    print!("{out}");
}
