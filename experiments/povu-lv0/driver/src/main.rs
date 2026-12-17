// Usage: povu-vcf GRAPH.gfa REFERENCE_NAME > out.vcf : the povu native VCF, as `impg gfa2vcf -r REFERENCE_NAME` writes it
// (impg 4c9ab4f src/lib.rs gfa_to_vcf_string: NativeGfa::parse, to_vcf_document, to_vcf_string)
fn main() {
    let a: Vec<String> = std::env::args().collect();
    assert!(a.len() == 3, "usage: povu-vcf GRAPH.gfa REFERENCE_NAME");
    let text = std::fs::read_to_string(&a[1]).expect("read GFA");
    let graph = povu::NativeGfa::parse(&text).expect("parse GFA");
    let doc = graph.to_vcf_document(&[a[2].clone()]).expect("native VCF");
    print!("{}", doc.to_vcf_string().expect("serialize VCF"));
}
