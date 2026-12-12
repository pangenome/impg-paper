#!/usr/bin/env bash
# Smallest cases of two povu native VCF behaviours (povu bf2630b, the code impg 14b4840 gfa2vcf runs), with a 10-line
# Rust driver of povu::gfa_to_vcf_document. Usage: 05-povu-repro.sh   (on octopus02, needs cargo)
# nested.gfa: B deletes CGT (nodes 2-4) around A's SNV at node 3: only the SNV site is written, B is '.', B's deletion is lost.
# shared.gfa: A inserts T (node 4) after node 1, B deletes C (node 2): sites >1>2 and >1>3 share node 1, both are written,
#   and A carries its 1-bp insertion in both records.
set -euxo pipefail
export TZ=MST7
P=${P:-/scratch/guarracino/tmp/impg-paper/indels/povu-test}; mkdir -p "$P/t/src"; cd "$P"
[ -d povu ] || git clone -q https://github.com/pangenome/povu.git povu
git -C povu checkout -q --detach bf2630b1fcb4764ee596bb1099b3b133924ef887
printf '[package]\nname = "t"\nversion = "0.1.0"\nedition = "2021"\n[dependencies]\npovu = { package = "povu-rs", path = "../povu/povu-rs", default-features = false }\n' > t/Cargo.toml
cat > t/src/main.rs <<'RS'
// Usage: t GRAPH.gfa REFS.txt : prints the povu native VCF (the code path of impg gfa2vcf)
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let doc = povu::gfa_to_vcf_document(&a[1], Some(std::path::Path::new(&a[2]))).expect("native VCF");
    print!("{}", doc.to_vcf_string().expect("serialize"));
}
RS
(cd t && ~/.cargo/bin/cargo build --release)
echo 'REF#0#c' > refs.txt
printf 'S\t1\tAAAA\nS\t2\tC\nS\t3\tG\nS\t4\tT\nS\t5\tAAAA\nS\t6\tA\nL\t1\t+\t2\t+\t0M\nL\t2\t+\t3\t+\t0M\nL\t3\t+\t4\t+\t0M\nL\t4\t+\t5\t+\t0M\nL\t2\t+\t6\t+\t0M\nL\t6\t+\t4\t+\t0M\nL\t1\t+\t5\t+\t0M\nP\tREF#0#c\t1+,2+,3+,4+,5+\t*\nP\tA#0#c\t1+,2+,6+,4+,5+\t*\nP\tB#0#c\t1+,5+\t*\n' > nested.gfa
printf 'S\t1\tAAAA\nS\t2\tC\nS\t3\tGGGG\nS\t4\tT\nL\t1\t+\t2\t+\t0M\nL\t2\t+\t3\t+\t0M\nL\t1\t+\t4\t+\t0M\nL\t4\t+\t2\t+\t0M\nL\t1\t+\t3\t+\t0M\nP\tREF#0#c\t1+,2+,3+\t*\nP\tA#0#c\t1+,4+,2+,3+\t*\nP\tB#0#c\t1+,3+\t*\n' > shared.gfa
for g in nested shared; do echo "== $g"; grep '^P' $g.gfa; t/target/release/t $g.gfa refs.txt | grep -v '^##'; done
