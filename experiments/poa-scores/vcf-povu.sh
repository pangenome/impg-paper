#!/usr/bin/env bash
# VCF stage only, on the graphs run.sh built: write each graph's VCF with povu REV through the same calls as impg main
# gfa2vcf (src/lib.rs:1060-1076 at impg 205a0b6: NativeGfa::parse, to_vcf_document(refs), to_vcf_string), then the
# strict comparison and classifier of the frozen indel-concordance copy in $R/$IC. Output: $R/CHR/SETTING/povu-REV/.
# Usage: vcf-povu.sh REV IC CHR SETTING...   (on octopus02, needs cargo; IC = directory name of the frozen scripts)
set -euxo pipefail
export TZ=MST7
REV=$1; IC=$2; CHR=$3; shift 3
D=/scratch/guarracino/tmp/impg-paper/indels; R=$D/poa-scores; I=$R/$CHR/in; B=$R/povu-$REV
export PATH=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin:$PATH
log() { echo "[$(date '+%F %T %Z')] $*" >&2; }
log "start vcf-povu.sh: povu $REV, scripts $R/$IC ($(cat "$R/$IC/COMMIT")), $CHR, settings $*"
if [ ! -x "$B/t/target/release/t" ]; then
  mkdir -p "$B/t/src"; cd "$B"
  [ -d povu ] || git clone -q https://github.com/pangenome/povu.git povu
  git -C povu checkout -q --detach "$REV"
  printf '[package]\nname = "t"\nversion = "0.1.0"\nedition = "2021"\n[dependencies]\npovu = { package = "povu-rs", path = "../povu/povu-rs", default-features = false }\n' > t/Cargo.toml
  cat > t/src/main.rs <<'RS'
// Usage: t GRAPH.gfa REF_PATH : the VCF of impg gfa2vcf -r REF_PATH (impg 205a0b6 src/lib.rs:1060-1076)
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<String> = std::env::args().collect();
    let g = povu::NativeGfa::parse(&std::fs::read_to_string(&a[1])?)?;
    print!("{}", g.to_vcf_document(&[a[2].clone()])?.to_vcf_string()?);
    Ok(())
}
RS
  (cd t && ~/.cargo/bin/cargo build --release)
fi
log "driver $B/t/target/release/t, povu $(git -C "$B/povu" rev-parse HEAD)"
for S in "$@"; do
  P=$R/$CHR/${S//,/_}; O=$P/povu-$REV; rm -rf "$O"; mkdir -p "$O"; cd "$O"
  REFP=S288C#0#$CHR
  t0=$(date +%s.%N); "$B/t/target/release/t" "$P/impg.gfa" "$REFP" > impg.vcf 2> gfa2vcf.log; t1=$(date +%s.%N)
  log "$S: VCF $(grep -vc '^#' impg.vcf) records, LV=0 $(grep -v '^#' impg.vcf | grep -c 'LV=0'), $(awk -v a="$t0" -v b="$t1" 'BEGIN {printf "%.1f", b - a}') s"
  bash "$R/$IC/strict-compare.sh" impg.vcf "$P/impg.gfa" "$I/pggb.final.S288C.vcf" "$I/pggb.final.gfa" "$I/$CHR.fa.gz" "$REFP" "$O/strict" > strict.log 2>&1
  D=$O/strict bash "$R/$IC/04-classify.sh" > classify.log 2>&1
  log "$S: done, $(grep -P '^ti\tindel\t' strict/strict.tsv)"
done
log "end vcf-povu.sh"
