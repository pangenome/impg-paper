# Shared settings for every step. Edit only here.
IMPG_REPO=https://github.com/pangenome/impg.git
IMPG_COMMIT=46ffa187482172f0ab481c863f9a390ee36347d4   # main, 2026-12-22 (#470)
ROOT=${ROOT:-/mnt/nvme3n1/guarracino/impg-paper/yeast235}   # work directory (default: lambda01)
THREADS=32   # FastGA GIXmake refuses more than 32 threads ("# of threads can be at most 32")
MERGE_D=${MERGE_D:-25k}   # merge distance -d of every impg query, refine, similarity, partition and genotype (user 2026-12-27 and 2026-12-28), -d 0 only where we count bases
SYNG_MAX_CHAIN_GAP=30000   # every impg query on a syng index passes --syng-max-chain-gap $SYNG_MAX_CHAIN_GAP (user 2026-12-09; experiments/syng-chain-gap, yeast11-cer sweep)
IMPG_DIR=$ROOT/impg-${IMPG_COMMIT:0:7}   # one checkout per commit, so a rebuild never replaces a running binary
IMPG=${IMPG:-$IMPG_DIR/target/release/impg}
export GNU_TIME=${GNU_TIME:-/usr/bin/time}
export TZ=America/Phoenix   # every log timestamp in MST
log() { echo "[$(date -Is)] $*" >&2; }
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
export PATH=$HOME/.cargo/bin:$PATH
# C libraries built by 00-build.sh into $DEPS, found at build time through these
# variables and at run time through the rpath.
HTSLIB_VERSION=1.21
JEMALLOC_VERSION=5.3.0
DEPS=$ROOT/deps/prefix
export CPATH=$DEPS/include${CPATH:+:$CPATH}
export LIBRARY_PATH=$DEPS/lib${LIBRARY_PATH:+:$LIBRARY_PATH}
export PKG_CONFIG_PATH=$DEPS/lib/pkgconfig${PKG_CONFIG_PATH:+:$PKG_CONFIG_PATH}
export CFLAGS="-I$DEPS/include ${CFLAGS:-}" CXXFLAGS="-I$DEPS/include ${CXXFLAGS:-}" LDFLAGS="-L$DEPS/lib -Wl,-rpath,$DEPS/lib ${LDFLAGS:-}"
export RUSTFLAGS="-C link-arg=-Wl,-rpath,$DEPS/lib ${RUSTFLAGS:-}"
# Analyses (steps 3 and 5-9). PGGB, vg, bcftools and wgsim come from one guix profile on lambda01:
# pggb 0.7.4, wfmash 0.14.0, seqwish 0.7.11, smoothxg 0.8.2, odgi 0.9.0, gfaffix 0.2.1, vg 1.71.0, bcftools 1.21, wgsim (samtools 1.19).
TOOLS=/gnu/store/3yj1pbygmz3zd31lgxqgbbxadihmbrfj-profile/bin
REF_HAP=S288C#0      # reference haplotype: candidate regions, 100 kb tiles, depth --ref, VCF reference
HELDOUT=BBF          # genotyping: reads simulated from both haplotypes of this ScRAP strain, left out of the panel
SIM_DEPTHS="2 5 10 30"   # total depth of the simulated reads (half per haplotype)
SRA_STRAIN=AIS       # genotyping: public Illumina reads of this panel strain (MC9), ENA run below
SRA_RUN=ERR8603840
SRA_MD5="7cebfc47a7adc2c898a1b4bf5bbee371 c5aae34787a49c033738c63bdf325752"
# timed TABLE NAME COMMAND...: run COMMAND under GNU time, append NAME, exit, wall s, user s, sys s, peak RSS KiB
# (largest process) and the end time to TABLE, log the same line, and return the exit status of COMMAND.
exec 3>&2
timed() {
  local tab=$1 name=$2 rc=0 tf; shift 2
  tf=$(mktemp)
  log "start $name: $*" 2>&3
  $GNU_TIME -f '%e\t%U\t%S\t%M' -o "$tf" "$@" || rc=$?
  printf '%s\t%s\t%s\t%s\n' "$name" "$rc" "$(tail -1 "$tf")" "$(date -Is)" >> "$tab"
  log "end $name: exit $rc, wall_s user_s sys_s maxrss_kib $(tail -1 "$tf" | tr '\t' ' ')" 2>&3
  rm -f "$tf"
  return "$rc"
}
# align_inputs SUB: label and file of the 12 alignment sets made by run-subset.sh
align_inputs() {
  local al sp fmt
  for al in fastga wfmash; do
    for sp in none giant_0.99 tree_5_2_0.05; do
      [ $al = fastga ] && [ $sp != none ] && continue
      for fmt in paf 1aln tpa; do printf '%s.%s.%s\t%s\n' $al $sp $fmt "$ROOT/align/$1/$al/$sp/$fmt/aln/alignments.$fmt"; done
    done
  done
}
