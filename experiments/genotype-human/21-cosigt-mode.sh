#!/usr/bin/env bash
# COSIGT mode of impg genotype cos (default since impg PR #443, branch feat/cos-cosigt-mask; was `--cosigt` in 607bcee2) against COSIGT 4b345e6, on COSIGT's own
# PGGB graph (odgi view), COSIGT's GAF (bwa-mem2 + gfainject) and COSIGT's gafpack coverage of the pilot.
# Per region and sample, two impg runs:
#   gafpack  impg genotype cos on COSIGT's gafpack coverage, converted to an impg pack (isolates the genotyper)
#   project  impg project on COSIGT's GAF (length-normalized, --weight-queries), then impg genotype cos
# Writes $O/REGION.calls.tsv (region, sample, method, haplotype 1, haplotype 2, cosine; method cosigt = COSIGT's call),
# $O/REGION.mask.tsv (region, source, low-complexity nodes, coverage-outlier nodes, masked nodes, nodes) and
# $O/REGION.cov.tsv (region, sample, nodes with gafpack coverage, nodes with impg coverage, max |impg - gafpack|).
# With IMPG_OLD_BIN set, also times impg genotype cos of that binary with its defaults on the impg project pack, next to the
# new default: $O/REGION.time.tsv (region, sample, binary label, exit, wall s, user s, sys s, peak RSS KiB).
# Usage: IMPG_COSIGT_BIN=... [IMPG_OLD_BIN=...] [OUT=dir] 21-cosigt-mode.sh REGION
set -euxo pipefail
source "$(dirname "$0")/config.sh"
r=$1; C=${r%%_*}; R=$W/cosigt-run/results; O=${OUT:-$W/cosigt-mode/out}; B=$IMPG_COSIGT_BIN
mkdir -p "$O"
X=/dev/shm/guarracino-cosigt-mode/$r; rm -rf "$X"; mkdir -p "$X"; trap 'rm -rf "$X"' EXIT
log "start $r: impg $B ($("$B" --version))"
zcat "$R/odgi/view/$C/$r/$r.gfa.gz" > "$X/g.gfa"
awk -F'\t' '$1 == "S" {print $2 "\t" length($3)}' "$X/g.gfa" > "$X/len.tsv"
# COSIGT's mask components: node_masks.tsv columns node, panplexity_mask, coverage_mask, final_mask (0 = masked)
awk -F'\t' -v r="$r" 'NR > 1 {n++; p += !$2; c += !$3; f += !$4} END {print r "\tcosigt\t" p "\t" c "\t" f "\t" n}' \
  "$R/odgi/paths/$C/$r/${r}_node_masks.tsv" > "$O/$r.mask.tsv"
: > "$O/$r.calls.tsv"; : > "$O/$r.cov.tsv"; : > "$O/$r.time.tsv"
tm() { local lab=$1 tf rc=0; shift; tf=$(mktemp -p "$X"); /usr/bin/time -f '%e\t%U\t%S\t%M' -o "$tf" "$@" || rc=$?; printf '%s\t%s\t%s\t%s\t%s\n' "$r" "$s" "$lab" "$rc" "$(tail -1 "$tf")" >> "$O/$r.time.tsv"; return "$rc"; }
first=1
for s in $PILOT; do
  g=$R/cosigt/$s/$C/$r/$r.cosigt_genotype.tsv
  awk -F'\t' -v r="$r" -v s="$s" 'NR == 2 {print r "\t" s "\tcosigt\t" $2 "\t" $3 "\t" $NF}' "$g" >> "$O/$r.calls.tsv"
  # gafpack row: len-scaled coverage per node (node.N columns); the pack carries bases = coverage x node length
  zcat "$R/gafpack/$s/$C/$r/$r.gafpack.gz" | awk -F'\t' -v L="$X/len.tsv" '
    BEGIN {while ((getline l < L) > 0) {split(l, a, "\t"); len[a[1]] = a[2]}
           print "#feature_space\tgfa-segment"; print "#graph_contribution_model\tlength-normalized"}
    NR == 1 {for (i = 2; i <= NF; i++) id[i] = substr($i, 6); next}
    NR == 2 {for (i = 2; i <= NF; i++) if ($i > 0) printf "%s\t1\t%.17g\n", id[i], $i * len[id[i]]}' > "$X/$s.gafpack.pack.tsv"
  zcat "$R/gfainject/$s/$C/$r/$r.gaf.gz" > "$X/$s.gaf"
  if [ -s "$X/$s.gaf" ]; then
    "$B" project --gfa "$X/g.gfa" --gaf "$X/$s.gaf" --graph-contribution-model length-normalized --weight-queries \
      -o pack-tsv -O "$X/$s.project.pack.tsv" -t 1 > "$O/$r.$s.project.log" 2>&1
  else
    log "$r $s: COSIGT's GAF is empty, impg pack with no coverage"
    printf '#feature_space\tgfa-segment\n#graph_contribution_model\tlength-normalized\n' > "$X/$s.project.pack.tsv"
  fi
  # coverage check: impg weighted bases / node length against gafpack's len-scaled value, every node
  awk -F'\t' -v r="$r" -v s="$s" -v L="$X/len.tsv" -v G="$X/$s.gafpack.pack.tsv" '
    BEGIN {while ((getline l < L) > 0) {split(l, a, "\t"); len[a[1]] = a[2]}
           while ((getline l < G) > 0) if (l !~ /^#/) {split(l, a, "\t"); g[a[1]] = a[3] / len[a[1]]; ng++}}
    !/^#/ {p[$1] = $3 / len[$1]; np++}
    END {for (n in len) {d = p[n] - g[n]; if (d < 0) d = -d; if (d > m) m = d}; printf "%s\t%s\t%d\t%d\t%.3g\n", r, s, ng, np, m}' \
    "$X/$s.project.pack.tsv" >> "$O/$r.cov.tsv"
  for m in gafpack project; do
    tm "new_$m" "$B" genotype cos --graph "$X/g.gfa" -p "$X/$s.$m.pack.tsv" --ploidy 2 --top-n 1 \
      --graph-contribution-model length-normalized -t 1 > "$O/$r.$s.$m.cos.tsv" 2> "$O/$r.$s.$m.cos.log"
    awk -F'\t' -v r="$r" -v s="$s" -v m="$m" '!/^#/ {split($9, h, ","); print r "\t" s "\t" m "\t" h[1] "\t" h[2] "\t" $4; exit}' \
      "$O/$r.$s.$m.cos.tsv" >> "$O/$r.calls.tsv"
  done
  if [ -n "${IMPG_OLD_BIN:-}" ]; then
    tm old_project "$IMPG_OLD_BIN" genotype cos --graph "$X/g.gfa" -p "$X/$s.project.pack.tsv" --ploidy 2 --top-n 1 \
      --graph-contribution-model length-normalized -t 1 > "$O/$r.$s.old.cos.tsv" 2> "$O/$r.$s.old.cos.log"
  fi
  if [ $first = 1 ]; then   # the mask depends on the graph only
    grep -h 'node mask cosigt' "$O/$r.$s.gafpack.cos.log" | sed -E 's/.*: ([0-9]+) of ([0-9]+) nodes masked: low complexity ([0-9]+) .*\] ([0-9]+)$/\3\t\4\t\1\t\2/' \
      | awk -v r="$r" '{print r "\timpg\t" $0}' >> "$O/$r.mask.tsv"
    first=0
  fi
done
log "end $r: $(wc -l < "$O/$r.calls.tsv") call rows"
echo 0 > "$O/$r.done"
