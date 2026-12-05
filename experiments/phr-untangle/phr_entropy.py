#!/usr/bin/env python3
"""Call PHRs with the 2023 positional homology entropy from `impg untangle` output.

Guarracino et al. 2023 (Nature, PMC10172130, Methods "Positional homology
entropy" and "PHR derivation") untangled contigs (queries) against reference
chromosomes (targets) with odgi untangle -n 5, then:
  1. for each query segment, took its best 5 hits with estimated identity >= 90%,
     ranked by similarity, and kept the ordered set of unique targets (its order);
  2. grounded each segment on the reference to which its contig is anchored;
     when several segments of one contig fall on the same reference position,
     kept the one with the highest identity against that reference;
  3. for each reference position, computed the Shannon diversity of the orders
     across contigs (positional homology entropy);
  4. called PHRs where the entropy is > 0 with at least 1 contig, merging regions
     closer than 30 kb (bedtools merge -d 30000) and dropping those shorter than 30 kb.

Here the hits are the rows of an `impg untangle` BEDPE run with -n 5 (queries =
contigs, targets = references). The identity of a hit is, by default, estimated
from its Jaccard score J as odgi untangle does (untangle.cpp: d = -ln(2J/(1+J)),
capped at 1; identity = 1 - d), which is what 2023 filtered on; --identity
alignment uses the BEDPE identity column (gap-compressed alignment identity)
instead. The Jaccard estimate also removes the few-bp hits that segment
boundaries cut from neighbouring alignments (J near 0). A segment is grounded by its best hit on its anchor reference (from
--anchors) in the main BEDPE or, if absent there, in the --grounding BEDPE files
(untangle runs with -r ANCHOR on the same cut points, as in 2023). Reference
positions are split at every grounded interval boundary, so each piece has one
set of covering segments.

Output: BED of PHRs (reference, start, end, max entropy, max contigs) on stdout;
--entropy-output writes the entropy of every reference piece.
"""
import argparse
import math
import sys
import time
from collections import Counter, defaultdict

HEADER = ['#query.name', 'query.start', 'query.end', 'ref.name', 'ref.start', 'ref.end',
          'score', 'inv', 'self.cov', 'nth.best', 'identity', 'coverage', 'matches']


def log(msg):
    print(f"[phr_entropy {time.strftime('%Y-%m-%d %H:%M:%S %Z')}] {msg}", file=sys.stderr, flush=True)


def read_bedpe(path, identity_source):
    """{(query, qstart, qend): [(rank, target, tstart, tend, identity)]}"""
    segs = defaultdict(list)
    n = 0
    with open(path) as f:
        if f.readline().rstrip('\n').split('\t') != HEADER:
            sys.exit(f"ERROR: {path} does not start with the impg untangle BEDPE header")
        for line in f:
            x = line.rstrip('\n').split('\t')
            if identity_source == 'jaccard':
                j = float(x[6])
                ident = 1.0 - min(1.0, -math.log(2 * j / (1 + j))) if j > 0 else 0.0
            else:
                ident = float(x[10])
            segs[(x[0], int(x[1]), int(x[2]))].append((int(x[9]), x[3], int(x[4]), int(x[5]), ident))
            n += 1
    log(f"{path}: {n} hits over {len(segs)} segments")
    return segs


def read_anchors(path):
    anchors = {}
    with open(path) as f:
        for i, line in enumerate(f, 1):
            line = line.rstrip('\n\r')
            if not line or line.startswith('#'):
                continue
            x = line.split('\t')
            if len(x) != 2:
                sys.exit(f"ERROR: {path} line {i}: expected query<TAB>reference")
            if x[0] in anchors:
                sys.exit(f"ERROR: {path} line {i}: query {x[0]} listed twice")
            anchors[x[0]] = x[1]
    log(f"anchors {path}: {len(anchors)} queries")
    return anchors


def entropy(orders):
    counts = Counter(orders)
    total = sum(counts.values())
    return -sum(c / total * math.log(c / total) for c in counts.values())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--bedpe', required=True, help='impg untangle BEDPE with -n 5 (queries = contigs, targets = references)')
    ap.add_argument('--anchors', required=True, help='TSV: query, reference it is anchored to')
    ap.add_argument('--grounding', nargs='*', default=[], help='BEDPE of untangle runs with -r ANCHOR on the same cut points')
    ap.add_argument('--top', type=int, default=5, help='hits per segment in the order (default: 5)')
    ap.add_argument('--min-identity', type=float, default=0.9, help='minimum hit identity (default: 0.9)')
    ap.add_argument('--identity', choices=['jaccard', 'alignment'], default='jaccard',
                    help='hit identity: estimated from the Jaccard score as odgi untangle (default), '
                         'or the BEDPE gap-compressed alignment identity')
    ap.add_argument('--min-contigs', type=int, default=1, help='contigs supporting a PHR piece (default: 1)')
    ap.add_argument('--merge-dist', type=int, default=30000, help='merge PHR pieces this close (default: 30000)')
    ap.add_argument('--min-length', type=int, default=30000, help='drop merged PHRs shorter than this (default: 30000)')
    ap.add_argument('--entropy-output', help='write reference, start, end, entropy, contigs, orders per piece')
    a = ap.parse_args()
    log(f"start: {vars(a)}")

    anchors = read_anchors(a.anchors)
    main_segs = read_bedpe(a.bedpe, a.identity)
    grounding = defaultdict(list)
    for path in a.grounding:
        for seg, hits in read_bedpe(path, a.identity).items():
            grounding[seg].extend(hits)

    missing = {q for q, _, _ in main_segs} - set(anchors)
    if missing:
        sys.exit(f"ERROR: {len(missing)} BEDPE queries have no anchor, e.g. {sorted(missing)[:3]}")

    # Steps 1-2: order and grounding of every segment
    grounded = defaultdict(list)  # reference -> [(rstart, rend, query, identity, qstart, order)]
    n_no_order = n_no_ground = n_from_grounding = 0
    for (query, qs, qe), hits in sorted(main_segs.items()):
        good = sorted(h for h in hits if h[4] >= a.min_identity and h[0] <= a.top)
        order = tuple(dict.fromkeys(h[1] for h in good))
        if not order:
            n_no_order += 1
            continue
        ref = anchors[query]
        ground = [h for h in good if h[1] == ref]
        if not ground:
            ground = sorted(h for h in grounding.get((query, qs, qe), [])
                            if h[1] == ref and h[4] >= a.min_identity)
            n_from_grounding += bool(ground)
        if not ground:
            n_no_ground += 1
            continue
        _, _, rs, re_, ident = ground[0]
        grounded[ref].append((rs, re_, query, ident, qs, order))
    n_grounded = sum(len(v) for v in grounded.values())
    log(f"segments: {len(main_segs)} with hits; dropped {n_no_order} without a hit >= {a.min_identity} identity "
        f"in the top {a.top}, {n_no_ground} without a hit on their anchor reference; {n_grounded} grounded "
        f"({n_from_grounding} through --grounding)")

    # Step 3: entropy per reference piece
    pieces = []
    for ref in sorted(grounded):
        segs = grounded[ref]
        points = sorted({p for s in segs for p in s[:2]})
        for lo, hi in zip(points, points[1:]):
            best = {}
            for rs, re_, query, ident, qs, order in segs:
                if rs < hi and re_ > lo:
                    key = (-ident, qs)
                    if query not in best or key < best[query][0]:
                        best[query] = (key, order)
            if best:
                orders = [o for _, o in best.values()]
                pieces.append((ref, lo, hi, entropy(orders), len(best), len(set(orders)),
                               ';'.join(sorted({'>'.join(o) for o in orders}))))
    log(f"entropy: {len(pieces)} reference pieces covered by grounded segments, "
        f"{sum(p[3] > 0 for p in pieces)} with entropy > 0")
    if a.entropy_output:
        with open(a.entropy_output, 'w') as f:
            f.write("reference\tstart\tend\tentropy\tcontigs\tn_orders\torders\n")
            for p in pieces:
                f.write(f"{p[0]}\t{p[1]}\t{p[2]}\t{p[3]:.6f}\t{p[4]}\t{p[5]}\t{p[6]}\n")

    # Step 4: PHRs
    merged = []
    for ref, lo, hi, h, n, _, _ in pieces:
        if h <= 0 or n < a.min_contigs:
            continue
        if merged and merged[-1][0] == ref and lo - merged[-1][2] <= a.merge_dist:
            m = merged[-1]
            merged[-1] = (ref, m[1], max(m[2], hi), max(m[3], h), max(m[4], n))
        else:
            merged.append((ref, lo, hi, h, n))
    kept = [m for m in merged if m[2] - m[1] >= a.min_length]
    print("#reference\tstart\tend\tmax.entropy\tmax.contigs")
    for ref, lo, hi, h, n in kept:
        print(f"{ref}\t{lo}\t{hi}\t{h:.6f}\t{n}")
    log(f"end: {len(merged)} merged regions with entropy > 0, {len(merged) - len(kept)} shorter than "
        f"{a.min_length} bp dropped, {len(kept)} PHRs")


if __name__ == '__main__':
    main()
