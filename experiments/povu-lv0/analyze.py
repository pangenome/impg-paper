#!/usr/bin/env python3
"""Rebuild povu b9ac5d6 outermost (LV=0) sites from lv0probe candidates and explain the longest one.
Usage: analyze.py cands.tsv ref_steps.txt impg.vcf out_prefix
ref_steps.txt: the reference path's steps, one per line (e.g. 12+). Writes out_prefix.{summary.txt,bridges.tsv,longest_cands.tsv}.
laminar() is a port of povu-rs/src/native_gfa.rs laminar_sites (b9ac5d6); LV=0 = a site no other site encloses (shared
boundary included, as site_nesting does)."""
import sys, collections, time
cands_f, steps_f, vcf_f, out = sys.argv[1:5]
t0 = time.time()
def log(m): print(f"[analyze {time.time()-t0:6.1f}s] {m}", file=sys.stderr, flush=True)
tok = ['>' + s[:-1] if s.endswith('+') else '<' + s[:-1] for s in open(steps_f).read().split()]
log(f"inputs: {cands_f} {steps_f} ({len(tok)} reference steps) {vcf_f}")
C = []  # (rs, re, path, rs_bp, re_bp, ref_int_bp, path_int_bp)
with open(cands_f) as f:
    next(f)
    for l in f:
        p, rs, re, rsb, reb, ps, pe, rib, pib, *_ = l.rstrip('\n').split('\t')
        C.append((int(rs), int(re), p, int(rsb), int(reb), int(rib), int(pib)))
log(f"{len(C)} candidates from {len({c[2] for c in C})} paths")
bp = {}
for c in C: bp[c[0]] = c[3]; bp[c[1]] = c[4]

def laminar(keys):
    order = sorted(set(keys), key=lambda k: (k[0], -k[1]))
    done, opn = [], []
    for s, e in order:
        while opn and opn[-1][1] <= s: done.append(opn.pop())
        site = (s, e)
        while opn and opn[-1][1] < site[1]:
            top = opn.pop(); site = (min(top[0], site[0]), site[1])
        if not opn or opn[-1] != site: opn.append(site)
    return set(done + opn)

sites = laminar([(c[0], c[1]) for c in C])
order = sorted(sites, key=lambda k: (k[0], -k[1]))
lv0, maxend = [], -1
for s, e in order:
    if e > maxend: lv0.append((s, e)); maxend = e
log(f"laminar: {len(sites)} sites, {len(lv0)} LV=0")
vcf_lv0 = collections.Counter()
with open(vcf_f) as f:
    for l in f:
        if l[0] == '#': continue
        x = l.split('\t', 8)
        if 'LV=0;' in x[7] + ';' or x[7].startswith('LV=0'):
            if any(kv == 'LV=0' for kv in x[7].split(';')): vcf_lv0[x[2].split('_')[0]] += 1
mine = collections.Counter(tok[s] + tok[e] for s, e in lv0)
log(f"VCF LV=0 records {sum(vcf_lv0.values())} ({len(vcf_lv0)} distinct IDs); rebuilt LV=0 sites {len(lv0)} ({len(mine)} distinct IDs); "
    f"IDs only in VCF {len(set(vcf_lv0)-set(mine))}, only rebuilt {len(set(mine)-set(vcf_lv0))}")
S, E = max(lv0, key=lambda k: bp[k[1]] - bp[k[0]])
log(f"longest LV=0 site steps {S}-{E}, {tok[S]}{tok[E]}, start-node bp {bp[S]} to end-node bp {bp[E]} ({bp[E]-bp[S]} bp)")
inside = [c for c in C if S <= c[0] and c[1] <= E]
L = sorted(inside, key=lambda c: c[4] - c[3], reverse=True)
with open(out + '.longest_cands.tsv', 'w') as f:
    f.write('path\tref_start_bp\tref_end_bp\tref_span_bp\tref_internal_bp\tpath_internal_bp\n')
    for c in L[:50]: f.write(f"{c[2]}\t{c[3]}\t{c[4]}\t{c[4]-c[3]}\t{c[5]}\t{c[6]}\n")
# depth: paths whose candidate strictly contains reference step k (one path's candidates never overlap)
n = len(tok); diff = [0] * (n + 1)
for c in C:
    if c[1] - c[0] >= 2: diff[c[0] + 1] += 1; diff[c[1]] -= 1
depth, d = [0] * n, 0
for k in range(n): d += diff[k]; depth[k] = d
hist = collections.Counter(min(depth[k], 10) for k in range(S + 1, E))
cuts_outside = sum(1 for k in range(n) if depth[k] == 0)
log(f"steps strictly inside the longest site: {E-S-1}; depth histogram (paths spanning a step, 10 = 10+): {sorted(hist.items())}; "
    f"depth-0 steps on the whole reference: {cuts_outside}")
# steps of depth 1: which path is the only one spanning them (the 'bridge'), and its candidate
bridge = collections.defaultdict(lambda: [0, set()])
low = [k for k in range(S + 1, E) if depth[k] == 1]
lowset = set(low)
for c in inside:
    hit = [k for k in range(c[0] + 1, c[1]) if k in lowset] if c[1] - c[0] < 5000 or True else []
    if hit:
        b = bridge[c[2]]; b[0] += len(hit); b[1].add((c[3], c[4]))
with open(out + '.bridges.tsv', 'w') as f:
    f.write('path\tdepth1_steps_bridged\tcandidates\tlongest_candidate_ref_span_bp\n')
    for p, (k, cs) in sorted(bridge.items(), key=lambda x: -x[1][0]):
        f.write(f"{p}\t{k}\t{len(cs)}\t{max(e-s for s,e in cs)}\n")
with open(out + '.summary.txt', 'w') as f:
    f.write(f"candidates\t{len(C)}\nlaminar_sites\t{len(sites)}\nlv0_rebuilt\t{len(lv0)}\nlv0_vcf_records\t{sum(vcf_lv0.values())}\n"
            f"lv0_ids_only_vcf\t{len(set(vcf_lv0)-set(mine))}\nlv0_ids_only_rebuilt\t{len(set(mine)-set(vcf_lv0))}\n"
            f"longest_lv0\t{tok[S]}{tok[E]}\t{bp[S]}\t{bp[E]}\t{bp[E]-bp[S]}\n"
            f"candidates_inside\t{len(inside)}\nlongest_candidate_inside\t{L[0][2]}\t{L[0][3]}\t{L[0][4]}\t{L[0][4]-L[0][3]}\n"
            f"depth_hist_inside\t{sorted(hist.items())}\ndepth0_steps_whole_ref\t{cuts_outside}\n")
log("end")
# What-if: drop candidates longer than T bp of reference span, rebuild laminar sites, longest LV=0
with open(out + '.drop_long.tsv', 'w') as f:
    f.write('max_candidate_ref_span_bp\tcandidates_dropped\tpaths_with_dropped\tlv0_sites\tlongest_lv0_bp\tlongest_lv0_start_bp\tlongest_lv0_end_bp\n')
    for T in (10**9, 200000, 100000, 50000, 20000, 10000, 5000):
        keep = [c for c in C if c[4] - c[3] <= T]
        st = laminar([(c[0], c[1]) for c in keep])
        top, me = [], -1
        for s, e in sorted(st, key=lambda k: (k[0], -k[1])):
            if e > me: top.append((s, e)); me = e
        s, e = max(top, key=lambda k: bp[k[1]] - bp[k[0]])
        f.write(f"{T}\t{len(C)-len(keep)}\t{len({c[2] for c in C if c[4]-c[3] > T})}\t{len(top)}\t{bp[e]-bp[s]}\t{bp[s]}\t{bp[e]}\n")
log("drop_long written")
