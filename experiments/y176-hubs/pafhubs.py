#!/usr/bin/env python3
"""Do the hub nodes of the seqwish graph come from the alignments? For the top hub nodes of the reference path
(most visits in <gfa>), trace seqwish's transitive closure through <paf> base by base: exact-match runs
(cigar '=' runs, also M/X split by sequence comparison is not needed: FastGA writes =/X) of >= k bp, as
seqwish -k keeps them. Starting from the first reference base of the hub node, a breadth-first search over
aligned bases gives the closure class; the reference positions in that class must equal the node's visits.
Usage: pafhubs.py <gfa> <paf> <fasta.fai> <ref> <k> <top N hubs> <outdir>
Writes <outdir>/runs.tsv (all '=' runs by length bin), hubs_direct.tsv (per hub, records and runs on the
reference visits), hubs_closure.tsv (per hub, class size, reference positions reached, hops), hops.tsv (the
hop chain from the seed to each reference position, with the records, and both ends projected on the reference
through the longest record of that sequence with the reference that covers the base: a far hop joins bases whose
projections differ by more than 10 kb), records.tsv (records used by the chains, with the number of far hops)."""
import sys, re, time, collections, bisect
gfa, paf, fai, ref, k, topn, out = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] pafhubs.py: {m}", file=sys.stderr, flush=True)
log(f"gfa {gfa}, paf {paf}, ref {ref}, k {k}, top {topn} hubs, out {out}")
slen = {l.split('\t')[0]: int(l.split('\t')[1]) for l in open(fai)}
# 1. reference visits of the hub nodes
seglen, refsteps = {}, None
with open(gfa) as f:
    for line in f:
        if line[0] == 'S':
            _, n, s = line.split('\t', 3)[:3]; seglen[n] = len(s.rstrip('\n'))
        elif line[0] == 'P' and line.split('\t', 2)[1] == ref:
            refsteps = line.split('\t')[2].split(',')
if refsteps is None: sys.exit(f"no path {ref} in {gfa}")
visits, off, nodeat = collections.defaultdict(list), 0, []
for s in refsteps:
    visits[s[:-1]].append((off, s[-1])); off += seglen[s[:-1]]; nodeat.extend([s[:-1]] * seglen[s[:-1]])
if off != slen[ref]: sys.exit(f"reference path length {off} != fai length {slen[ref]}")
hubs = sorted(visits, key=lambda n: -len(visits[n]))[:topn]
log(f"reference path: {len(refsteps)} steps, {off} bp; hubs: " + ', '.join(f"{n} ({len(visits[n])} visits, {seglen[n]} bp)" for n in hubs))
# 2. exact-match runs of every record, indexed per sequence in 10 kb buckets
B = 10000
recs, runs = [], []   # recs[i] = (q, qs, qe, strand, t, ts, te, dv, alnlen); runs[i] = (qstart list, tstart list, len list), query forward coordinates
idx = collections.defaultdict(lambda: collections.defaultdict(list))   # seq -> bucket -> [(rec, side)]
hist = collections.Counter(); histbp = collections.Counter()
bins = [(1, k - 1), (k, 49), (50, 99), (100, 999), (1000, 10**12)]
names = [f"{a}-{b if b < 10**12 else 'inf'}" for a, b in bins]
binof = lambda L: names[0] if L < k else names[1] if L < 50 else names[2] if L < 100 else names[3] if L < 1000 else names[4]
cig = re.compile(r'(\d+)([=XIDM])')
with open(paf) as f:
    for line in f:
        a = line.rstrip('\n').split('\t')
        q, qs, qe, st, t, ts, te = a[0], int(a[2]), int(a[3]), a[4], a[5], int(a[7]), int(a[8])
        tags = dict((x[:2], x[5:]) for x in a[12:])
        if 'M' in tags['cg']: sys.exit("cigar with M: runs need the sequences, not handled")
        qp, tp, rq, rt, rl = 0, ts, [], [], []   # qp = bases consumed on the query from its aligned start (forward strand: qs + qp)
        for L, op in cig.findall(tags['cg']):
            L = int(L)
            if op == '=':
                hist[binof(L)] += 1; histbp[binof(L)] += L
                if L >= k:
                    rq.append(qs + qp if st == '+' else qe - qp - L); rt.append(tp); rl.append(L)
                qp += L; tp += L
            elif op == 'X': qp += L; tp += L
            elif op == 'I': qp += L
            elif op == 'D': tp += L
        if qp != qe - qs or tp != te: sys.exit(f"cigar length mismatch in record {len(recs)}: {q} {qs}-{qe} {t} {ts}-{te}")
        i = len(recs); recs.append((q, qs, qe, st, t, ts, te, tags.get('dv', 'NA'), qe - qs)); runs.append((rq, rt, rl))
        for s, x, y, side in ((q, qs, qe, 0), (t, ts, te, 1)):
            for b in range(x // B, (y - 1) // B + 1): idx[s][b].append((i, side))
log(f"{len(recs)} records; '=' runs by length: " + ', '.join(f"{b} {hist[b]} runs {histbp[b]} bp" for b in hist))
with open(f"{out}/runs.tsv", 'w') as w:
    w.write("run_len_bin\truns\tbp\tkept_by_seqwish\n")
    for a_, b_ in bins:
        n = binof(a_); w.write(f"{n}\t{hist[n]}\t{histbp[n]}\t{a_ >= k}\n")
def partners(s, p):
    """(record, partner seq, partner pos, run len) for every kept run that covers base p of s."""
    for i, side in idx[s].get(p // B, ()):
        q, qs, qe, st, t, ts, te = recs[i][:7]
        if not ((qs <= p < qe) if side == 0 else (ts <= p < te)): continue
        rq, rt, rl = runs[i]
        if side == 1:   # p on the target: runs are sorted by target start
            j = bisect.bisect_right(rt, p) - 1
            if j >= 0 and p < rt[j] + rl[j]:
                d = p - rt[j]; yield i, q, (rq[j] + d if st == '+' else rq[j] + rl[j] - 1 - d), rl[j]
        else:           # p on the query: runs sorted by query start on '+', descending on '-'
            if st == '+':
                j = bisect.bisect_right(rq, p) - 1
            else:
                lo, hi = 0, len(rq)   # first j with rq[j] <= p in a descending list
                while lo < hi:
                    m = (lo + hi) // 2
                    if rq[m] <= p: hi = m
                    else: lo = m + 1
                j = lo if lo < len(rq) else -1
            if j >= 0 and rq[j] <= p < rq[j] + rl[j]:
                d = p - rq[j]; yield i, t, (rt[j] + d if st == '+' else rt[j] + rl[j] - 1 - d), rl[j]
def proj(s, p):
    """Reference coordinate of base p of s, through the longest record of s with the reference covering p (linear)."""
    if s == ref: return p
    best = None
    for i, side in idx[s].get(p // B, ()):
        q, qs, qe, st, t, ts, te, dv, al = recs[i]
        if (t if side == 0 else q) != ref: continue
        a, b, c, d = (qs, qe, ts, te) if side == 0 else (ts, te, qs, qe)
        if a <= p < b and (best is None or al > best[0]):
            f = (p - a) / (b - a); best = (al, round(c + f * (d - c)) if st == '+' else round(d - f * (d - c)))
    return best[1] if best else None
far = collections.Counter()
# 3. direct alignments on the hub visits, and the closure from the first visit
used = set()
with open(f"{out}/hubs_direct.tsv", 'w') as wd, open(f"{out}/hubs_closure.tsv", 'w') as wc, open(f"{out}/hops.tsv", 'w') as wh:
    wd.write("hub\tvisits\tnode_len\tvisits_with_run\trecords\truns_median_len\truns_min_len\tdistinct_partner_bases\tpartner_bases_on_2plus_visits\n")   # partner base aligned directly to 2 or more different visits
    wc.write("hub\tvisits\tclass_bases\tclass_seqs\tref_positions\tref_positions_eq_visits\tmax_hops_to_ref\tref_span_bp\tref_clusters_1kb\tvisits_in_class\tother_ref_positions_nodes\n")
    wh.write("hub\tref_pos\thop\tfrom_seq\tfrom_pos\tto_seq\tto_pos\trecord\trun_len\tfrom_proj\tto_proj\tfar\n")
    for h in hubs:
        vs = sorted(o for o, _ in visits[h])
        nrec, rl_all, pb, withrun = set(), [], collections.defaultdict(set), 0
        for o in vs:
            got = list(partners(ref, o)); withrun += bool(got)
            for i, s, p, L in got: nrec.add(i); rl_all.append(L); pb[(s, p)].add(o)
        rl_all.sort()
        wd.write(f"{h}\t{len(vs)}\t{seglen[h]}\t{withrun}\t{len(nrec)}\t{rl_all[len(rl_all)//2] if rl_all else 'NA'}\t{rl_all[0] if rl_all else 'NA'}\t{len(pb)}\t{sum(len(v) > 1 for v in pb.values())}\n")
        seed = (ref, vs[0]); par = {seed: None}; dq = collections.deque([seed]); depth = {seed: 0}
        while dq:
            s, p = dq.popleft()
            for i, s2, p2, L in partners(s, p):
                if (s2, p2) not in par:
                    par[(s2, p2)] = (s, p, i, L); depth[(s2, p2)] = depth[(s, p)] + 1; dq.append((s2, p2))
        rp = sorted(p for s, p in par if s == ref)
        wc.write(f"{h}\t{len(vs)}\t{len(par)}\t{len({s for s, _ in par})}\t{len(rp)}\t{rp == vs}\t{max(depth[(ref, p)] for p in rp)}\t{rp[-1] - rp[0]}\t{1 + sum(b - a > 1000 for a, b in zip(rp, rp[1:]))}\t{len(set(vs) & set(rp))}\t{dict(collections.Counter(nodeat[p] for p in set(rp) - set(vs)))}\n")
        log(f"hub {h}: {len(vs)} visits, direct records {len(nrec)}, closure {len(par)} bases on {len({s for s, _ in par})} sequences, {len(rp)} reference positions (equal to visits: {rp == vs})")
        for p in rp:
            chain, x = [], (ref, p)
            while par[x] is not None:
                s, pp, i, L = par[x]; chain.append((s, pp, x[0], x[1], i, L)); used.add(i); x = (s, pp)
            for n, (s, pp, s2, p2, i, L) in enumerate(reversed(chain)):
                a, b = proj(s, pp), proj(s2, p2); fh = a is not None and b is not None and abs(a - b) > 10000
                if fh: far[i] += 1
                wh.write(f"{h}\t{p}\t{n + 1}\t{s}\t{pp}\t{s2}\t{p2}\t{i}\t{L}\t{a}\t{b}\t{fh}\n")
with open(f"{out}/records.tsv", 'w') as w:
    w.write("record\tquery\tq_len\tq_start\tq_end\tstrand\ttarget\tt_len\tt_start\tt_end\tdv\taln_query_bp\tfar_hops\n")
    for i in sorted(used):
        q, qs, qe, st, t, ts, te, dv, al = recs[i]
        w.write(f"{i}\t{q}\t{slen[q]}\t{qs}\t{qe}\t{st}\t{t}\t{slen[t]}\t{ts}\t{te}\t{dv}\t{al}\t{far[i]}\n")
log(f"end: {len(used)} records in the hop chains, {len(far)} of them with far hops")
