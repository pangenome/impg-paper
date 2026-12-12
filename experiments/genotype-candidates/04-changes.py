#!/usr/bin/env python3
"""Window-by-window changes of one sample between two impg genotype-infer runs scored by genotype_score.py (old and new
candidate settings). Windows of the two runs can be split differently (mosaic parts), so the comparison unit is a
segment: the overlap of one old window and one new window on the same contig.
Classes: new_error (status rank falls: both_correct 2 > one_correct 1 > none_correct 0), fixed (rank rises),
different_but_equal (same status, different haplotypes or paths), unchanged, unscored (true_haplotype_absent on a side),
only_old / only_new (bp in a window of one run only).
Cause of each changed segment, from:
- the candidates of `impg genotype cos --emit-report` on the new window (and on the old one) under the old and the new
  settings (same index and pack): a called path absent from the other setting's candidates was admitted by the lower span
  (new) or removed by the anchor ratio (old); anchors and span are reported;
- paralog: a called path on another chromosome than the window (contig names without PanSN prefix and _N suffix);
- identity gap of a wrong phase to the true haplotype the call misses (genotype_score.py identity.tsv: best panel
  identity minus the called haplotype's): near-tie = gap at most 0.002 (tolerance 0.001); duplicate = the wrong phase is
  acceptable for the true haplotype the other phase already covers (gap 0 there) and far from the missed one;
- the candidate set of the window under the two settings (candidates added and removed): a different set changes the
  nodes masked as shared with other candidates and so the cosine of every candidate;
- otherwise the same candidate set and a different choice (genotype-infer ranks and stitches with read evidence).
Usage: 04-changes.py SAMPLE OLD_DIR NEW_DIR OLD_OPTS NEW_OPTS IMPG PANEL PACK OUT_PREFIX
OLD_OPTS/NEW_OPTS: "SPAN,RATIO". Writes OUT_PREFIX.segments.tsv, OUT_PREFIX.summary.tsv, OUT_PREFIX.examples.txt."""
import collections, os, re, subprocess, sys, time
sample, od, nd, oo, no, impg, panel, pack, out = sys.argv[1:10]
def log(m): print(f"[{time.strftime('%F %T %Z')}] changes {sample}: {m}", file=sys.stderr, flush=True)
RANK = {'both_correct': 2, 'one_correct': 1, 'none_correct': 0}
def tsv(p): return [l.rstrip('\n').split('\t') for l in open(p)]
def iv(w): c, r = w.rsplit(':', 1); a, b = r.split('-'); return c, int(a), int(b)
def chrom(contig): return re.sub(r'_\d+$', '', contig.rsplit('#', 1)[-1])

def load(d):
    W = [dict(zip(tsv(f'{d}/score/windows.tsv')[0], r)) for r in tsv(f'{d}/score/windows.tsv')[1:] if r[0] == sample]
    rows = collections.defaultdict(list)
    t = tsv(f'{d}/score/rows.tsv')
    for r in t[1:]:
        if r[0] == sample: rows[r[3]].append(dict(zip(t[0], r)))
    ident = collections.defaultdict(dict)
    t = tsv(f'{d}/score/identity.tsv')
    for r in t[1:]: ident[r[0]][r[1]] = dict(zip(t[0][2:], map(float, r[2:])))
    return W, rows, ident
OW, OR, OI = load(od); NW, NR, NI = load(nd)
log(f'{len(OW)} old windows, {len(NW)} new windows')

cand_cache = {}
def candidates(window, opts):
    key = (window, opts)
    if key not in cand_cache:
        span, ratio = opts.split(',')
        rep = f'{out}.cos/{window.replace("#", "_").replace(":", "_")}.s{span}_r{ratio}.tsv'
        os.makedirs(os.path.dirname(rep), exist_ok=True)
        cmd = [impg, 'genotype', 'cos', '-a', panel, '-p', pack, '-r', window, '--ploidy', '2', '--top-n', '1', '--min-span-fraction', span,
               '--min-anchor-ratio', ratio, '--emit-report', rep, '-t', '1']
        p = subprocess.run(cmd, capture_output=True, text=True)
        if p.returncode != 0:
            log(f'genotype cos {window} {opts}: exit {p.returncode}: {p.stderr.strip().splitlines()[-1]}')
            cand_cache[key] = None
        else:
            sec, cs = None, []
            for r in tsv(rep):
                if r[0] == '#section': sec = r[1]; continue
                if sec == 'candidates' and r[0] != 'candidate_index': cs.append((r[1], int(r[3]), int(r[4]), int(r[6]), float(r[7])))
            cand_cache[key] = cs
    return cand_cache[key]

def match(cs, path, s, e):
    if cs is None: return None
    hit = [c for c in cs if c[0] == path and c[1] < e and c[2] > s]
    return max(hit, key=lambda c: min(e, c[2]) - max(s, c[1])) if hit else None

def gaps(ident, window, hap):
    # gap to each true haplotype, in name order (true1, true2 of genotype_score.py)
    v = ident.get(window, {})
    return [v[t]['best'] - v[t][hap] if hap in v[t] else float('nan') for t in sorted(v)]

def wrong_phase_kind(rows, ident, window):
    # for each wrong phase: gap to the true haplotype the call misses, and the kind (near_tie, duplicate, wrong)
    oks = [((r['ok_true1'] == 'True'), (r['ok_true2'] == 'True')) for r in rows]
    out = []
    for i, r in enumerate(rows):
        if any(oks[i]): continue
        other = [oks[j] for j in range(len(rows)) if j != i]
        covered = {k for o in other for k in (0, 1) if o[k]}
        missed = [k for k in (0, 1) if k not in covered] or [0, 1]
        g = gaps(ident, window, r['haplotype'])
        gm = min(g[k] for k in missed)
        kind = 'near_tie' if gm <= 0.002 else ('duplicate' if any(g[k] <= 0.001 for k in covered) else 'wrong')
        out.append((r, gm, kind))
    return out

def cand_diff(a, b):
    # candidates of b absent from a, by path and overlapping interval
    if a is None or b is None: return None
    return [c for c in b if not any(x[0] == c[0] and x[1] < c[2] and x[2] > c[1] for x in a)]

def describe(rows, ident, window, cs_here, cs_other):
    out, flags = [], set()
    for r in sorted(rows, key=lambda r: r['phase']):
        c = match(cs_here, r['path'], int(r['path_start']), int(r['path_end']))
        o = match(cs_other, r['path'], int(r['path_start']), int(r['path_end']))
        g = min(gaps(ident, window, r['haplotype']))
        ok = r['ok_true1'] == 'True' or r['ok_true2'] == 'True'
        para = chrom(r['path']) != chrom(iv(window)[0])
        if para: flags.add('paralog')
        if c is not None and o is None and cs_other is not None: flags.add('not_a_candidate_in_other')
        out.append(f"{r['path']}:{r['path_start']}-{r['path_end']} {'ok' if ok else 'wrong'} gap {g:.5f}"
                   + (f" anchors {c[3]} span {c[4]:.3f}" if c else ' (no matching candidate)') + (' PARALOG' if para else '')
                   + (' [absent from the other setting]' if c is not None and o is None and cs_other is not None else ''))
    return out, flags

segs = []
for o in OW:
    oc, oa, ob = iv(o['window'])
    for n in NW:
        nc, na, nb = iv(n['window'])
        if nc != oc or na >= ob or nb <= oa: continue
        a, b = max(oa, na), min(ob, nb)
        segs.append((o, n, oc, a, b))
cov = lambda W: {w['window']: iv(w['window'])[2] - iv(w['window'])[1] for w in W}
used_o = collections.Counter(); used_n = collections.Counter()
for o, n, c, a, b in segs: used_o[o['window']] += b - a; used_n[n['window']] += b - a
only_old = sum(v - used_o[k] for k, v in cov(OW).items()); only_new = sum(v - used_n[k] for k, v in cov(NW).items())

summary = collections.defaultdict(lambda: [0, 0]); causes = collections.defaultdict(collections.Counter); examples = {}
with open(f'{out}.segments.tsv', 'w') as f:
    f.write('sample\tcontig\tstart\tend\tbp\tclass\told_window\told_status\told_call\tnew_window\tnew_status\tnew_call\tcause\told_detail\tnew_detail\n')
    for o, n, c, a, b in segs:
        so, sn = o['status'], n['status']
        if so not in RANK or sn not in RANK: cls = 'unscored'
        elif RANK[sn] < RANK[so]: cls = 'new_error'
        elif RANK[sn] > RANK[so]: cls = 'fixed'
        else:
            po = sorted((r['path'], r['path_start'], r['path_end']) for r in OR[o['window']])
            pn = sorted((r['path'], r['path_start'], r['path_end']) for r in NR[n['window']])
            cls = 'unchanged' if (sorted([o['phase0'], o['phase1']]) == sorted([n['phase0'], n['phase1']]) and po == pn) else 'different_but_equal'
        cause, od_, nd_ = '', '', ''
        if cls in ('new_error', 'fixed', 'different_but_equal'):
            co_o, co_n = candidates(o['window'], oo), candidates(o['window'], no)
            cn_o, cn_n = candidates(n['window'], oo), candidates(n['window'], no)
            od_l, of = describe(OR[o['window']], OI, o['window'], co_o, co_n)
            nd_l, nf = describe(NR[n['window']], NI, n['window'], cn_n, cn_o)
            parts = []
            if 'not_a_candidate_in_other' in nf: parts.append('new call uses a candidate absent with the old settings (lower span)')
            if 'not_a_candidate_in_other' in of: parts.append('old call used a candidate removed by the new settings (anchor ratio or span)')
            if 'paralog' in nf: parts.append('new call has a paralog')
            if 'paralog' in of: parts.append('old call had a paralog')
            side = (NR[n['window']], NI, n['window'], 'new') if cls in ('new_error', 'different_but_equal') else (OR[o['window']], OI, o['window'], 'old')
            for r, gm, kind in wrong_phase_kind(side[0], side[1], side[2]):
                parts.append({'near_tie': f'{side[3]} wrong phase is a near-tie', 'duplicate': f'{side[3]} wrong phase duplicates the covered true haplotype', 'wrong': f'{side[3]} wrong phase is a different haplotype'}[kind])
                nd_ += f" ; {side[3]} wrong phase {r['haplotype']} gap to the missed true haplotype {gm:.5f} ({kind})"
            added, removed = cand_diff(cn_o, cn_n), cand_diff(cn_n, cn_o)
            if added is None or removed is None: parts.append('candidate set unknown (genotype cos failed)')
            elif added or removed:
                parts.append('candidate set changed')
                nd_ += ' ; candidates added by the new settings: ' + (', '.join(f'{c[0]}:{c[1]}-{c[2]} {c[3]}/{c[4]:.3f}' for c in sorted(added, key=lambda c: -c[3])[:5]) or 'none') + f' ({len(added)})'
                nd_ += ' ; removed: ' + (', '.join(f'{c[0]}:{c[1]}-{c[2]} {c[3]}/{c[4]:.3f}' for c in sorted(removed, key=lambda c: -c[3])[:5]) or 'none') + f' ({len(removed)})'
            else: parts.append('same candidate set')
            cause = ', '.join(parts); od_, nd_ = ' | '.join(od_l), ' | '.join(nd_l) + nd_
            for p in parts: causes[cls][p] += 1
        summary[cls][0] += 1; summary[cls][1] += b - a
        f.write(f"{sample}\t{c}\t{a}\t{b}\t{b - a}\t{cls}\t{o['window']}\t{so}\t{o['phase0']}/{o['phase1']}\t{n['window']}\t{sn}\t{n['phase0']}/{n['phase1']}\t{cause}\t{od_}\t{nd_}\n")
        if cls in ('new_error', 'fixed', 'different_but_equal') and (cls not in examples or b - a > examples[cls][0]):
            examples[cls] = (b - a, f"{c}:{a}-{b} ({b - a} bp)\n  old {o['window']} {so} {o['phase0']}/{o['phase1']}: {od_}\n  new {n['window']} {sn} {n['phase0']}/{n['phase1']}: {nd_}\n  cause: {cause}")
with open(f'{out}.summary.tsv', 'w') as f:
    f.write('sample\tclass\tsegments\tbp\tcauses\n')
    for cls in ('new_error', 'fixed', 'different_but_equal', 'unchanged', 'unscored'):
        s = summary.get(cls, [0, 0])
        f.write(f"{sample}\t{cls}\t{s[0]}\t{s[1]}\t{'; '.join(f'{k}: {v}' for k, v in causes[cls].most_common())}\n")
    f.write(f'{sample}\tonly_old\t-\t{only_old}\t\n{sample}\tonly_new\t-\t{only_new}\t\n')
with open(f'{out}.examples.txt', 'w') as f:
    for cls in ('new_error', 'fixed', 'different_but_equal'):
        f.write(f'## {sample} {cls}\n{examples[cls][1] if cls in examples else "none"}\n\n')
log(f'done: {dict((k, tuple(v)) for k, v in summary.items())}, only_old {only_old} bp, only_new {only_new} bp')
