#!/usr/bin/env python3
"""Per syncmer length: score A, AIS homozygous-error windows fixed, example window, masked nodes, NO_CALL windows, costs.
Usage: 02-summary.py SK_DIR K... (the first K is the control; its pos.AIS.30 one_correct AIS homozygous windows are the error set)"""
import sys, os, glob, collections
sk, ks = sys.argv[1], sys.argv[2:]
S = ['pos.S288C.10', 'pos.S288C.30', 'pos.AIS.10', 'pos.AIS.30', 'sim.2', 'sim.5', 'sim.10', 'sim.30', 'sra.AIS']
EX = 'S288C#0#chrVII:441094-500182'

def tsv(p):
    return [l.rstrip('\n').split('\t') for l in open(p)]

def windows(k, sample):
    rows = tsv(f'{sk}/k{k}/score/windows.tsv'); h = rows[0]
    return [dict(zip(h, r)) for r in rows[1:] if r[0] == sample]

def iv(w):
    c, r = w.rsplit(':', 1); a, b = r.split('-'); return c, int(a), int(b)

err = [w for w in windows(ks[0], 'pos.AIS.30') if w['status'] == 'one_correct' and w['phase0'] == w['phase1'] and w['phase0'].startswith('AIS')]
print(f'# error set: {len(err)} pos.AIS.30 windows called AIS#1/AIS#1 or AIS#2/AIS#2 with status one_correct in k{ks[0]}, {sum(int(w["window_bp"]) for w in err)} bp', file=sys.stderr)
out = collections.OrderedDict()
for k in ks:
    d = f'{sk}/k{k}'; o = out[k] = {}
    summ = {r[0]: r for r in tsv(f'{d}/score/summary.tsv')}
    for s in S:
        o[f'A {s}'] = summ[s][-1]
        o[f'NO_CALL {s}'] = sum('NO_CALL' in l for l in open(f'{d}/{s}.calls.tsv'))
    ws = windows(k, 'pos.AIS.30'); fixed = 0; fixed_bp = 0; tot = 0
    for e in err:
        c, a, b = iv(e['window']); good = 0
        for w in ws:
            c2, a2, b2 = iv(w['window'])
            if c2 == c and a2 < b and b2 > a and w['status'] == 'both_correct' and {w['phase0'], w['phase1']} == {'AIS#1', 'AIS#2'}:
                good += min(b, b2) - max(a, a2)
        tot += b - a; fixed_bp += good; fixed += good >= 0.5 * (b - a)
        if e['window'] == EX: o['example call'] = ';'.join(f"{w['window']}={w['phase0']}/{w['phase1']}:{w['status']}" for w in ws if iv(w['window'])[0] == c and iv(w['window'])[1] < b and iv(w['window'])[2] > a)
    o['AIS err windows fixed (>=50% bp both_correct het)'] = f'{fixed} of {len(err)}'
    o['AIS err bp fixed'] = f'{fixed_bp / tot:.4f}'
    sec = None; ex = []
    for r in tsv(f'{d}/example.report.tsv'):
        if r[0] == '#section': sec = r[1]; continue
        if sec == 'candidates' and r[0] != 'candidate_index' and r[1].startswith('AIS#2#'): ex.append(f'{r[2]} anchors {r[6]} span {r[7]}')
    o['example AIS#2 candidates (no span minimum)'] = '; '.join(ex) or 'none'
    masked = [int(l.split('\t')[1]) for f in glob.glob(f'{d}/cos-calls/*.tsv') for l in open(f) if l.startswith('#shared_nodes_masked\t')]
    o['masked nodes (sum over windows, pos.AIS.30)'] = f'{sum(masked)} in {len(masked)} windows'
    ex_rc = collections.Counter(l.split('\t')[1].strip() for l in open(f'{d}/cos-calls/exit.tsv'))
    o['genotype cos exit codes'] = ' '.join(f'{c}:{n}' for c, n in sorted(ex_rc.items()))
    idx = glob.glob(f'{d}/yeast12-cer.k{k}.syng.*')
    o['index bytes'] = sum(os.path.getsize(f) for f in idx)
    o['GBWT vertices (2 per syncmer node)'] = next(l.split()[3] for l in open(f'{d}/sim.2.infer.log') if l.startswith('read GBWT with'))
    st = {r[0]: r for r in tsv(f'{d}/steps.tsv')}
    assert all(r[1] == '0' for n, r in st.items() if not n.startswith('cos')), f'k{k}: a step failed'
    o['syng wall s / peak RSS KiB'] = f"{st['syng'][2]} / {st['syng'][5]}"
    for step in ('map.pack', 'map.gaf', 'infer'):
        wall = sum(float(st[f'{s}.{step}'][2]) for s in S); rss = max(int(st[f'{s}.{step}'][5]) for s in S)
        o[f'{step} wall s (sum 9 samples) / max RSS KiB'] = f'{wall:.1f} / {rss}'
    o['sra.AIS map.pack+map.gaf+infer wall s'] = f"{sum(float(st[f'sra.AIS.{x}'][2]) for x in ('map.pack', 'map.gaf', 'infer')):.1f}"
keys = list(out[ks[0]].keys())
print('| metric | ' + ' | '.join(f'k={k}' for k in ks) + ' |')
print('|---|' + '---|' * len(ks))
for key in keys:
    print(f'| {key} | ' + ' | '.join(str(out[k].get(key, '')) for k in ks) + ' |')
