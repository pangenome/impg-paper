#!/usr/bin/env python3
"""One row per setting (span minimum, anchor ratio): score A of the 9 samples, mean on the tuned samples, the 40 AIS
homozygous-error windows of the k=63 default fixed, pos.S288C.30 windows not both_correct, NO_CALL rows, genotype-infer
wall time, and the two example windows.
Usage: 03-summary.py SK_DIR SETTING...   (SETTING = SPAN_RATIO, outputs in SK_DIR/cand/sSPAN_rRATIO)"""
import sys
sk, settings = sys.argv[1], sys.argv[2:]
S = ['pos.S288C.10', 'pos.S288C.30', 'pos.AIS.10', 'pos.AIS.30', 'sim.2', 'sim.5', 'sim.10', 'sim.30', 'sra.AIS']
TUNED = S[:4]
EXA, EXP = 'S288C#0#chrVII:441094-500182', 'S288C#0#chrII:35932-100160'

def tsv(p): return [l.rstrip('\n').split('\t') for l in open(p)]
def windows(d, sample):
    rows = tsv(f'{d}/score/windows.tsv'); h = rows[0]
    return [dict(zip(h, r)) for r in rows[1:] if r[0] == sample]
def iv(w):
    c, r = w.rsplit(':', 1); a, b = r.split('-'); return c, int(a), int(b)
def call(ws, name):
    c, a, b = iv(name)
    return ' + '.join(f"{w['phase0']}/{w['phase1']} {w['status']}" for w in ws if iv(w['window'])[0] == c and iv(w['window'])[1] < b and iv(w['window'])[2] > a) or 'no window'
def cands(path, prefix):
    sec, out = None, []
    for r in tsv(path):
        if r[0] == '#section': sec = r[1]; continue
        if sec == 'candidates' and r[0] != 'candidate_index' and r[1].startswith(prefix): out.append(f'{r[6]}/{float(r[7]):.3f}')
    return ' '.join(out) or 'none'

err = [w for w in windows(f'{sk}/k63', 'pos.AIS.30') if w['status'] == 'one_correct' and w['phase0'] == w['phase1'] and w['phase0'].startswith('AIS')]
assert len(err) == 40, len(err)
hdr = ['span', 'ratio'] + [f'A {s}' for s in S] + ['tuned mean', 'AIS err fixed', 'S288C.30 wrong', 'NO_CALL S288C.30/AIS.30/sra.AIS/sim.30', 'infer s', f'AIS ex. call', 'AIS ex. AIS#2 anchors/span', 'paralog ex. call', 'paralog ex. S288C#0 anchors/span']
print('| ' + ' | '.join(hdr) + ' |'); print('|' + '---|' * len(hdr))
for st in settings:
    span, ratio = st.split('_'); d = f'{sk}/cand/s{span}_r{ratio}'
    summ = {r[0]: r for r in tsv(f'{d}/score/summary.tsv')}
    a = {s: float(summ[s][-1]) for s in S}
    ws = windows(d, 'pos.AIS.30'); fixed = 0
    for e in err:
        c, x, y = iv(e['window']); good = sum(min(y, iv(w['window'])[2]) - max(x, iv(w['window'])[1]) for w in ws
            if iv(w['window'])[0] == c and iv(w['window'])[1] < y and iv(w['window'])[2] > x and w['status'] == 'both_correct' and {w['phase0'], w['phase1']} == {'AIS#1', 'AIS#2'})
        fixed += good >= 0.5 * (y - x)
    wrong = sum(w['status'] != 'both_correct' for w in windows(d, 'pos.S288C.30'))
    nc = '/'.join(str(sum('NO_CALL' in l for l in open(f'{d}/{s}.calls.tsv'))) for s in ('pos.S288C.30', 'pos.AIS.30', 'sra.AIS', 'sim.30'))
    stp = {r[0]: r for r in tsv(f'{d}/steps.tsv')}
    assert all(r[1] == '0' for r in stp.values()), f'{st}: a step failed'
    t = sum(float(stp[f'{s}.infer'][2]) for s in S)
    row = [span, ratio] + [f'{a[s]:.4f}' for s in S] + [f'{sum(a[s] for s in TUNED) / 4:.4f}', str(fixed), str(wrong), nc, f'{t:.0f}',
           call(ws, EXA), cands(f'{d}/example.ais.report.tsv', 'AIS#2#'), call(windows(d, 'pos.S288C.30'), EXP), cands(f'{d}/example.paralog.report.tsv', 'S288C#0#')]
    print('| ' + ' | '.join(row) + ' |')
