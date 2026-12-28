#!/usr/bin/env python3
"""Question 2: why the rule calls a wrong pair, for every sample-region of a test (right and wrong). The step that scores is rule.py itself, and the classes are those of the stored call. same_call = 0 when rule.py gives another pair on this processor (equal pairs in another order), right_of_the_other_call = its haplotypes over QV 33.
Usage: cause.py PROCESSES OUT.tsv TEST=INPUT...   INPUT = impgd, impgw or syng
Reference pair = the two sequences of the person, for a new person the two panel sequences with the highest QV. D = SCORE(reference pair) - SCORE(called pair).
class of a wrong sample-region:
  no candidate   a sequence of the reference pair is not among the candidates (nothing overlaps it on its contig)
  same pair      the called pair is the reference pair, only its ends give a QV up to 33
  hidden         the two pairs have the same number of every node and edge that the rule may use (graph: all, SYNG: those that impg does not mask)
  tie            other nodes, but D = 0 (under 1e-6): no read pair and no virtual read pair tells the two apart
  choice         D > 0, the reference pair has the higher SCORE and the step of the expected closeness takes another pair
  rule           D < 0, and D stays under 0 when every group of read pairs has exactly its expected number, so the SCORE prefers the called pair also with the reads that the reference pair would give
  all others with D < 0: what makes the reference pair win when we give one group of read pairs its expected number (from the virtual pairs of the reference pair and lambda)
    reads missing      only when we raise the groups with under half of the expected read pairs
    reads elsewhere    only when we cut the groups with over 1.5 times the expected read pairs + 1 (read pairs that the two sequences do not explain)
    either, both       each of the two alone, or only the two together
    other              the called pair still wins
right sample-regions: class = right, and all other columns compare the reference pair with the wrong pair that has the highest SCORE (control: how often do the reads miss where the call is right?)
count = the class of mxsum.py (coverage of the nodes, limit one half): missing, extra, missing and extra, favour the true pair"""
import collections, os, sys, tempfile, time
R0 = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [R0, f'{R0}/rule']
from base import *; import rule as u
from concurrent.futures import ProcessPoolExecutor
TMP = '/scratch/guarracino/tmp/impg-paper/above2x'; C = ('test', 'input', 'region', 'sample', 'target', 'right', 'very_wrong', 'state', 'class', 'count', 'D', 'D_reads', 'D_length', 'D_missing_filled', 'D_elsewhere_cut', 'D_both', 'D_expected_reads', 'D_expected_reads_full_length_term', 'D_full_length_term', 'true_only_reads', 'true_only_expected', 'called_only_reads', 'called_only_expected', 'bases_called_minus_true', 'read_pairs', 'depth', 'share_missing', 'share_elsewhere', 'candidates', 'locityper', 'cosigt', 'today', 'same_call', 'right_of_the_other_call')
def region(a):
    t, inp, r, J = a; cap = []; f0 = u.fit; o = []
    def fit(*x): v = f0(*x); cap.append(v); return v
    u.fit = fit
    with tempfile.TemporaryDirectory(prefix='losses.', dir=TMP) as tmp: s = u.Input(inp, t, r, tmp)
    u.fit = f0; _, _, _, vrow, vptr, vidx, vcnt = cap[1]; del cap; M = mat(SET[t], r); ix = {n: i for i, n in enumerate(s.names)}; P = [place(n) for n in s.names]; V = u.VAL
    def find(n):
        if n in ix: return ix[n]
        c, x, y = place(n); m = max(((min(y, b) - max(x, a), i) for i, (d, a, b) in enumerate(P) if d == c), default=(0, None)); return m[1] if m[0] > 0 else None
    z = np.load(f'{G}/feat/{inp}/{t}/{r}.npz'); MM = z['M'].astype('i4'); used = z['kept'] if inp == 'syng' else np.ones(MM.shape[1], bool); nodes = used & z['isnode']; vkey = np.searchsorted(s.key[:-1] if inp != 'syng' else s.key, s.hash(vrow)); nG = len(s.key)
    def both(*a):   # virtual read pairs of two candidates, by row of the fits
        v = np.zeros(len(vrow)); [np.add.at(v, vidx[vptr[y]:vptr[y + 1]], vcnt[vptr[y]:vptr[y + 1]]) for y in a]; return v
    at = [M.find(n) for n in s.names]; hit = {x: np.array([(M.q[y, M.true[x]] if y is not None else OWN.get((M.st, r, n, x), 0)) > 33 for y, n in zip(at, s.names)]).astype(int) for x in {x for y in J for x in y[2]}}
    lnp = lambda row, i, j: u.LN[np.minimum(row[:, -1] // 10, 25), row[:, i], row[:, j]].astype(float)
    for p, call, T, target, q, others in J:
        ref = T if not t.endswith('new') else tuple(M.names[i] for i in M.best(T)); S = s.score(p)[0]; again = u.call(s, S, p)[:2]; good = hi(q) >= target; base = [t, inp, r, p, target, hi(q), lo(q), 'right' if good else 'wrong']; same = int(again == call)
        i, j = (find(n) for n in ref); k, l = (ix[n] for n in call); tail = lambda *x: o.append((*base, *x, s.H, *others, same, '' if same else hi(M.pair(again, T))))
        if i is None or j is None: tail('no candidate', *[''] * 19); continue
        if S is None: tail('no reads', *[''] * 19); continue
        idx, cnt = s.idx[s.ptr[s.at[p]]:s.ptr[s.at[p] + 1]], s.cnt[s.ptr[s.at[p]]:s.ptr[s.at[p] + 1]].astype(float); row = s.row[idx]; x = s.X[s.people.index(p)]; n0 = cnt.sum(); bas = (x[s.node] * s.len[s.node]).sum(); depth = (x[s.core] * s.len[s.core]).sum() / s.len[s.core].sum() if s.core.any() else bas / s.L.mean(); lam = depth / 2 * n0 / bas
        key, g = np.unique(np.concatenate([s.hash(row), s.key]), return_inverse=True); g = g.ravel(); gr, gv = g[:len(row)], g[len(row):]; m = len(key); n = np.bincount(gr, cnt, m); w = 1 / (1 + u.PHI * n); E = np.zeros((m, s.H)); np.add.at(E, gv, s.E); e = lam * (E[:, i] + E[:, j]); rest = np.zeros(m, bool); rest[gv[-1]] = inp != 'syng'   # rest = the bases that no virtual pair covers
        vc = both(i, j); miss = (n < .5 * e) & ~rest; more = (n > 1.5 * e + 1) & ~rest
        fits = V[row[:, i]] + V[row[:, j]]; share = (np.maximum(e - n, 0)[miss].sum() / max(e[~rest].sum(), 1e-9), cnt[fits < .3].sum() / n0); size = int(s.L[k] + s.L[l] - s.L[i] - s.L[j]); info = (size, int(n0), f'{depth:.2f}', f'{share[0]:.4f}', f'{share[1]:.4f}')
        if good:   # control: the reference pair against the wrong pair with the highest SCORE
            y = np.triu(np.where(np.maximum(hit[T[0]][:, None] + hit[T[1]], hit[T[0]] + hit[T[1]][:, None]) < target, 1, 0)) > 0; y &= np.isfinite(S)
            if not y.any(): tail('no wrong pair', *[''] * 14, *info); continue
            k, l = np.unravel_index(np.where(y, S, -np.inf).argmax(), S.shape); size = int(s.L[k] + s.L[l] - s.L[i] - s.L[j]); info = (size, *info[1:])
        elif {i, j} == {k, l}: tail('same pair', *[''] * 14, *info); continue
        d = cnt * (lnp(row, i, j) - lnp(row, k, l)); A = np.bincount(gr, d, m); B = -u.KAPPA * lam * (E[:, i] + E[:, j] - E[:, k] - E[:, l]); D = w * (A + B); X = lam * np.bincount(gv[vkey], vc * (lnp(vrow, i, j) - lnp(vrow, k, l)), m); W = 1 / (1 + u.PHI * e); F = np.where(rest, D, W * (X + B)); tot = D.sum(); assert abs(tot - (S[i, j] - S[k, l])) < .02 + 1e-5 * abs(S[i, j]), (t, inp, r, p, tot, S[i, j] - S[k, l])
        win = lambda c: D[~c].sum() + F[c].sum(); D1, D2, D3, D4 = win(miss), win(more), win(miss | more), win(~rest); U, W2 = MM[i] + MM[j], MM[k] + MM[l]
        dn = np.median((x[nodes & (U > 0)] / U[nodes & (U > 0)]) if (nodes & (U > 0)).any() else [0.]); c4 = lambda a, b: ((x - b * dn)[nodes & (a > b)].sum(), ((a - b) * dn)[nodes & (a > b)].sum()); a1, b1 = c4(U, W2); a2, b2 = c4(W2, U); low, high = b1 > 0 and a1 / b1 < .5, b2 > 0 and a2 / b2 >= .5
        cl = 'right' if good else 'hidden' if (U == W2)[used].all() else 'tie' if abs(tot) < 1e-6 else 'choice' if tot > 0 else 'rule' if D4 < 0 else {(1, 0): 'reads missing', (0, 1): 'reads elsewhere', (1, 1): 'either'}.get((D1 >= 0, D2 >= 0), 'both' if D3 >= 0 else 'other')
        tail(cl, 'missing and extra' if low and high else 'missing' if low else 'extra' if high else 'favour the true pair', *(f'{v:.2f}' for v in (tot, (w * A).sum(), (w * B).sum(), D1, D2, D3, D4, np.where(rest, w * (A + 2 * B), W * (X + 2 * B)).sum(), (w * (A + 2 * B)).sum(), a1, b1, a2, b2)), *info)
    return t, inp, r, o
if __name__ == '__main__':
    n, out, *A = sys.argv[1:]; t0 = time.time(); log = lambda m: print(f"[{time.strftime('%F %T %Z')}] {m}", flush=True); log(f'start {A}, {n} processes'); W = []
    for a in A:
        t, inp = a.split('='); T, Q, N, gene, target = scored(t); rule = f'rule.{inp}'; by = collections.defaultdict(list)
        for k in T: by[k[1]].append((k[0], N[rule][k], T[k], target[k], Q[rule][k], [hi(Q[p].get(k)) for p in ('locityper', 'cosigt', RULE[rule][1])]))
        only = os.environ.get('REGIONS', '').split(); W += [(t, inp, r, J) for r, J in by.items() if not only or r in only]
    W.sort(key=lambda x: -kb(x[2]) * len(x[3])); done = collections.Counter(); log(f'{len(W)} regions of a test and an input, {sum(len(x[3]) for x in W)} sample-regions'); mat.cache_clear(); scored.cache_clear()
    from concurrent.futures import as_completed
    with ProcessPoolExecutor(int(n), max_tasks_per_child=None) as ex, open(out, 'w') as f:
        print(*C, sep='\t', file=f)
        for y in as_completed([ex.submit(region, x) for x in W]):
            t, inp, r, o = y.result(); [print(*x, sep='\t', file=f) for x in o]; f.flush(); done['regions'] += 1; done['sample_regions'] += len(o)
            if done['regions'] % 100 == 0: log(dict(done))
    log(f'end {dict(done)}, {time.time() - t0:.0f} s')
