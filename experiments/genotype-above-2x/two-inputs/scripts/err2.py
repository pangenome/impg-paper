# Per region of tune at 30X: haplotypes lost by the stored programs and by two sums of logs
import sys, collections
from ev import *
D = load([r for r in REG if PART[r] == 'tune']); [d.update(np.load(f'{W}/base2/{r}.npz')) for r, d in D.items()]
from explore2f import V
t = sys.argv[1]; A = {'sum2': V([(1, 'impgd', 'nk+ek', ''), (1, 'syng', 'nk+ek', '')]), 'sum3': V([(1, 'impgd', 'nk+ek', ''), (1, 'syng', 'nk+ek', ''), (.3, 'impgd', 'em', '')])}; ST = h.stored(t); lost = {p: collections.Counter() for p in (*h.PROG, *A)}
for p in h.PROG:
    for (s, r), v in ST[p].items():
        if r in D: lost[p][r] += 2 - (0 if v is None else (v[2] > 33) + (v[3] > 33))
for p, f in A.items():
    for r, d in D.items(): q = right(d, pick(d, f(d, t))); lost[p][r] = 2 * len(q) - int(q.sum())
print('region', 'length', *lost, *(f'{i}:{b}' for i in ('impgd', 'syng') for b in ('nk', 'nm')), sep='\t')
for r in sorted(D, key=lambda r: -lost['sum3'][r])[:45]: print(r, int(r.split('_')[2]) - int(r.split('_')[1]), *(lost[p][r] for p in lost), *('%d/%d' % tuple(D[r][f'n.{i}.{b}'][::-1]) for i in ('impgd', 'syng') for b in ('nk', 'nm')), sep='\t')
print('all', '', *(sum(c.values()) for c in lost.values()), sep='\t')
