"""Time and memory of the rule for ONE person and one region, as impg would run it: the person with the median number of reads. Usage: one-person.py OUT.tsv TEST=INPUT=REGION ...   (one processor, one region after the other)"""
import collections, glob, gzip, os, resource, subprocess, sys, tarfile, tempfile, time
H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [f'{H}/final']; import numpy as np, rule as u
o = open(sys.argv[1], 'w'); print('test', 'input', 'region', 'candidates', 'reads', 'reads_s', 'reads_MB', 'virtual_s', 'virtual_MB', sep='\t', file=o)
def run(*a):   # seconds and MB of one fit
    s = f"import resource, subprocess, sys; subprocess.run(sys.argv[1:], check=True, stdout=subprocess.DEVNULL); r = resource.getrusage(resource.RUSAGE_CHILDREN); print(r.ru_utime + r.ru_stime, r.ru_maxrss / 1024)"; return [float(x) for x in subprocess.run([sys.executable, '-c', s, f'{H}/final/fit', *a], check=True, capture_output=True, text=True).stdout.split()]
for x in sys.argv[2:]:
    t, inp, r = x.split('='); g, p = u.PANEL.get(t, (f'{u.N}/cmrg-hprc', 'cmrg-hprc')); f = f'{u.G}/feat/reads/{u.READS[inp]}/{t}/{r}.tsv.gz'; n = collections.Counter(); z = np.load(f'{u.G}/feat/{inp}/{t}/{r}.npz')
    with gzip.open(f, 'rt') as h: head = next(h); [n.update((l.split('\t', 1)[0],)) for l in h]
    who = sorted(n, key=n.get)[len(n) // 2]
    with tempfile.TemporaryDirectory(prefix='above2x.rule.one.', dir='/dev/shm') as d:
        with gzip.open(f, 'rt') as h, gzip.open(f'{d}/r.gz', 'wt') as q: q.write(head); [q.write(l) for l in h if l.split('\t', 1)[0] == who]
        if inp == 'syng':
            with tarfile.open(glob.glob(f"{u.N}/dump/pos/{p}/{r.split('_')[0]}.*.tar.gz")[0]) as b: open(f'{d}/w', 'wb').write(b.extractfile(f'./grch38_1_{r}.tsv').read())
            np.savetxt(f'{d}/m', z['keys'][z['isnode'] & ~z['kept']].astype('i8'), '%d'); a, m = ['syng', f'{d}/w'], [f'{d}/m']
        else: a, m = ['graph', f'{g}/graphs/{inp}/{r}/g.gfa'], []
        A, B = run(*a, f'{d}/r.gz', f'{d}/o', *m), run(*a, 'virtual', f'{d}/o', *m)
    print(t, inp, r, len(z['names']), n[who], *(f'{y:.2f}' for y in (*A, *B)), sep='\t', file=o, flush=True)
