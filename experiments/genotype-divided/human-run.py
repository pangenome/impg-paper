#!/usr/bin/env python3
"""impg genotype with SYNG of several versions on the regions of the human tests where their candidates differ (regions.py), every person of the nine tests.
The reads of the whole chromosome make the GAF, as in the stored runs, and the pack is the stored one. Paths of ../genotype-human/old-bugs-pr/syng.py. Usage: human-run.py JOBS VARIANT,... I/N (Slurm, N nodes, I from 0), a variant is a folder of contigs/bin"""
import os, subprocess, sys, time, hashlib, shutil, collections
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, '/moosefs/guarracino/impg-paper/genotype-human-genofix/scripts'); import syng as S
V = sys.argv[2].split(','); M = '/moosefs/guarracino/tmp/impg-paper/contigs'; O = f'{M}/human'; W = '/scratch/guarracino/tmp/impg-paper/contigs'; P = S.P
SETS = {'cmrg-hprc': 'cmrg.hprc', 'cmrg-1X': 'cmrg.hprc', 'cmrg-2X': 'cmrg.hprc', 'cmrg-5X': 'cmrg.hprc', 'cmrg-hgsvc': 'cmrg.hgsvc', 'cmrg-new': 'cmrg.hgsvc', 'sv-hprc': 'sv.hprc', 'sv-new': 'sv.hprc', 'sv-hgsvc': 'sv.hgsvc'}
R = {s: [l.strip() for l in open(f'{M}/scan/{s}.changed.txt')] for s in set(SETS.values())}
os.makedirs(W, exist_ok=True); subprocess.run(['rsync', '-a', f'{P}/genotype-above-2x/features-syng/soft/ubuntu2404', f'{P}/genotype-human-holdout/lib', f'{M}/bin', f'{W}/'], check=True)
def run(cmd, err):
    with open(err, 'ab') as e: r = subprocess.run(['singularity', '-s', 'exec', '-B', '/scratch', '-B', '/moosefs', f'{W}/ubuntu2404', 'env', f'LD_LIBRARY_PATH={W}/lib', *cmd], stdout=e, stderr=e).returncode
    if r: raise SystemExit(f'exit {r}: {" ".join(cmd)}, see {err}')
def unit(a):
    t, c, s = a; d = f'{W}/run/{t}.{c}.{s}'; done = f'{O}/{t}/{V[-1]}/all/run/syng/{c}/{s}.default.calls.tsv'
    if os.path.exists(done): return 0
    os.makedirs(d, exist_ok=True); os.makedirs(f'{O}/logs', exist_ok=True); err = f'{O}/logs/{t}.{c}.{s}.log'; seen = set(); I = f'{W}/index/{S.CONF[t][0].replace("/", "_")}/{c}/panel'
    try:
        with open(f'{d}/r.fa', 'wb') as o:
            for _, b, e in S.targets(t, c):
                for k in ('mapped', 'unmapped'):
                    L = subprocess.run(['zcat', f'{S.CONF[t][1]}/{s}/{c}_{b}_{e}.{k}.fa.gz'], check=True, capture_output=True).stdout.split(b'\n')
                    for h, q in zip(L[0::2], L[1::2]):
                        x = hashlib.md5(h + b'\t' + q).digest()
                        if x not in seen: seen.add(x); o.write(h + b'\n' + q + b'\n')
        run([f'{W}/bin/base/impg', 'map', '-a', I, '-q', f'{d}/r.fa', '-o', 'gaf', '-O', f'{d}/r.gaf', '-t', '2'], err); os.remove(f'{d}/r.fa')
        with open(f'{d}/t.bed', 'w') as o: [print(f'grch38#1#{c}', *x.split('_')[1:], x, sep='\t', file=o) for x in R[SETS[t]] if x.split('_')[0] == c]
        for v in V:
            run([f'{W}/bin/{v}/impg', 'genotype', '-a', I, '-p', f'{S.CONF[t][2]}/{c}/{s}.pack', '--gaf', f'{d}/r.gaf', '--target-bed', f'{d}/t.bed', '-t', '2', '-O', f'{d}/{v}.tsv'], err)
            o = f'{O}/{t}/{v}/all/run/syng/{c}'; os.makedirs(o, exist_ok=True); shutil.copy(f'{d}/{v}.tsv', f'{o}/{s}.default.calls.tsv')
        shutil.rmtree(d); return 0
    except BaseException as e: S.log(f'{a} FAILED: {type(e).__name__} {e}'); return 1
J = [(t, c, s) for t, x in SETS.items() for c in sorted({r.split('_')[0] for r in R[x]}) for s in S.people(t, c)]
i, n = map(int, sys.argv[3].split('/')); J = J[i::n]   # one node takes every n-th run
S.log(f'{len(J)} runs, ' + ', '.join(f'{t} {n}' for t, n in collections.Counter(t for t, _, _ in J).items()) + f', regions {({k: len(v) for k, v in R.items()})}')
for g, c in sorted({(S.CONF[t][0], c) for t, c, _ in J}): d = f'{W}/index/{g.replace("/", "_")}/{c}'; os.makedirs(d, exist_ok=True); subprocess.run(['rsync', '-a', f'{g}/{c}/', f'{d}/'], check=True)
S.log('indexes copied')
with ThreadPoolExecutor(int(sys.argv[1])) as ex:
    bad = n = 0
    for r in ex.map(unit, J):
        bad += r; n += 1
        if n % 100 == 0: S.log(f'{n} of {len(J)} runs, {bad} failed')
S.log(f'end: {len(J)} runs, {bad} failed'); open(f'{O}/done.{i}', 'w').write(f'{bad}\n')
