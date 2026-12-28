# Do two assemblies of one person agree on the number of copies at the places where the reads miss? People with an assembly of the HPRC and one of the HGSVC, copies of the 21-mers that only the region has (chk_kmers.py). chk_two.py
from chk_common import *
A=collections.defaultdict(lambda:[set(),np.zeros(6)])
for f in sorted(os.listdir(O+'/kmers')):
    if not f.endswith('.pkl'): continue
    for o in pickle.load(open(f'{O}/kmers/{f}','rb')):
        if o['two'] is None or o['t'] not in P4: continue
        for nm,m in(('low and deciding',o['low']&o['dec']),('other syncmers',~o['low'])):
            if m.any(): x,y=o['two'][0][:,m]; a=A[o['t'],o['g'],nm]; a[0].add(o['s']); a[1]+=[1,x.sum(),y.sum(),(x>0).sum(),((x>0)&(x==y)).sum(),((x>0)&(np.abs(x-y)>.1*x)).sum()]
for (t,g,nm),(s,v) in sorted(A.items()): print(f'{t} {g} | {nm}: people {len(s)}, sample-regions {v[0]:.0f}, copies in the assembly of the test {v[1]:.0f}, in the other assembly {v[2]:.0f} | syncmers with such 21-mers {v[3]:.0f}, the same number of copies at {v[4]:.0f} ({100*v[4]/max(1,v[3]):.1f}%), over 10% apart at {v[5]:.0f}')
