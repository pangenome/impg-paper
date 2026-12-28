# Table of chk_kmers.py: do the missing reads exist in the whole read set? Shares of the expected reads by k-mer length, and extrapolated to 0 bases, f21*(f21/f31)^2.1. Reads with many differences and reads with few make the true value at 0 bases higher, never lower, so "in no read" is at most what we print.
# chk_kmers_sum.py [PERSON,...]   joins the alignments of chk_align.py: low and deciding syncmers with under half of the expected placed reads
from chk_common import *
P=sys.argv[1].split(',') if len(sys.argv)>1 else [f[:-4] for f in sorted(os.listdir(O+'/kmers')) if f.endswith('.pkl')]; R=[o for s in P for o in pickle.load(open(f'{O}/kmers/{s}.pkl','rb'))]; say('people',len(P),'sample-regions',len(R)); NAME={'chr21_43034066_43189189':'CBS','chr22_15326560_15928214':'POTEH'}
AL={}
for t in P4:
    for f in glob.glob(f'{O}/align/{t}/*.pkl'):
        s=os.path.basename(f).split('.')[0]
        if s in P:
            for r,a in pickle.load(open(f,'rb')).items():
                if a['status']=='ok': AL[t,s,r]=a
def line(name,V):
    E=N=Es=0.; B=np.zeros((3,5)); W=np.zeros((3,5)); pl=np.zeros(5); rec=0.; n=n0=0; two=np.zeros(2); lr=np.zeros(5)
    for o,m in V:
        if not m.any(): continue
        e=o['e']*o['k']; E+=e[m].sum(); N+=o['N'][m].sum(); n+=int(m.sum()); g=m&np.isfinite(o['F']).all(0)&np.isfinite(o['R']).all(0); Es+=e[g].sum(); n0+=int(g.sum())
        for i,k in enumerate(('F','R')): B[i]+=(e*np.nan_to_num(o[k]))[:,g].sum(1); W[i]+=e[g].sum()
        for j in range(5): h=m&np.isfinite(o['all'][j]); B[2,j]+=(e*np.nan_to_num(o['all'][j]))[h].sum(); W[2,j]+=e[h].sum()
        pl+=o['place'][m].sum(0); rec+=o['rec21'][m].sum()
        if o['two'] is not None: two+=o['two'][0][:,m].sum(1)
    if not n: return
    f=B/np.maximum(W,1e-9); c=[f[i,0]*(f[i,0]/max(f[i,1],1e-9))**2.1 for i in range(3)]; miss=1-f[1,4]; fm=lambda v:' '.join(f'{x:.3f}' for x in v)
    print(f'{name}: syncmers {n}, expected {E:.0f}, SYNG {N/E:.3f} | with own k-mers {n0} ({100*Es/E:.1f}% of the expected) | whole read set 21 31 41 51 63: {fm(f[0])}, at 0 {c[0]:.3f} | recruited {fm(f[1])}, at 0 {c[1]:.3f} | OF THE MISSING: in no read at most {100*(1-c[0])/miss:.1f}%, not recruited {100*(c[0]-c[1])/miss:.1f}%, recruited with differences {100*(c[1]-f[1,4])/miss:.1f}%, exact in the read set but not recruited {100*(f[0,4]-f[1,4])/miss:.1f}% | all copies of the assembly {fm(f[2])}, at 0 {c[2]:.3f} | own 21-mers in the whole read set {pl.sum():.0f}: region {100*pl[0]/max(1,pl.sum()):.1f}%, 20 kb {100*pl[1]/max(1,pl.sum()):.1f}%, elsewhere on the chromosomes {100*pl[2]/max(1,pl.sum()):.1f}%, other sequence {100*pl[3]/max(1,pl.sum()):.1f}%, unmapped {100*pl[4]/max(1,pl.sum()):.1f}%, recruited {100*rec/max(1,pl.sum()):.1f}%, of those not recruited elsewhere on the chromosomes {100*pl[2]/max(1,pl.sum()-rec):.1f}%'+(f' | copies of own 21-mers in the two assemblies of one person {two[0]:.0f} and {two[1]:.0f}' if two[0] else ''))
for t in P4:
    for g in('reads missing','right'):
        V=[o for o in R if o['t']==t and o['g']==g]
        if not V: continue
        ld=lambda o:o['low']&o['dec']; line(f'{t} {g} | low and deciding',[(o,ld(o)) for o in V]); line(f'{t} {g} | low and deciding, tandem repeats',[(o,ld(o)&o['tr']) for o in V if 'tr' in o]); line(f'{t} {g} | low and deciding, elsewhere',[(o,ld(o)&~o['tr']) for o in V if 'tr' in o])
        line(f'{t} {g} | low',[(o,o['low']) for o in V]); line(f'{t} {g} | 60 other syncmers',[(o,~o['low']) for o in V])
        for r,n in NAME.items():
            if any(o['r']==r for o in V): line(f'{t} {g} | low and deciding, only {n}',[(o,ld(o)) for o in V if o['r']==r]); line(f'{t} {g} | low and deciding, without {n}',[(o,ld(o)) for o in V if o['r']!=r])
        # low and deciding syncmers with under half of the expected placed reads (clipped ends count as placed, as the first reader does, and without them)
        for how,row,nr in(('with the clipped ends',6,'PU'),('without the clipped ends',2,'P')):
            Z=[]; pf=ex=ff=0.; n=0
            for o in V:
                a=AL.get((t,o['s'],o['r']))
                if a is None or not len(a['ids']): continue
                ix={int(i):j for j,i in enumerate(a['ids'])}; j=np.array([ix.get(int(i),-1) for i in o['ids']]); L=a['low']; ok=(j>=0)&ld(o); k=L[0][j]; p=L[row][j]; m=ok&(p<.5*k*a[nr]); Z.append((o,m)); ex+=o['e']*k[m].sum(); pf+=(p[m]*o['e']/max(a[nr],1e-9)).sum(); ff+=(L[4][j][m]*o['e']/max(a['PF'],1e-9)).sum(); n+=int(m.sum())
            if n: print(f'{t} {g} | low and deciding with under half of the expected reads placed {how}: {n} syncmers, placed {pf/ex:.3f}, spanning fragments {ff/ex:.3f} of the expected'); line('   the same syncmers',Z)
for t in('cmrg-new','sv-new'):
    for g in('reads missing','right'):
        V=[o for o in R if o['t']==t and o['g']==g]
        if not V: continue
        M_=M0=n=n0=ce=c0=0.; top=one=0
        for o in V:
            m=o['low']&o['dec']; e=o['e']*o['k']; z=m&(o['A63']==0); d=e-o['N']; M_+=d[m].sum(); M0+=d[z].sum(); n+=m.sum(); n0+=z.sum(); one+=m.any(); top+=m.any() and d[z].sum()>.5*d[m].sum(); q=~o['low']; ce+=e[q].sum(); c0+=e[q&(o['A63']==0)].sum()
        print(f'{t} {g}: sample-regions {len(V)}, with low and deciding syncmers {one}, syncmers {n:.0f}, missing {M_:.0f} | the 63 bases are nowhere in the person\'s own whole assembly: {n0:.0f} syncmers, {100*M0/max(M_,1):.1f}% of the missing reads, more than half of them in {top} sample-regions | the own two sequences lack them {100*sum((o["e"]*o["k"]-o["N"])[o["low"]&o["dec"]&(o["c63"]==0)].sum() for o in V)/max(M_,1):.1f}% | control, other syncmers {100*c0/max(ce,1):.1f}%'); line(f'{t} {g} | low and deciding that the person has',[(o,o['low']&o['dec']&(o['c63']>0)) for o in V])
v=np.concatenate([(o['R63']-o['N'])[~np.isnan(o['R63'])&(o['R63']>=0)] for o in R]); print(f'check, 63 bases counted by us in the recruited reads against the count of SYNG: the same at {100*(v==0).mean():.2f}% of {len(v)} syncmers')
