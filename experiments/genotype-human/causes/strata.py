# haplotypes with QV > 33 by region class (features of regfeat.py), every tool. strata.py TEST FEATURES
import csv,collections,glob,sys
exec(open('where.py').read().split("t=sys.argv[1]")[0])
t,ff=sys.argv[1:3]; F={r['region']:r for r in csv.DictReader(open(ff),delimiter='\t') if r['length']!='NA'}
S=collections.defaultdict(lambda:collections.defaultdict(int)); N=collections.Counter(); done=set()
for g in T[t]:
    for f in sorted(glob.glob(g)):
        for r in csv.DictReader(open(f),delimiter='\t'):
            n=nm(r['method']); k=(n,r['sample'],r['region'])
            if not n or k in done or r['sample'] in rel.get(t,()) or r['true_1'] in('','NA') or r['true_2'] in('','NA'): continue
            done.add(k); S[n][r['region']]+=sum(r['QV_'+i] not in('','NA') and float(r['QV_'+i])>33 for i in '12') if r['status']=='ok' else 0
            if n=='COSIGT': N[r['region']]+=2
M=['COSIGT','Locityper','FastGA','wfmash','SYNG']; print('##',t,'regions',len(N),'without features',sum(r not in F for r in N))
def show(name,cl):
    G=collections.defaultdict(list)
    for r in N:
        if r in F: G[cl(F[r])].append(r)
    for c in sorted(G):
        n=sum(N[r] for r in G[c]); v={m:sum(S[m][r] for r in G[c]) for m in M}
        print(f"{name} {c}: regions {len(G[c])}, haplotypes {n}, "+', '.join(f"{m} {100*v[m]/n:.1f}%" for m in M)+f" | behind Locityper: FastGA {v['Locityper']-v['FastGA']} wfmash {v['Locityper']-v['wfmash']} SYNG {v['Locityper']-v['SYNG']} COSIGT {v['Locityper']-v['COSIGT']}")
b=lambda f,q:lambda x:next((f'{i}: <{e}' for i,e in enumerate(q) if float(x[f])<e),f'{len(q)}: >={q[-1]}')
show('repeated 31-mers',b('repeated31',[.001,.01,.05])); show('GC max in 500 bp',b('gc_max500',[.6,.7,.8])); show('length sd in panel (bp)',b('len_sd',[10,50,200])); show('region length',b('length',[12000,20000,50000]))
show('repeats and GC',lambda x:('repeat>=1%' if float(x['repeated31'])>=.01 else 'repeat<1%')+(' GC>=70%' if float(x['gc_max500'])>=.7 else ' GC<70%'))
