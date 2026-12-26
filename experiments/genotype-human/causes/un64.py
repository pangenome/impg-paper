# SYNG before and after the label correction on the 64 HGSVC people. un64.py cmrg-hgsvc|sv-hgsvc
import csv,collections,sys
t=sys.argv[1]; R='..'
def load(p,ms):
    d={}
    for r in csv.DictReader(open(p),delimiter='\t'):
        if r['method'] in ms and r['true_1'] not in ('','NA') and r['true_2'] not in ('','NA'): d[r['sample'],r['region']]=r
    return d
P={'cmrg-hgsvc':(f'{R}/cmrg-hgsvc.syng.score.tsv',{'syng.x'}),'sv-hgsvc':(f'{R}/sv.complete.score.tsv',{'syng.sv','syng.x'})}[t]
O=load(*P); N=load(f'un64/{t}.syng.score.tsv',{'syng.x'}); n=collections.Counter
T={'before':O,'after':N}
if t=='cmrg-hgsvc': T['Locityper']=load(f'{R}/cmrg-hgsvc.loc.1.8.2--hd612981_0.score.tsv',{'loc.1.8.2--hd612981_0'}); T['FastGA']=load(f'{R}/cmrg-hgsvc.fastga.score.tsv',{'graph.x.fastga'}); T['COSIGT']=load(f'{R}/cmrg-hgsvc.cosigt.score.tsv',{'cosigt.fair'})
def hq(r):
    try: return sum(float(r[q])>33 for q in ('QV_1','QV_2')) if r['status']=='ok' else 0
    except (TypeError,ValueError): return 0
print(t,{m:len(v) for m,v in T.items()},'same keys',O.keys()==N.keys()); K=sorted(N)
W={r['region']:r for r in csv.DictReader(open('why.tsv'),delimiter='\t')} if t=='cmrg-hgsvc' else {}
cl=lambda r:'U label twice' if W and int(W[r]['U_keys']) else 'others'
g=collections.defaultdict(collections.Counter); reg=collections.defaultdict(set)
for k in K:
    for c in {cl(k[1]),'all'}:
        g[c]['n']+=2; reg[c].add(k[1])
        for m,v in T.items(): g[c][m]+=hq(v.get(k))
for c,v in g.items(): print(c,'regions',len(reg[c]),'haplotypes',v['n'],*[f'{m} {v[m]} ({100*v[m]/v["n"]:.2f}%)' for m in T])
d=collections.Counter(); up=dn=ch=0
for k in K:
    x=hq(N[k])-hq(O.get(k)); d[k[1]]+=x; up+=max(x,0); dn+=max(-x,0); ch+=(N[k]['pred_1'],N[k]['pred_2'])!=(O[k]['pred_1'],O[k]['pred_2']) if k in O else 0
print('up',up,'down',dn,'sample-regions with another call',ch,'| regions up',sum(x>0 for x in d.values()),'down',sum(x<0 for x in d.values()),'equal',sum(x==0 for x in d.values()))
G={k[1]:N[k]['gene'] for k in K}; f=lambda T,q:sum(hq(T.get(k)) for k in K if k[1]==q); s=sorted(d.items(),key=lambda x:x[1])
print('gains',[(G[q],f(O,q),f(N,q),2*sum(k[1]==q for k in K)) for q,x in s[::-1][:12] if x>0]); print('losses',[(G[q],q,f(O,q),f(N,q),2*sum(k[1]==q for k in K)) for q,x in s[:12] if x<0])
# true copies labelled U: called right before and after
u=collections.Counter()
for k in K:
    if k not in O: print('no call before',k); continue
    for i in '12':
        if '#U#' in N[k]['true_'+i]:
            u['true U']+=1
            for m,v in (('before',O),('after',N)): u[m]+=v[k]['status']=='ok' and v[k]['QV_'+i] not in ('NA','') and float(v[k]['QV_'+i])>33
print('true copies labelled U',dict(u))
