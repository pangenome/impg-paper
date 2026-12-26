# USP14 region: which nodes push the wrong pair: position, reads per copy, sequence
import csv,collections,pickle,sys,glob,gzip,math,statistics as st
src=open('maskall.py').read(); exec(src.split("if __name__=='__main__':")[0]); exec(open('where.py').read().split("t=sys.argv[1]")[0])
r='chr18_68526_280967'
for p,al,n0 in(('sv-hprc','impgd','FastGA'),('sv-hgsvc','impgw','wfmash')):
    V,keep,wt=pickle.load(open(f'{W}/{p}.{al}/{r}.pkl','rb')); by=collections.defaultdict(list); H=len(V); car=collections.Counter(k for c in V.values() for k in c)
    for k in V:
        try: c,x,y=split(k); by[c].append((k,x,y))
        except ValueError: pass
    seq={}; ps={}
    for l in open(f'{G[p]}/{al}/{r}/g.gfa'):
        if l[0]=='S': f=l.rstrip('\n').split('\t'); seq[f[1]]=f[2]
        elif l[0]=='P': f=l.split('\t'); ps[f[1]]=f[2].split(',')
    w={k:math.log(H/car[k]) for k in wt}; seen=set(); push=collections.Counter(); cnt=collections.Counter(); C=collections.defaultdict(list); nb=0; one=None
    for g in T[p]:
        for f in sorted(glob.glob(g)):
            for x in csv.DictReader(open(f),delimiter='\t'):
                if x['region']!=r or nm(x['method'])!=n0 or x['sample'] in seen or x['status']!='ok': continue
                seen.add(x['sample']); q=[find(V,m,by) for m in(x['pred_1'],x['pred_2'],x['true_1'],x['true_2'])]
                if None in q or min(float(x['QV_1']),float(x['QV_2']))>33: continue
                a=V[q[0]]+V[q[1]]; b=V[q[2]]+V[q[3]]; nb+=1; pk=glob.glob(f'{P[p,al]}/{r}/{x["sample"]}.pack.tsv*')[0]; cov={l.split('\t')[0]:float(l.split('\t')[2])/len(seq[l.split('\t')[0]]) for l in (gzip.open(pk,'rt') if pk.endswith('.gz') else open(pk)) if l[0]!='#'}
                e=st.median([cov.get(k,0)/b[k] for k in keep if isinstance(k,str) and b[k] and len(seq[k])>=30])
                tot=sum(w[k]*cov.get(k,0)**2 for k in wt if isinstance(k,str)); one=one or q[0]
                for k in wt:
                    if isinstance(k,str) and a[k]>b[k]: push[k]+=w[k]*cov.get(k,0)**2/tot; C[k].append((cov.get(k,0)/e,a[k],b[k]))
    pos={}; z=0
    for s in ps[one]: pos.setdefault(s[:-1],z); z+=len(seq[s[:-1]])
    print('##',p,n0,'wrong people',nb,'share of the squared weighted reads on called-side nodes, mean',round(sum(push.values())/nb,3)); acc=0
    for k,v in push.most_common(12): acc+=v; print(f'  node {k} offset {pos.get(k,"other")} length {len(seq[k])} share {v/nb:.3f} cum {acc/nb:.3f} reads per copy depth x{st.median(c[0] for c in C[k]):.1f} copies called {st.median(c[1] for c in C[k])} true {st.median(c[2] for c in C[k])} on {car[k]} of {H} paths {seq[k][:40]}')
