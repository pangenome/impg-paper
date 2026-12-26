# why FastGA (sv-hprc) and wfmash (sv-hgsvc) choose wrong pairs in the USP14 region: features of the called pair against the true pair on the own graph
import csv,collections,pickle,sys,glob,gzip,math,statistics as st
sys.argv=['x','classify']; src=open('maskall.py').read(); exec(src.split("if __name__=='__main__':")[0]); exec(open('where.py').read().split("t=sys.argv[1]")[0])
r='chr18_68526_280967'
for p,al,n0 in(('sv-hprc','impgd','FastGA'),('sv-hgsvc','impgw','wfmash'),('sv-hprc','impgw','wfmash'),('sv-hgsvc','impgd','FastGA')):
    V,keep,wt=pickle.load(open(f'{W}/{p}.{al}/{r}.pkl','rb')); by=collections.defaultdict(list); H=len(V); car=collections.Counter(k for c in V.values() for k in c)
    for k in V:
        try: c,x,y=split(k); by[c].append((k,x,y))
        except ValueError: pass
    seg={l.split('\t')[1]:len(l.split('\t')[2].strip()) for l in open(f'{G[p]}/{al}/{r}/g.gfa') if l[0]=='S'}; nodes={k for k in car if isinstance(k,str)}
    print('##',p,n0,'nodes',len(nodes),'kept',len(nodes&keep),'with weight',len(nodes&wt),'bp kept',sum(seg[k] for k in nodes&keep),'bp with weight',sum(seg[k] for k in nodes&wt),'of',sum(seg[k] for k in nodes))
    seen=set(); D=[]
    for g in T[p]:
        for f in sorted(glob.glob(g)):
            for x in csv.DictReader(open(f),delimiter='\t'):
                if x['region']!=r or nm(x['method'])!=n0 or x['sample'] in seen or x['status']!='ok': continue
                seen.add(x['sample']); q=[find(V,m,by) for m in(x['pred_1'],x['pred_2'],x['true_1'],x['true_2'])]
                if None in q: continue
                a=V[q[0]]+V[q[1]]; b=V[q[2]]+V[q[3]]; d={k:a[k]-b[k] for k in a.keys()|b.keys() if a[k]!=b[k]}
                pk=glob.glob(f'{P[p,al]}/{r}/{x["sample"]}.pack.tsv*')[0]; cov={l.split('\t')[0]:float(l.split('\t')[2])/seg[l.split('\t')[0]] for l in (gzip.open(pk,'rt') if pk.endswith('.gz') else open(pk)) if l[0]!='#'}
                vis=[k for k in d if k in wt and isinstance(k,str)]; e=st.median([cov.get(k,0)/b[k] for k in nodes&keep if b[k]] or [0])
                D.append((min(float(x['QV_1']),float(x['QV_2'])),len(vis),sum(seg[k] for k in vis),sum(seg[k] for k in d if isinstance(k,str) and k not in keep),e,sum(cov.get(k,0) for k in vis if d[k]>0),sum(e*b[k] for k in vis if d[k]>0),sum(cov.get(k,0) for k in vis if d[k]<0),sum(e*b[k] for k in vis if d[k]<0)))
    B=[x for x in D if x[0]<=33]; m=lambda i:round(st.median(x[i] for x in B),1) if B else None
    print(' people',len(D),'wrong',len(B),'median: differing kept nodes',m(1),'bp',m(2),'differing masked bp',m(3),'depth',m(4),'| called-side nodes: seen',m(5),'expected if the true pair is right',m(6),'| true-side nodes: seen',m(7),'expected',m(8))
