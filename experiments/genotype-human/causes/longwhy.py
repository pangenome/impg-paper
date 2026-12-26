# the pair with the very long sequence against the true pair: how much of the read signal each explains, and the bases and reads of the extra part
import csv,collections,pickle,glob,gzip,math,statistics as st,re
src=open('maskall.py').read(); exec(src.split("if __name__=='__main__':")[0]); exec(open('where.py').read().split("t=sys.argv[1]")[0]); p='cmrg-hgsvc'
for al,n0,r in(('impgd','FastGA','chr16_76429_86429'),('impgw','wfmash','chr16_76429_86429'),('impgd','FastGA','chr16_152245_166764'),('impgw','wfmash','chr16_152245_166764'),('impgw','wfmash','chr1_161649046_161681047'),('impgd','FastGA','chr1_161649046_161681047')):
    V,keep,wt=pickle.load(open(f'{W}/{p}.{al}/{r}.pkl','rb')); by=collections.defaultdict(list); H=len(V); node=lambda k:isinstance(k,str)
    for k in V: c,x,y=split(k); by[c].append((k,x,y))
    ln={l.split('\t')[1]:len(l.split('\t')[2].strip()) for l in open(f'{G[p]}/{al}/{r}/g.gfa') if l[0]=='S'}; car=collections.Counter(k for c in V.values() for k in c); w={k:math.log(H/car[k]) for k in wt if node(k)}
    size={k:sum(ln[n]*c for n,c in v.items() if node(n)) for k,v in V.items()}; med=st.median(size.values()); lo=max(size,key=size.get); D=[]; seen=set()
    for g in T[p]:
        for f in sorted(glob.glob(g)):
            for x in csv.DictReader(open(f),delimiter='\t'):
                if x['region']!=r or nm(x['method'])!=n0 or x['sample'] in seen or x['status']!='ok': continue
                seen.add(x['sample']); q=[find(V,m,by) for m in(x['pred_1'],x['pred_2'],x['true_1'],x['true_2'])]
                if None in q or lo not in q[:2] or lo in q[2:]: continue
                pk=glob.glob(f'{P[p,al]}/{r}/{x["sample"]}.pack.tsv*')[0]; cov={l.split('\t')[0]:float(l.split('\t')[2])/ln[l.split('\t')[0]] for l in (gzip.open(pk,'rt') if pk.endswith('.gz') else open(pk)) if l[0]!='#'}
                a=V[q[0]]+V[q[1]]; b=V[q[2]]+V[q[3]]; sn=sum(w[k]*cov.get(k,0)**2 for k in w); co=lambda z:sum(w[k]*cov.get(k,0)*z[k] for k in w)/math.sqrt(max(1e-9,sn*sum(w[k]*z[k]**2 for k in w)))
                un=lambda z:sum(w[k]*cov.get(k,0)**2 for k in w if not z[k])/max(1e-9,sn); oth=q[1] if q[0]==lo else q[0]; ex=[k for k in w if V[lo][k] and car[k]<=3]
                D.append((co(a),co(b),un(a),un(b),sum(w[k]*cov.get(k,0)**2 for k in ex)/max(1e-9,sn),sum(ln[k] for k in ex),st.median([cov.get(k,0) for k in ex] or [0]),sum(cov.get(k,0)>0 for k in ex)/max(1,len(ex)),st.median([cov.get(k,0)/b[k] for k in keep if node(k) and b[k]] or [0]),st.median([cov.get(k,0)/b[k] for k in car if node(k) and b[k] and ln[k]>=30] or [0])))
    m=lambda i:round(st.median(x[i] for x in D),3) if D else None
    print(r,n0,'longest',size[lo],'median',med,'people who get it wrongly',len(D),'| cosine called',m(0),'true',m(1),'| share of signal on nodes absent from the called pair',m(2),'from the true pair',m(3),'| nodes nearly only in the long sequence: share of signal',m(4),'bp',m(5),'depth',m(6),'with reads',m(7),'| depth per copy on the true pair, kept nodes',m(8),'all nodes >= 30 bp',m(9),'| kept bp per median path',st.median(sum(ln[n]*c for n,c in v.items() if node(n) and n in keep) for v in V.values()))
