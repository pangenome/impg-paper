# Why are the graphs of FastGA (impgd) and wfmash (impgw) right where SYNG is wrong, although they get as few exact reads there? The same two pairs (true pair and pair called by SYNG) compared on what tells them apart in the two inputs: the syncmers (whyreads_place.py) and the nodes of the graph (COSIGT mask, counts stored by the benchmark)
# of which the true pair has more copies. Expected reads = copies x reads per copy of the true pair (median, nodes of 30 bases or more weighted by length). Every node or syncmer counts once, as in the cosine. Sample-regions: all of the class "reads missing". whyreads_decide.py TEST JOBS [impgd|impgw]   output: decide.TEST.pkl or decide.TEST.impgw.pkl, and the table on the screen
from whyreads_common import *; from concurrent.futures import ProcessPoolExecutor
PW={'cmrg-hgsvc':M+'/genotype-human-cross/cmrg-hgsvc/out/tux08/run/impgw','cmrg-hprc':M+'/genotype-human-full38/tux08/run/impgw','sv-hprc':M+'/genotype-human-cross/sv-hprc/out/tux07/run/impgw','sv-hgsvc':M+'/genotype-human-sv/out/tux08/run/impgw'}   # as maskall.py
def one(a):
    t,r,al,rows=a; V,keep,wt=pickle.load(open(f'{W0}/mask/{t}.{al}/{r}.pkl','rb')); nm=[]; F=[]; o=[]; ln={}
    for k,c in V.items():
        try: nm.append(split(k)); F.append({x:v for x,v in c.items() if isinstance(x,str)})
        except ValueError: pass
    for l in open(f'{GD[t]}/graphs/{al}/{r}/g.gfa'):
        if l[0]=='S': f=l.split('\t',3); ln[f[1]]=len(f[2].strip())
    def ov(n): c0,a0,b0=split(n); y=[(min(b0,e)-max(a0,b),i) for i,(m0,b,e) in enumerate(nm) if m0==c0]; return max(y)[1] if y and max(y)[0]>0 else None
    for s,(pr,tr,own,bad,cls) in rows:
        q=[ov(n) for n in(*pr,*tr)]; pk=glob.glob(f'{dict(impgd=PK,impgw=PW)[al][t]}/{r}/{s}.pack.tsv*')
        if None in q or not pk: o.append((r,s,None)); continue
        kc,kt=[collections.Counter() for _ in range(2)]; [k.update(F[i]) for k,ix in((kc,q[:2]),(kt,q[2:])) for i in ix]; C={}
        for l in (gzip.open(pk[0],'rt') if pk[0].endswith('.gz') else open(pk[0])):
            if l[0]!='#': f=l.split('\t'); C[f[0]]=float(f[2])/ln[f[0]]
        y=np.array([(C.get(n,0)/v,ln[n]*v) for n,v in kt.items() if n in keep and ln[n]>=30]).reshape(-1,2)
        if not len(y): o.append((r,s,None)); continue
        i=np.argsort(y[:,0]); e=y[i,0][np.searchsorted(np.cumsum(y[i,1]),y[:,1].sum()/2)]; d=[(C.get(n,0),e*v,ln[n]) for n,v in kt.items() if n in keep and v>kc[n]]; h=[(C.get(n,0),e*v,ln[n]) for n,v in kt.items() if n in keep]; D=np.array(d,float).reshape(-1,3); A=np.array(h,float).reshape(-1,3)
        o.append((r,s,(len(D),D[:,0].sum(),D[:,1].sum(),int((D[:,0]<.5*D[:,1]).sum()),D[:,2].sum(),(D[:,0]*D[:,2]).sum(),(D[:,1]*D[:,2]).sum(),len(A),int((A[:,0]<.5*A[:,1]).sum()),float(A[:,2].sum()))))
    return o
def syn(p):   # the same for the syncmers
    o={}
    for r,v in pickle.load(open(p,'rb')).items():
        if v[0]!='ok' or not v[2].startswith('missing'): continue
        T=v[4]; k,N,low=T[I['k']],T[I['N']],T[0]>0; d=(v[6]<k)&(v[6].min()>=0); o[r,os.path.basename(p)[:-4]]=(int(d.sum()),N[d].sum(),(v[3]*k[d]).sum(),int((d&low).sum()),len(k),int(low.sum()))
    return o
if __name__=='__main__':
    t=sys.argv[1]; al=sys.argv[3] if len(sys.argv)>3 else 'impgd'; nm={'impgd':'FastGA','impgw':'wfmash'}[al]; J=sets(t); B=collections.defaultdict(list); [B[r].append((s,v)) for (r,s),v in sorted(J.items()) if v[4].startswith('missing')]; R=[]; Y={}
    with ProcessPoolExecutor(int(sys.argv[2])) as x:
        for o in x.map(syn,sorted(glob.glob(f'{W}/place/{t}/*.pkl'))): Y.update(o)
        for o in x.map(one,[(t,r,al,v) for r,v in B.items()]): R+=o
    Q=pickle.load(open(W+'/others.pkl','rb')); pickle.dump((R,Y),open(f'{W}/decide.{t}'+('' if al=='impgd' else '.'+al)+'.pkl','wb')); ok=[(r,s,v,Y[r,s],Q[t,nm,s,r]==2) for r,s,v in R if v is not None and (r,s) in Y]; log(t,nm,'sample-regions',len(R),'with both inputs',len(ok))
    for nme,z in(('all',ok),(nm+' right',[x for x in ok if x[4]]),(nm+' wrong',[x for x in ok if not x[4]])):
        if not z: continue
        g=np.array([x[2] for x in z],float); y=np.array([x[3] for x in z],float); s=g.sum(0); u=y.sum(0); hg=np.where(g[:,2]>0,g[:,1]/np.maximum(g[:,2],1e-9),np.nan); hy=np.where(y[:,2]>0,y[:,1]/np.maximum(y[:,2],1e-9),np.nan)
        print(f'{t} | {nme}: {len(z)} sample-regions | syncmers of the true pair {u[4]:.0f}, low {100*u[5]/u[4]:.1f}%, that tell the two pairs apart {u[0]:.0f}, of these low {100*u[3]/max(u[0],1):.1f}%, reads over the expected {u[1]/max(u[2],1e-9):.2f}, sample-regions under half {int((hy<.5).sum())}, none that tells apart {int(np.isnan(hy).sum())} | nodes of the true pair after the mask {s[7]:.0f}, under half {100*s[8]/s[7]:.1f}%, that tell the two pairs apart {s[0]:.0f}, of these under half {100*s[3]/max(s[0],1):.1f}%, reads over the expected {s[1]/max(s[2],1e-9):.2f} (weighted by length {s[5]/max(s[6],1e-9):.2f}), sample-regions under half {int((hg<.5).sum())}, none that tells apart {int(np.isnan(hg).sum())}')
