# Own tables of every sample-region: class of the wrong calls, expected reads, low and deciding syncmers of the true pair. chk_base.py JOBS [TEST,...] [PERSON,...]   output: base/TEST/PERSON.pkl, base.txt
from chk_common import *; from concurrent.futures import ProcessPoolExecutor
def job(a):
    t,c,rs=a; p=T[t][0]; J=CALLS[t]; need={r for r in rs}; W=panel_walks(p,c,need); SF=seqfiles(p); out=[]
    byp=collections.defaultdict(set); [byp[s].add(r) for (r,s) in J if r in need and (PP is None or s in PP) and (r in KEEP[t] or J[r,s]['bad'])]
    FA={}; seq={}; bad63=0; n63=0
    car={r:collections.Counter(x for w in ws for x in set(np.abs(w[3]).tolist())) for r,ws in W.items()}
    for s in sorted(byp):
        cn=counts(t,c,s,byp[s])
        for r in sorted(byp[s]):
            j=J[r,s]; o=dict(t=t,r=r,s=s,bad=j['bad'],qv=j['qv'],called=j['called'],ref=j['ref'],own=j['own']); out.append(o)
            if r not in cn: o['status']='no dump'; continue
            N,E,X=cn[r]; ws=W[r]; H=len(ws); qi=[walk_of(ws,n) for n in j['ref']]; ci=[walk_of(ws,n) for n in j['called']]
            if None in qi: o['status']='no candidate'; continue
            K=collections.Counter(np.abs(np.concatenate([ws[i][3] for i in qi])).tolist()); C=None if None in ci else collections.Counter(np.abs(np.concatenate([ws[i][3] for i in ci])).tolist())
            if C is not None:   # class, as in the README: reads on the copies that only one of the two pairs has, over the expected ones, syncmers with a weight
                wt=[n for n in set(K)|set(C) if n not in X and car[r][n]<H]; v=[N.get(n,0)/K[n] for n in wt if K[n]]; dn=float(np.median(v)) if v else 0.
                a=sum(N.get(n,0)-C[n]*dn for n in wt if K[n]>C[n]); b=sum((K[n]-C[n])*dn for n in wt if K[n]>C[n]); a2=sum(N.get(n,0)-K[n]*dn for n in wt if C[n]>K[n]); b2=sum((C[n]-K[n])*dn for n in wt if C[n]>K[n])
                diff={n for n in set(K)|set(C) if K[n]!=C[n]}; o['missing']=b>0 and a/b<.5; o['extra']=b2>0 and a2/b2>=.5; o['differ']=len(diff); o['differ_seen']=sum(n not in X for n in diff)
                # reads on what only one pair has more often, summed as they are (exact 63 bases)
                o['vote']=(sum(N.get(n,0) for n in wt if K[n]>C[n]),sum(N.get(n,0) for n in wt if C[n]>K[n]),sum(N.get(n,0)*(K[n]-C[n])/max(K[n],C[n]) for n in wt if K[n]!=C[n]))
            if r not in KEEP[t]: o['status']='class only'; continue
            if r not in FA: FA[r]=fasta(SF[r])
            S=[FA[r].get(n.split('(')[0]) for n in j['ref']]
            if None in S: o['status']='no sequence'; continue
            occ=[]   # copies inside of the two sequences: syncmer, haplotype, offset
            tot=collections.Counter()
            for h,(i,n) in enumerate(zip(qi,j['ref'])):
                _,a0,b0=iv(n); assert len(S[h])==b0-a0; ids=np.abs(ws[i][3]); po=ws[i][4]; g=(po>=a0)&(po+63<=b0); occ+=[(x,h,y) for x,y in zip(ids[g].tolist(),(po[g]-a0).tolist())]; tot.update(ids[g].tolist())
            use=[n for n in K if n not in X and tot[n]==K[n]]
            if not use: o['status']='no syncmer outside of the mask'; continue
            k=np.array([K[n] for n in use]); x=np.array([N.get(n,0) for n in use]); e=float(np.median(x/k))
            if e==0: o['status']='no reads'; continue
            ix={n:i for i,n in enumerate(use)}; oc=np.array([(ix[n],h,y) for n,h,y in occ if n in ix],np.int64); first={}; sq=[None]*len(use)
            for i,h,y in oc.tolist():
                q=S[h][y:y+63]; q=min(q,rc(q)); n63+=1
                if sq[i] is None: sq[i]=q
                elif sq[i]!=q: bad63+=1
            o.update(status='ok',e=e,ids=np.array(use),k=k,N=x,P=np.array([C[n] for n in use]) if C is not None else None,occ=oc,sq=sq,w0=np.array([car[r][n]==H for n in use]),len=tuple(map(len,S)))
    return t,out,n63,bad63
if __name__=='__main__':
    ts=sys.argv[2].split(',') if len(sys.argv)>2 and sys.argv[2]!='all' else P6; PP=set(sys.argv[3].split(',')) if len(sys.argv)>3 else None
    CALLS={t:calls(t) for t in ts}; KEEP={}
    for t in ts:   # regions with a wrong call of the class, from the table of the project (checked below against our own class)
        J=CALLS[t]; KEEP[t]=set()
        for l in open(f'{W0}/mx.SYNG.{t}.tsv'):
            x=l.rstrip('\n').split('\t')
            if x[3]=='visible' and float(x[5])>0 and float(x[4])/float(x[5])<.5 and (x[0],x[1]) in J: KEEP[t].add(x[0])
        say(t,'sample-regions with a call',len(J),'people',len({s for _,s in J}),'wrong',sum(v['bad'] for v in J.values()),'regions of the class',len(KEEP[t]))
    A=collections.defaultdict(set); [A[t,r.split('_')[0]].add(r) for t in ts for (r,s),v in CALLS[t].items() if r in KEEP[t] or v['bad']]
    A=[(t,c,sorted(v)[i:i+4]) for (t,c),v in A.items() for i in range(0,len(v),4)]; A.sort(key=lambda a:-sum(int(r.split('_')[2])-int(r.split('_')[1]) for r in a[2])); R=collections.defaultdict(list); n=b=0
    with ProcessPoolExecutor(int(sys.argv[1])) as x:
        for t,o,n1,b1 in x.map(job,A):
            n+=n1; b+=b1
            for y in o: R[t,y['s']].append(y)
    for (t,s),v in R.items(): os.makedirs(f'{O}/base/{t}',exist_ok=True); pickle.dump({y['r']:y for y in v},open(f'{O}/base/{t}/{s}.pkl','wb'))
    say('copies of syncmers read from the sequences',n,'of these with another sequence than the first copy',b)
    for t in ts:
        v=[y for (t2,s),z in R.items() if t2==t for y in z]; w=[y for y in v if y['bad']]; cl=[y for y in w if y.get('missing')]; mxr={}
        for l in open(f'{W0}/mx.SYNG.{t}.tsv'):
            x=l.rstrip('\n').split('\t'); mxr[x[0],x[1]]=x[3]=='visible' and float(x[5])>0 and float(x[4])/float(x[5])<.5
        same=sum(mxr.get((y['r'],y['s']),False)==bool(y.get('missing')) for y in w); ok=[y for y in cl if y['status']=='ok']; L=lambda y:(y['N']/y['k']<.5*y['e']); D_=lambda y:L(y)&(y['P']<y['k'])
        print(t,'wrong',len(w),'reads missing by our count',len(cl),'same class as the table in',same,'| of the class with tables',len(ok),'low',sum(int(L(y).sum()) for y in ok),'low and deciding',sum(int(D_(y).sum()) for y in ok),'missing on these',round(sum(float((y['e']*y['k']-y['N'])[D_(y)].sum()) for y in ok)),'| low syncmers per sample-region, class and right calls of the same regions',*(f'{np.mean([L(y).sum() for y in z]):.1f}' for z in(ok,[y for y in v if not y['bad'] and y['status']=='ok'])),'| status',dict(collections.Counter(y['status'] for y in v)))
    say('end'); open(O+'/base.done','w').write('0\n')
