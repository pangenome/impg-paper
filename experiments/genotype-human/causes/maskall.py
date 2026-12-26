# FastGA and wfmash on their own graphs, every test: can the features that impg genotype cos uses tell the called pair from the true pair?
# same = same nodes, edges and copies; masked = differs only in masked nodes; weight0 = the rest of the difference is only in nodes and edges carried by every path (sqrt-idf weight 0); visible = differs in features with a weight
# maskall.py prep PANEL ALIGNER | maskall.py classify
import sys,os,csv,glob,gzip,subprocess,pickle,collections,math,re
from concurrent.futures import ProcessPoolExecutor
M='/moosefs/guarracino/impg-paper'; I='/mnt/nvme3n1/guarracino/impg-paper/yeast235/impg-9d150ec/target/release/impg'; W='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new/mask'
G={'cmrg-hgsvc':M+'/genotype-human-new/cmrg-new/graphs','cmrg-hprc':M+'/genotype-human-new/cmrg-hprc/graphs','sv-hprc':M+'/genotype-human-new/sv-new/graphs','sv-hgsvc':M+'/genotype-human-sv/graphs'}
P={('cmrg-hgsvc','impgd'):M+'/genotype-human-cross/cmrg-hgsvc/out/tux09/run/impgd',('cmrg-hgsvc','impgw'):M+'/genotype-human-cross/cmrg-hgsvc/out/tux08/run/impgw',('cmrg-hprc','impgd'):M+'/genotype-human-full38/tux09/run/impgd',('cmrg-hprc','impgw'):M+'/genotype-human-full38/tux08/run/impgw',
   ('sv-hprc','impgd'):M+'/genotype-human-cross/sv-hprc/out/tux07/run/impgd',('sv-hprc','impgw'):M+'/genotype-human-cross/sv-hprc/out/tux07/run/impgw',('sv-hgsvc','impgd'):M+'/genotype-human-sv/out/tux09/run/impgd',('sv-hgsvc','impgw'):M+'/genotype-human-sv/out/tux08/run/impgw'}
def prep(a):
    p,al,r=a; o=f'{W}/{p}.{al}/{r}.pkl'
    if os.path.exists(o): return r,'done before'
    t=f'{o}.tmp'; packs=sorted(glob.glob(f'{P[p,al]}/{r}/*.pack.tsv*'))
    if not packs: return r,'no pack'
    open(t+'.pack','wb').write(gzip.open(packs[0]).read() if packs[0].endswith('.gz') else open(packs[0],'rb').read())
    x=subprocess.run([I,'genotype','cos','--graph',f'{G[p]}/{al}/{r}/g.gfa','-p',t+'.pack','--ploidy','2','--top-n','1','--graph-contribution-model','length-normalized','-t','2','--emit-report',t+'.rep','-O',t+'.out'],capture_output=True,text=True,env={**os.environ,'LD_LIBRARY_PATH':M+'/genotype-human-holdout/lib'})
    if x.returncode: return r,'impg failed: '+x.stderr[-300:]
    kept=set(); sec=''
    for l in open(t+'.rep'):
        if l[0]=='#': sec=l.split('\t')[-1].strip(); continue
        if sec=='sample_locus_features' and l[0]!='f': kept.add(l.split('\t')[1])
        if sec=='candidates': break
    paths={}
    for l in open(f'{G[p]}/{al}/{r}/g.gfa'):
        if l[0]=='P': f=l.rstrip('\n').split('\t'); paths[f[1]]=[(s[:-1],s[-1]) for s in f[2].split(',')]
        elif l[0]=='W': f=l.rstrip('\n').split('\t'); paths[f"{f[1]}#{f[2]}#{f[3]}:{f[4]}-{f[5]}"]=[(b,'+' if a=='>' else '-') for a,b in re.findall(r'([<>])([^<>]+)',f[6])]
    V={}; flip={'+':'-','-':'+'}
    for n,w in paths.items():
        c=collections.Counter(s for s,_ in w)
        for a,b in zip(w,w[1:]): c[min((a,b),((b[0],flip[b[1]]),(a[0],flip[a[1]])))]+=1
        V[n]=c
    H=len(V); car=collections.Counter(k for c in V.values() for k in c); ok=lambda k:k in kept if isinstance(k,str) else k[0][0] in kept and k[1][0] in kept
    keep={k for k in car if ok(k)}; wt={k for k in keep if car[k]<H}
    pickle.dump((V,keep,wt),open(o+'.new','wb')); os.rename(o+'.new',o); [os.remove(t+e) for e in('.pack','.rep','.out')]
    return r,'ok'
def split(n): c,x=n.split('(')[0].rsplit(':',1); a,b=x.split('-'); return c,int(a),int(b)
def find(V,n,by):
    n=n.split('(')[0]
    if n in V: return n
    c,a,b=split(n); z=[(min(b,y)-max(a,x),k) for k,x,y in by.get(c,())]; return max(z)[1] if z and max(z)[0]>0 else None
def cls(a):
    p,al,r,rows=a; f=f'{W}/{p}.{al}/{r}.pkl'
    if not os.path.exists(f): return [(x[0],r,x[1],'no graph') for x in rows]
    V,keep,wt=pickle.load(open(f,'rb')); by=collections.defaultdict(list); o=[]
    for k in V:
        try: c,x,y=split(k); by[c].append((k,x,y))
        except ValueError: pass
    for t,s,pr,tr,bad in rows:
        q=[find(V,n,by) for n in (*pr,*tr)]
        if None in q: o.append((t,r,s,bad,'not in the graph')); continue
        d=collections.Counter(V[q[0]]); d.update(V[q[1]]); d.subtract(V[q[2]]); d.subtract(V[q[3]]); d={k for k,v in d.items() if v}
        o.append((t,r,s,bad,'same' if not d else 'masked' if not d&keep else 'weight0' if not d&wt else 'visible'))
    return o
if __name__=='__main__':
    if sys.argv[1]=='prep':
        p,al=sys.argv[2:4]; os.makedirs(f'{W}/{p}.{al}',exist_ok=True); R=[r for r in os.listdir(f'{G[p]}/{al}') if os.path.exists(f'{G[p]}/{al}/{r}/g.gfa')]; c=collections.Counter()
        with ProcessPoolExecutor(int(sys.argv[4])) as x:
            for r,m in x.map(prep,[(p,al,r) for r in R]):
                c[m[:12]]+=1
                if m not in('ok','done before'): print(p,al,r,m,flush=True)
        print(p,al,len(R),dict(c))
    else:
        exec(open('where.py').read().split("t=sys.argv[1]")[0]); PT={'cmrg-hprc':'cmrg-hprc','cmrg-1X':'cmrg-hprc','cmrg-2X':'cmrg-hprc','cmrg-5X':'cmrg-hprc','cmrg-hgsvc':'cmrg-hgsvc','cmrg-new':'cmrg-hgsvc','sv-hgsvc':'sv-hgsvc','sv-hprc':'sv-hprc','sv-new':'sv-hprc'}
        J=collections.defaultdict(list); done=set(); best={}
        for t in('cmrg-new','sv-new'):   # new people: the reference is the best pair of the panel
            for r in csv.DictReader(open(f'{t}.best.tsv'),delimiter='\t'):
                if r['status']=='ok': best.setdefault((t,r['sample'],r['region']),[]).append((r['true'],float(r['QV_best']),r[next(k for k in r if k.startswith('best') and 'QV' not in k)]))
        for t in PT:
            for g in T[t]:
                for f in sorted(glob.glob(g)):
                    for r in csv.DictReader(open(f),delimiter='\t'):
                        n=nm(r['method']); k=(t,n,r['sample'],r['region'])
                        if n not in('FastGA','wfmash') or k in done or r['status']!='ok' or r['sample'] in rel.get(t,()) or r['true_1'] in('','NA') or r['true_2'] in('','NA'): continue
                        done.add(k); q=[float(r['QV_1']),float(r['QV_2'])]; tr=(r['true_1'],r['true_2'])
                        if t in('cmrg-new','sv-new'):
                            b=best.get((t,r['sample'],r['region']))
                            if not b or len(b)!=2: continue
                            tr=tuple(x[2] for x in b); bad=sum(x[1]>33 for x in b)>sum(x>33 for x in q)
                        else: bad=min(q)<=33
                        J[PT[t],'impgd' if n=='FastGA' else 'impgw',r['region']].append((t,r['sample'],(r['pred_1'],r['pred_2']),tr,bad))
        C=collections.defaultdict(collections.Counter); out=open('maskall.tsv','w'); print('aligner','test','region','sample','wrong','class',sep='\t',file=out)
        with ProcessPoolExecutor(40) as x:
            for k,o in zip(J,x.map(cls,[(*k,v) for k,v in J.items()],chunksize=4)):
                for y in o: C[k[1],y[0]][bool(y[-2]) if len(y)==5 else None,y[-1]]+=1; print(k[1],*y,sep='\t',file=out)
        for (al,t),c in sorted(C.items()):
            n=sum(v for (b,_),v in c.items() if b); print({'impgd':'FastGA','impgw':'wfmash'}[al],t,'wrong sample-regions',n,', '.join(f"{k} {c[True,k]} ({100*c[True,k]/max(1,n):.1f}%)" for k in('masked','weight0','same','visible','not in the graph','no graph')))
