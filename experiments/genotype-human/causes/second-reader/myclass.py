# My own test of the class "masked nodes only": own GFA parser, mask from a new impg report made with the reads of the LAST person of the region (maskall.py used the first), called pair = path names of impg's own output,
# true pair = names of the score file (best pair of the panel for new people). Usage: myclass.py PANEL ALIGNER PART PARTS
import sys,os,csv,gzip,glob,subprocess,collections,math,time
from concurrent.futures import ProcessPoolExecutor
csv.field_size_limit(10**9)
M='/moosefs/guarracino/impg-paper'; I='/mnt/nvme3n1/guarracino/impg-paper/yeast235/impg-9d150ec/target/release/impg'; O='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new/second-reader'; NEW='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new'
G={'cmrg-hgsvc':M+'/genotype-human-new/cmrg-new/graphs','cmrg-hprc':M+'/genotype-human-new/cmrg-hprc/graphs','sv-hprc':M+'/genotype-human-new/sv-new/graphs','sv-hgsvc':M+'/genotype-human-sv/graphs'}
RUN={('cmrg-hgsvc','impgd'):M+'/genotype-human-cross/cmrg-hgsvc/out/tux09/run/impgd',('cmrg-hgsvc','impgw'):M+'/genotype-human-cross/cmrg-hgsvc/out/tux08/run/impgw',('cmrg-hprc','impgd'):M+'/genotype-human-full38/tux09/run/impgd',('cmrg-hprc','impgw'):M+'/genotype-human-full38/tux08/run/impgw',
     ('sv-hprc','impgd'):M+'/genotype-human-cross/sv-hprc/out/tux07/run/impgd',('sv-hprc','impgw'):M+'/genotype-human-cross/sv-hprc/out/tux07/run/impgw',('sv-hgsvc','impgd'):M+'/genotype-human-sv/out/tux09/run/impgd',('sv-hgsvc','impgw'):M+'/genotype-human-sv/out/tux08/run/impgw',
     ('cmrg-new','impgd'):M+'/genotype-human-new/cmrg-new/out/all/run/impgd',('cmrg-new','impgw'):M+'/genotype-human-new/cmrg-new/out/all/run/impgw',('sv-new','impgd'):M+'/genotype-human-new/sv-new/out/all/run/impgd',('sv-new','impgw'):M+'/genotype-human-new/sv-new/out/all/run/impgw'}
TESTS={'cmrg-hprc':['cmrg-hprc'],'cmrg-hgsvc':['cmrg-hgsvc','cmrg-new'],'sv-hprc':['sv-hprc','sv-new'],'sv-hgsvc':['sv-hgsvc']}
PN={'impgd':'FastGA','impgw':'wfmash'}
def iv(n): c,x=n.split('(')[0].rsplit(':',1); a,b=x.split('-'); return c,int(a),int(b)
def job(a):
    p,al,r,rows=a; g=f'{G[p]}/{al}/{r}/g.gfa'; ln={}; paths={}
    for l in open(g):
        if l[0]=='S': f=l.rstrip('\n').split('\t'); ln[f[1]]=len(f[2])
        elif l[0]=='P': f=l.rstrip('\n').split('\t'); paths[f[1]]=[(-1 if x[-1]=='-' else 1)*int(x[:-1]) for x in f[2].split(',')]
    packs=sorted(glob.glob(f'{RUN[p,al]}/{r}/*.pack.tsv.gz')); t=f'{O}/tmp.{p}.{al}.{r}'
    with open(t+'.pack','wb') as o: o.write(gzip.open(packs[-1]).read())
    x=subprocess.run([I,'genotype','cos','--graph',g,'-p',t+'.pack','--ploidy','2','--top-n','1','--graph-contribution-model','length-normalized','-t','1','--emit-report',t+'.rep','-O',t+'.out'],capture_output=True,text=True,env={**os.environ,'LD_LIBRARY_PATH':M+'/genotype-human-holdout/lib'})
    assert x.returncode==0,x.stderr[-500:]
    kept=set(); sec=''
    for l in open(t+'.rep'):
        if l.startswith('#section'): sec=l.rstrip('\n').split('\t')[1]; continue
        if sec=='sample_locus_features' and not l.startswith('feature_id'): kept.add(int(l.split('\t')[1]))
        if sec=='candidates': break
    h0={l.split('\t')[0]:l.rstrip('\n').split('\t')[1] for l in open(t+'.out') if l.startswith(('#graph_id','#masked_nodes'))}; [os.remove(t+e) for e in('.pack','.rep','.out')]
    F={}
    for n,w in paths.items():
        c=collections.Counter(abs(k) for k in w); e=collections.Counter()
        for u,v in zip(w,w[1:]): e[(u,v) if (u,v)<(-v,-u) else (-v,-u)]+=1
        F[n]=(c,e)
    H=len(F); carry=collections.Counter(k for c,e in F.values() for k in (*c,*e)); keep=lambda k:k in kept if isinstance(k,int) else abs(k[0]) in kept and abs(k[1]) in kept
    by=collections.defaultdict(list)
    for n in paths:
        try: c,a1,b1=iv(n); by[c].append((a1,b1,n))
        except ValueError: pass
    out=[]; st=collections.Counter()
    for te,s,tr,bad in rows:
        d=f'{RUN[te,al] if (te,al) in RUN else RUN[p,al]}/{r}/{s}.cos.tsv'; hd=None; call=None
        for l in open(d):
            f=l.rstrip('\n').split('\t')
            if f[0]=='#graph_id': st['graph id equal' if f[1]==h0['#graph_id'] else 'graph id DIFFERENT']+=1
            elif f[0]=='#masked_nodes': st['masked count equal' if f[1]==h0['#masked_nodes'] else 'masked count DIFFERENT']+=1
            elif f[0]=='#rank': hd=f
            elif l[0]!='#': call=f[hd.index('haplotypes')].split(','); break
        q=list(call); assert all(n in F for n in q) and len(q)==2,(d,call)
        for n in tr:
            if n in F: q.append(n); st['true name exact']+=1; continue
            c,a1,b1=iv(n); z=[(min(b1,y)-max(a1,x),m) for x,y,m in by.get(c,())]; q.append(max(z)[1] if z and max(z)[0]>0 else None); st['true name by overlap' if q[-1] else 'true name not found']+=1
        if None in q: out.append((te,s,r,bad,'true pair not in the graph',0,0)); continue
        A=F[q[0]][0]+F[q[1]][0]; B=F[q[2]][0]+F[q[3]][0]; D={k for k in A.keys()|B.keys() if A[k]!=B[k]}; Ae=F[q[0]][1]+F[q[1]][1]; Be=F[q[2]][1]+F[q[3]][1]; E={k for k in Ae.keys()|Be.keys() if Ae[k]!=Be[k]}
        vis=[k for k in (*D,*E) if keep(k)]; w=[k for k in vis if carry[k]<H]
        k='same' if not D and not E else 'masked' if not vis else 'weight0' if not w else 'visible'
        out.append((te,s,r,bad,k,sum(1 for x in w if isinstance(x,int)),sum(1 for x in w if not isinstance(x,int))))
    return out,st,len(ln),len(ln)-len(kept),int(h0['#masked_nodes'])
if __name__=='__main__':
    p,al,part,parts=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]); t0=time.time(); J=collections.defaultdict(list); best=collections.defaultdict(list)
    for te in TESTS[p]:
        if te.endswith('new'):
            for r in csv.DictReader(open(f'{NEW}/{te}.best.tsv'),delimiter='\t'):
                if r['status']=='ok': best[te,r['sample'],r['region']].append((r['best'],float(r['QV_best'])))
    for r in csv.DictReader(open(O+'/qv.tsv'),delimiter='\t'):
        if r['test'] not in TESTS[p] or r['program']!=PN[al] or r['status']!='ok': continue
        q=[float(r['QV_1']),float(r['QV_2'])]; tr=(r['true_1'],r['true_2']); bad=min(q)<=33
        if r['test'].endswith('new'): b=best[r['test'],r['sample'],r['region']]; assert len(b)==2; tr=(b[0][0],b[1][0]); bad=sum(x>33 for _,x in b)>sum(x>33 for x in q)
        J[r['region']].append((r['test'],r['sample'],tr,bad))
    R=sorted(J)[part::parts]
    if len(sys.argv)>5: R=[x for x in R if any(y[3] for y in J[x])]; J={k:[y for y in v if y[3]] for k,v in J.items()}   # only the wrong ones (SV)
    S=collections.Counter(); C=collections.Counter(); o=open(f'{O}/myclass.{p}.{al}.{part}.tsv','w'); eq=0
    with ProcessPoolExecutor(4) as x:
        for rows,st,n,m,m2 in x.map(job,[(p,al,r,J[r]) for r in R]):
            S.update(st); eq+=m==m2
            for y in rows: print(*y,sep='\t',file=o); C[y[0],y[3],y[4]]+=1
    print(p,al,'part',part,'regions',len(R),'kept+masked = all nodes in',eq,'|',dict(S),'|',dict(C),f'{time.time()-t0:.0f} s')
