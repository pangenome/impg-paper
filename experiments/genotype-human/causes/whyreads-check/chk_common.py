# Second reader, "why do the reads lack the 63 bases": own paths and own readers, nothing imported from whyreads_*.py
import csv,gzip,io,os,sys,tarfile,re,pickle,collections,time,glob,math
import numpy as np
csv.field_size_limit(10**9)
W0='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new'; O=W0+'/why-reads-check'; M='/moosefs/guarracino/impg-paper'; H='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/genotype-human'; D=M+'/genotype-human-new/dump'
# test -> panel, calls of SYNG, method, folder of the recruited reads, folder of the BAMs, panel that holds the person's own sequences
T={'cmrg-hprc':('cmrg-hprc',W0+'/../r38.score.tsv','syng.r38',H+'/holdout/recruit',H+'/reads','cmrg-hprc'),
   'cmrg-hgsvc':('cmrg-hgsvc',W0+'/un64/cmrg-hgsvc.syng.score.tsv','syng.x',M+'/genotype-human-cross/cmrg-hgsvc/recruit',M+'/genotype-human-cross/cmrg-hgsvc/reads','cmrg-hgsvc'),
   'sv-hprc':('sv-hprc',W0+'/../sv-hprc.syng.score.tsv','syng.x',M+'/genotype-human-cross/sv-hprc/recruit',M+'/genotype-human-cross/sv-hprc/reads','sv-hprc'),
   'sv-hgsvc':('sv-hgsvc',W0+'/un64/sv-hgsvc.syng.score.tsv','syng.x',M+'/genotype-human-sv/recruit',M+'/genotype-human-sv/reads','sv-hgsvc'),
   'cmrg-new':('cmrg-hgsvc',W0+'/unassigned/cmrg-new.syng.score.tsv','syng.x',M+'/genotype-human-new/cmrg-new/recruit',H+'/reads','cmrg-hprc'),
   'sv-new':('sv-hprc',W0+'/sv-new.syng.score.tsv','syng.x',M+'/genotype-human-new/sv-new/recruit',M+'/genotype-human-sv/reads','sv-hgsvc')}
SEQ={'cmrg-hgsvc':M+'/genotype-human-cross/cmrg-hgsvc/recruit.seqs.tsv','sv-hprc':M+'/genotype-human-cross/sv-hprc/recruit.seqs.tsv','sv-hgsvc':M+'/genotype-human-sv/recruit.seqs.tsv','cmrg-hprc':H+'/holdout/recruit.seqs.tsv'}
KIN={'cmrg-new':{'HG01891','HG03453'},'sv-new':{'HG00731','HG00732','HG01890','HG03452'}}; WITHDRAWN='HG00514'
P4=('cmrg-hprc','cmrg-hgsvc','sv-hprc','sv-hgsvc'); P6=P4+('cmrg-new','sv-new')
_c=str.maketrans('ACGTN','TGCAN')
def rc(s): return s.translate(_c)[::-1]
def say(*a): print(time.strftime('[%F %T %Z]'),*a,flush=True)
def iv(n): c,x=n.split('(')[0].rsplit(':',1); a,b=x.split('-'); return c,int(a),int(b)
def calls(t):   # (region, person) -> called pair, QVs, reference pair (true pair, new people: best pair of the panel), own pair, wrong
    _,f,m,*_=T[t]; new=t.endswith('new'); best=collections.defaultdict(list); o={}
    if new:
        for r in csv.DictReader(open(f'{W0}/{t}.best.tsv'),delimiter='\t'):
            if r['status']=='ok': best[r['region'],r['sample']].append((r['best'],float(r['QV_best'])))
    for r in csv.DictReader(open(f),delimiter='\t'):
        if r['method']!=m or r['status']!='ok' or r['sample']==WITHDRAWN or r['sample'] in KIN.get(t,()): continue
        if r['true_1'] in('','NA') or r['true_2'] in('','NA'): continue
        k=(r['region'],r['sample']); q=(float(r['QV_1']),float(r['QV_2'])); own=(r['true_1'],r['true_2']); ref=own; bad=min(q)<=33
        if new:
            b=best.get(k,[])
            if len(b)!=2: continue
            ref=(b[0][0],b[1][0]); bad=sum(x[1]>33 for x in b)>sum(x>33 for x in q)
        assert k not in o,k; o[k]=dict(called=(r['pred_1'],r['pred_2']),qv=q,ref=ref,own=own,bad=bad)
    return o
def region_of(name): m=re.search(r'(chr[0-9XY]+_\d+_\d+)\.tsv$',name); return m.group(1) if m else None
def panel_walks(p,c,want):   # region -> list of (contig, start, end, ids with sign, positions)
    f=glob.glob(f'{D}/pos/{p}/{c}.*.tar.gz'); assert len(f)==1,(p,c,f); o={}
    with tarfile.open(f[0]) as t:
        for m in t:
            r=region_of(m.name)
            if r is None or r not in want: continue
            w=[]
            for l in io.TextIOWrapper(t.extractfile(m)):
                if l[0]=='W': x=l.rstrip('\n').split('\t'); y=np.array([v.split(':') for v in x[5].split(',')],np.int64); w.append((x[1],int(x[2]),int(x[3]),y[:,0],y[:,1]))
            o[r]=w
    return o
def seqfiles(p): return dict(l.rstrip('\n').split('\t') for l in open(SEQ[p]))
def fasta(f):
    o={}; n=None
    for l in gzip.open(f,'rt'):
        if l[0]=='>': n=l[1:].split()[0]; o[n]=[]
        else: o[n].append(l.strip().upper())
    return {k:''.join(v) for k,v in o.items()}
def walk_of(ws,name):   # the walk of the panel that overlaps the named interval most
    c,a,b=iv(name); z=[(min(b,w[2])-max(a,w[1]),i) for i,w in enumerate(ws) if w[0]==c]; z=[x for x in z if x[0]>0]; return max(z)[1] if z else None
def counts(t,c,s,want):   # region -> syncmer counts, pair counts, masked syncmers
    o={}; f=f'{D}/{t}/{c}.{s}.tar.gz'
    if not os.path.exists(f): return o
    with tarfile.open(f) as z:
        for m in z:
            r=region_of(m.name)
            if r is None or r not in want: continue
            N={};E={};X=set()
            for l in io.TextIOWrapper(z.extractfile(m)):
                if l[0]=='N':
                    x=l.split('\t'); i=int(x[1]); N[i]=int(x[2])
                    if x[3].strip()=='1': X.add(i)
                elif l[0]=='E': x=l.split('\t'); a,b=x[1].split(','); E[int(a),int(b)]=float(x[2])
            o[r]=(N,E,X)
    return o
