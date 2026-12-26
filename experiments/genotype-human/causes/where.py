# where impg loses: haplotypes with QV > 33 per region and program (table where.TEST.tsv), then per pair of programs what the rival has more (lost) and less (won) in each person and region, and in how many regions
# Usage: where.py TEST (two haplotypes per person and region, counted together, because QV_1 and QV_2 follow the order of the called pair)
import csv,collections,glob,sys
D='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/'
T={'cmrg-hprc':[D+'cmrg-hprc.*.score.tsv',D+'r38*.score.tsv'],'cmrg-hgsvc':[D+'cmrg-hgsvc.*.score.tsv'],'sv-hgsvc':[D+'sv.complete.score.tsv',D+'sv-hgsvc.*.score.tsv'],'sv-hprc':[D+'sv-hprc.*.score.tsv'],**{t:[D+f'new/{t}.*.score.tsv'] for t in ('cmrg-1X','cmrg-2X','cmrg-5X','cmrg-new','sv-new')}}
SY={'cmrg-hgsvc':D+'new/un64/cmrg-hgsvc.syng.score.tsv','sv-hgsvc':D+'new/un64/sv-hgsvc.syng.score.tsv','cmrg-new':D+'new/unassigned/cmrg-new.syng.score.tsv'}   # SYNG calls after the label correction (impg PR 471)
rel={'cmrg-new':{'HG01891','HG03453'},'sv-new':{'HG00731','HG00732','HG01890','HG03452'}}
def nm(m):
    m=m.lower()
    if m.startswith('loc.1.8.2'): return 'Locityper'
    if m in('cosigt.fair','cosigt.full38','cosigt.r38'): return 'COSIGT'
    if 'published' in m or m=='cosigt' or m.startswith('loc'): return None
    for a,b in(('fastga','FastGA'),('impgd','FastGA'),('wfmash','wfmash'),('impgw','wfmash'),('syng','SYNG')):
        if a in m: return b
t=sys.argv[1]; S=collections.defaultdict(dict); gene={}; ms=collections.Counter()
for g in T[t]+([SY[t]] if t in SY else []):
    if g==SY.get(t): S.pop('SYNG',None)
    for f in sorted(glob.glob(g)):
        for r in csv.DictReader(open(f),delimiter='\t'):
            ms[r['method']]+=1; n=nm(r['method'])
            if not n or r['sample'] in rel.get(t,()) or r['true_1'] in('','NA') or r['true_2'] in('','NA'): continue
            gene[r['region']]=r['gene']; ok=r['status']=='ok'
            S[n][r['sample'],r['region']]=sum(ok and r[q] not in('','NA') and float(r[q])>33 for q in('QV_1','QV_2'))
print('##',t,{n:len(v) for n,v in S.items()},'methods',dict(ms))
for A in('FastGA','wfmash','SYNG'):
    for B in('Locityper','COSIGT'):
        if A not in S or B not in S: continue
        L=collections.Counter(); W=collections.Counter()
        for k in S[A].keys()|S[B].keys():   # no row = no call
            a,b=S[A].get(k,0),S[B].get(k,0); L[k[1]]+=max(0,b-a); W[k[1]]+=max(0,a-b)
        net={r:L[r]-W[r] for r in L}; s=sorted(net.items(),key=lambda x:-x[1]); pos=sum(v for v in net.values() if v>0); c=0; half=0
        for r,v in s:
            if c>=pos/2: break
            c+=v; half+=1
        print(f"{A} vs {B}: lost {sum(L.values())} won {sum(W.values())} net {sum(L.values())-sum(W.values())} | regions worse {sum(v>0 for v in net.values())} better {sum(v<0 for v in net.values())} equal {sum(v==0 for v in net.values())} | half of the losses in {half} regions | top",', '.join(f"{gene[r]} {v}" for r,v in s[:8]))

P=[p for p in('COSIGT','Locityper','FastGA','wfmash','SYNG') if p in S]; K=set.union(*(set(S[p]) for p in P)); H=collections.defaultdict(lambda:[0]*(len(P)+1))
for k in K: v=H[k[1]]; v[0]+=2; v[1:]=[x+S[p].get(k,0) for x,p in zip(v[1:],P)]
with open(f'where.{t}.tsv','w') as o:
    print('test','region','gene','haplotypes',*P,sep='\t',file=o)
    for r in sorted(H): print(t,r,gene[r],*H[r],sep='\t',file=o)
