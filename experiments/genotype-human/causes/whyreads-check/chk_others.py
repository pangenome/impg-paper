# The other programs on the sample-regions of SYNG: on its wrong calls of the class, on its other calls, and over all sample-regions of the same regions, so that the choice of the set does not decide who loses less. chk_others.py   output: others.pkl, table on the screen
from chk_common import *
D0=W0+'/../'; FS={'cmrg-hprc':[D0+'cmrg-hprc.*.score.tsv',D0+'r38*.score.tsv'],'cmrg-hgsvc':[D0+'cmrg-hgsvc.*.score.tsv'],'sv-hgsvc':[D0+'sv.complete.score.tsv',D0+'sv-hgsvc.*.score.tsv'],'sv-hprc':[D0+'sv-hprc.*.score.tsv'],'cmrg-new':[D0+'new/cmrg-new.*.score.tsv'],'sv-new':[D0+'new/sv-new.*.score.tsv']}
def prog(m):
    m=m.lower()
    if m.startswith('loc.1.8.2'): return 'Locityper'
    if m in('cosigt.fair','cosigt.full38','cosigt.r38'): return 'COSIGT'
    if m.startswith('loc') or 'published' in m or m=='cosigt' or 'syng' in m: return None
    return 'FastGA' if 'fastga' in m or 'impgd' in m else 'wfmash' if 'wfmash' in m or 'impgw' in m else None
Q={}; two=collections.Counter(); used=collections.Counter()
for t in P6:
    for g in FS[t]:
        for f in sorted(glob.glob(g)):
            for r in csv.DictReader(open(f),delimiter='\t'):
                p=prog(r['method'])
                if p is None or r['sample']==WITHDRAWN or r['sample'] in KIN.get(t,()) or r['true_1'] in('','NA') or 'did not finish' in r['status']: continue
                k=(t,p,r['sample'],r['region']); v=sum(r['status']=='ok' and r[q] not in('','NA') and float(r[q])>33 for q in('QV_1','QV_2')); used[t,p,r['method'],os.path.basename(f)]+=1
                if k in Q: two[t,p,'same' if Q[k][0]==v else 'other']+=1
                else: Q[k]=(v,(r['pred_1'],r['pred_2']))
for k,n in sorted(used.items()): print('#',*k,n)
print('# second rows of one sample-region',dict(two)); pickle.dump(Q,open(O+'/others.pkl','wb')); PR=('Locityper','COSIGT','FastGA','wfmash')
for t in P6:
    J=calls(t); C=set()
    for l in open(f'{W0}/mx.SYNG.{t}.tsv'):
        x=l.rstrip('\n').split('\t')
        if x[3]=='visible' and float(x[5])>0 and float(x[4])/float(x[5])<.5 and (x[0],x[1]) in J: C.add((x[0],x[1]))
    RG={r for r,_ in C}; allk=[k for k in J if k[0] in RG]
    for nme,ks in(('SYNG wrong, reads missing',list(C)),('SYNG wrong, other cause',[k for k in allk if J[k]['bad'] and k not in C]),('SYNG right, same regions',[k for k in allk if not J[k]['bad']]),('all of the same regions',allk),('all of the test',list(J))):
        h={p:[Q.get((t,p,s,r),(None,))[0] for r,s in ks] for p in PR}; good=sum(min(J[k]['qv'])>33 for k in ks); print(t,nme,len(ks),f'SYNG {good}',*(f'{p} {sum(x==2 for x in h[p])}'+(f' (no row {sum(x is None for x in h[p])})' if None in h[p] else '') for p in PR),sep=' | ')
