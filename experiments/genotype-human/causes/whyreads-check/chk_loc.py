# Locityper with read alignments only and with read depth only, cmrg-hprc, on the class, on the right calls and on all, against SYNG's own exact reads with a score without a penalty (chk_score.py, way "explained").
from chk_common import *
D0=W0+'/'; J=calls('cmrg-hprc'); C=set()
for l in open(f'{W0}/mx.SYNG.cmrg-hprc.tsv'):
    x=l.rstrip('\n').split('\t')
    if x[3]=='visible' and float(x[5])>0 and float(x[4])/float(x[5])<.5 and (x[0],x[1]) in J: C.add((x[0],x[1]))
RG={r for r,_ in C}; Q=pickle.load(open(O+'/others.pkl','rb')); S={'both signals':{(r,s):v[0] for (t,p,s,r),v in Q.items() if t=='cmrg-hprc' and p=='Locityper'}}
for n,k in(('alignments only','-0.999'),('depth only','0.999')):
    f=[W0+'/signals/cmrg-hprc.loc.skew'+k+'.score.tsv']; print('#',n,f)
    S[n]={(r['region'],r['sample']):sum(r[c] not in('','NA') and float(r[c])>33 for c in('QV_1','QV_2')) for r in csv.DictReader(open(f[0]),delimiter='\t') if not r['status'].startswith('truth_') and r['true_1'] not in('','NA')}
for nme,ks in(('wrong, reads missing',C),('right, same regions',[k for k in J if k[0] in RG and not J[k]['bad']]),('all of the same regions',[k for k in J if k[0] in RG]),('all of the test',list(J))): print(nme,len(ks),*(f'{n} {sum(v.get(k)==2 for k in ks)} (no row {sum(k not in v for k in ks)})' for n,v in S.items()),sep=' | ')
