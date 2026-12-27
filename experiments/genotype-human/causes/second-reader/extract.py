# my own extraction: one line per test, program, person and region, with an explicit file and method for each program (no glob, no name matching)
import csv,collections
D='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/'; O=D+'new/second-reader/'
L='loc.1.8.2--hd612981_0'
S={}
S['cmrg-hprc']={'COSIGT':('r38.score.tsv','cosigt.fair'),'Locityper':(f'cmrg-hprc.{L}.score.tsv',L),'FastGA':('r38.score.tsv','graph.r38.fastga'),'wfmash':('r38.score.tsv','graph.r38.wfmash'),'SYNG':('r38.score.tsv','syng.r38')}
S['cmrg-hgsvc']={'COSIGT':('cmrg-hgsvc.cosigt.score.tsv','cosigt.fair'),'Locityper':(f'cmrg-hgsvc.{L}.score.tsv',L),'FastGA':('cmrg-hgsvc.fastga.score.tsv','graph.x.fastga'),'wfmash':('cmrg-hgsvc.wfmash.score.tsv','graph.x.wfmash'),'SYNG':('new/un64/cmrg-hgsvc.syng.score.tsv','syng.x'),'SYNGold':('cmrg-hgsvc.syng.score.tsv','syng.x')}
S['sv-hgsvc']={'COSIGT':('sv.complete.score.tsv','cosigt.fair'),'Locityper':(f'sv-hgsvc.{L}.score.tsv',L),'FastGA':('sv.complete.score.tsv','graph.sv.fastga'),'wfmash':('sv.complete.score.tsv','graph.sv.wfmash'),'SYNG':('new/un64/sv-hgsvc.syng.score.tsv','syng.x'),'SYNGold':('sv.complete.score.tsv','syng.sv')}
S['sv-hprc']={'COSIGT':('sv-hprc.cosigt.score.tsv','cosigt.fair'),'Locityper':(f'sv-hprc.{L}.score.tsv',L),'FastGA':('sv-hprc.fastga.score.tsv','graph.x.fastga'),'wfmash':('sv-hprc.wfmash.score.tsv','graph.x.wfmash'),'SYNG':('sv-hprc.syng.score.tsv','syng.x')}
for t in('cmrg-1X','cmrg-2X','cmrg-5X','cmrg-new','sv-new'):
    S[t]={'COSIGT':(f'new/{t}.cosigt.score.tsv','cosigt.fair'),'Locityper':(f'new/{t}.{L}.score.tsv',L),'FastGA':(f'new/{t}.fastga.score.tsv','graph.x.fastga'),'wfmash':(f'new/{t}.wfmash.score.tsv','graph.x.wfmash'),'SYNG':(f'new/{t}.syng.score.tsv','syng.x')}
S['cmrg-new']['SYNGold']=S['cmrg-new']['SYNG']; S['cmrg-new']['SYNG']=('new/unassigned/cmrg-new.syng.score.tsv','syng.x')
REL={'cmrg-new':{'HG01891','HG03453'},'sv-new':{'HG00731','HG00732','HG01890','HG03452'}}
C=['test','program','sample','region','gene','status','QV_1','QV_2','pred_1','pred_2','true_1','true_2']
by=collections.defaultdict(list)
for t,m in S.items():
    for p,(f,me) in m.items(): by[f].append((t,p,me))
with open(O+'qv.tsv','w') as o:
    print(*C,sep='\t',file=o); n=collections.Counter(); drop=collections.Counter()
    for f,v in by.items():
        for r in csv.DictReader(open(D+f),delimiter='\t'):
            for t,p,me in v:
                if r['method']!=me: continue
                if r['status'].startswith('truth_'): drop[t,p,'truth']+=1; continue
                if r['sample'] in REL.get(t,()): drop[t,p,'relative']+=1; continue
                if r['true_1'] in('','NA'): drop[t,p,'nocall']+=1
                print(t,p,*[r[c] for c in C[2:]],sep='\t',file=o); n[t,p]+=1
for k in sorted(n): print(*k,n[k],'truth_',drop[*k,'truth'],'relative',drop[*k,'relative'],'no call',drop[*k,'nocall'])
