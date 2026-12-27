# limit of 1.5 times the expected reads per node: in which regions does it put the true pair first (wrong calls), from the pickles of capall.py. ssh lambda01 python3 -I - < ev_cap.py
import pickle,os,collections
B='/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/'
for p in('cmrg-hprc.impgd','cmrg-hprc.impgw','cmrg-hgsvc.impgd','cmrg-hgsvc.impgw','sv-hprc.impgd','sv-hprc.impgw','sv-hgsvc.impgd','sv-hgsvc.impgw'):
    f=next(f'{B}{d}/capall.{p}.pkl' for d in('new514','new') if os.path.exists(f'{B}{d}/capall.{p}.pkl')); T=collections.defaultdict(list)
    for x in pickle.load(open(f,'rb')):
        if x[2]!='HG00514': T[x[0]].append(x)
    for t,v in sorted(T.items()):
        new=collections.Counter(x[1] for x in v if x[3] and x[4][1.5][1] and not x[4]['as is'][1]); lost=collections.Counter(x[1] for x in v if not x[3] and any(x[4]['as is']) and not any(x[4][1.5])); u='chr18_68526_280967'
        print(p,t,'wrong calls repaired: USP14',new[u],'other regions',len(new)-(u in new),'with',sum(new.values())-new[u],'sample-regions | right calls whose pair is no longer first: USP14',lost[u],'others',sum(lost.values())-lost[u])
