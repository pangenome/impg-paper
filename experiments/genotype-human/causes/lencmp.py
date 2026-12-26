# SYNG with syncmers of K bases against 63, 5 pilot people, CMRG: haplotypes with QV > 33, and the other tools on the same people. lencmp.py K...
import csv,collections,glob,sys
csv.field_size_limit(10**9); LD="/moosefs/guarracino/impg-paper/genotype-human-syng-length/"; P="HG00438 HG00621 HG00673 HG00733 HG00735".split()
def L(f,ok,m0=False):
    d={}
    for x in csv.DictReader(open(f),delimiter="\t"):
        if ok(x["method"]) and x["sample"] in P and not x["status"].startswith("truth_") and (m0 or x["status"]=="ok"): d.setdefault((x["sample"],x["region"],x["gene"]),sum(x[k] not in("","NA") and float(x[k])>33 for k in("QV_1","QV_2")))
    return d
a=L(LD+"63.score.tsv",lambda m:m=="syng.x",True); print("63",sum(a.values()),2*len(a))
exec(open("where.py").read().split("t=sys.argv[1]")[0]); O={}
for g in T["cmrg-hprc"]:
    for f in sorted(glob.glob(g)):
        for n in("COSIGT","Locityper","FastGA","wfmash","SYNG"):
            for k,v in L(f,lambda m:nm(m)==n).items(): O.setdefault(n,{}).setdefault(k,v)
for n,d in O.items(): print(n,sum(d[k] for k in a if k in d),2*sum(k in d for k in a))
for K in sys.argv[1:]:
    b=L(LD+K+".score.tsv",lambda m:m=="syng.x",True); assert a.keys()==b.keys(); g=collections.Counter(); p=collections.Counter()
    for k in a: g[k[2]]+=b[k]-a[k]; p[k[0]]+=b[k]-a[k]
    print(K,sum(b.values()),"better",sum(b[k]>a[k] for k in a),"worse",sum(b[k]<a[k] for k in a),"regions up",sum(v>0 for v in g.values()),"down",sum(v<0 for v in g.values()),dict(p)); print(" ",[x for x in g.most_common(12) if x[1]>0]); print(" ",[x for x in g.most_common()[-14:] if x[1]<0])
