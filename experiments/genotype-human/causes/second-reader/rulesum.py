# Sum of the tables of ruletest.py and myclass.py. python3 rulesum.py FOLDER (rescore/new/second-reader/rule on lambda01)
import glob,collections,math,os,sys
D=sys.argv[1]+'/'; R=os.path.dirname(os.path.abspath(__file__))+'/../../'
gene={}
for l in open(R+'resources/cmrgs_refined.hprcy1.bed'): f=l.rstrip('\n').split('\t'); gene['_'.join(f[:3])]=f[3]
def sign(b,w):
    n=b+w; k=min(b,w); lg=[math.lgamma(n+1)-math.lgamma(i+1)-math.lgamma(n-i+1)-n*math.log(2) for i in range(k+1)]; m=max(lg); return min(1.,2*math.exp(m)*sum(math.exp(x-m) for x in lg))
tab={}
h=None
for l in open(R+'tables/tests.accuracy.tsv'):
    f=l.rstrip('\n').split('\t')
    if h is None: h=f; continue
    d=dict(zip(h,f)); tab[d['test'],d['method']]=(int(d['high_qv']),int(d['haplotypes']))
cls={}
for f in glob.glob(D+'myclass.*.tsv'):
    al=f.split('.')[-3]
    for l in open(f): y=l.rstrip('\n').split('\t'); cls[al,y[0],y[1],y[2]]=(y[3]=='True',y[4])
S=collections.defaultdict(list)
for f in sorted(glob.glob(D+'rule.*.tsv')):
    _,t,al,_,_=f.rsplit('/',1)[1].split('.')
    for l in open(f): y=l.rstrip('\n').split('\t'); S[t,al].append((y[0],y[1],*map(int,y[2:7]),*[z=='True' for z in y[7:11]]))
for (t,al),v in sorted(S.items()):
    m={'impgd':'impg.fastga','impgw':'impg.wfmash'}[al]; s=[sum(y[i] for y in v) for i in(2,3,4,5)]; L=tab.get((t,'locityper-1.8.2'),('?',))[0]; C=tab.get((t,'cosigt'),('?',))[0]
    print(f'== {t} {al} sample-regions {len(v)} haplotypes {2*len(v)} | table {tab.get((t,m))} stored {s[0]} | mask rule (nodes only) {s[1]} | ties by all nodes {s[2]} ({s[2]-s[1]:+d}) | no mask {s[3]} ({s[3]-s[1]:+d}) | Locityper {L} COSIGT {C}')
    for n,i in(('tie rule',4),('no mask',5)):
        d=[y[i]-y[3] for y in v]; b=sum(z>0 for z in d); w=sum(z<0 for z in d); g=collections.Counter()
        for y,z in zip(v,d): g[gene.get(y[0],y[0])]+=z
        print(f'   {n}: sample-regions better {b} worse {w} sign test p {sign(b,w):.1e} | regions better {sum(z>0 for z in g.values())} worse {sum(z<0 for z in g.values())} | most gained {g.most_common(4)} most lost {g.most_common()[-3:]}')
    r=[y for y in v if (al,t,y[1],y[0]) in cls and not cls[al,t,y[1],y[0]][0]]; k=[y for y in v if cls.get((al,t,y[1],y[0]),(0,0))==(True,'masked')]
    if r: print(f'   right calls {len(r)}: other pair under the tie rule {sum(not y[8] for y in r)} ({100*sum(not y[8] for y in r)/len(r):.1f}%), fewer good haplotypes {sum(y[4]<y[3] for y in r)} ({100*sum(y[4]<y[3] for y in r)/len(r):.1f}%) | wrong with class masked {len(k)}: more good haplotypes {sum(y[4]>y[3] for y in k)}, fewer {sum(y[4]<y[3] for y in k)}')
