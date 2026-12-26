# the 57 regions where SYNG sees one U label with two or more complete copies: which of those copies are kept by COSIGT's filters (Flagger, one block spanning the region), from our rerun's region FASTA
import csv,collections
R='/moosefs/guarracino/impg-paper/genotype-human-cross/cmrg-hgsvc/cosigt-run/results/bedtools/getfasta'
q=collections.defaultdict(lambda:collections.defaultdict(int))
C=collections.Counter(); ex=[]; K=collections.Counter(); pairs=0
for r in csv.DictReader(open('why.tsv'),delimiter='\t'):
    f=[l.split('\t')[0] for l in open(f"{R}/{r['region'].split('_')[0]}/{r['region']}/{r['region']}.fasta.gz.fai")]
    n=collections.Counter('#'.join(x.split('#')[:2]) for x in f); K[sum(v for k,v in n.items() if k.endswith('#U'))]+=1
    if int(r['U_keys'])==0: continue
    U=[x for x in r['keys_with_two_copies'].split(',') if x.endswith('#U')]
    for u in U: pairs+=1; C[min(n[u],2)]+=1
    ex.append((r['region'],{u:n[u] for u in U}))
print('person-region cases with a doubled U label',pairs,'in',len(ex),'regions; copies of that person kept by COSIGT: none',C[0],'one',C[1],'two or more',C[2])
print('regions where every doubled U is dropped by COSIGT',sum(all(v==0 for v in d.values()) for _,d in ex),'; where at least one keeps two',sum(any(v>1 for v in d.values()) for _,d in ex))
for x in ex[:12]: print(*x)
E=collections.Counter(); print('U sequences per region in the COSIGT FASTA',sorted(K.items()))
