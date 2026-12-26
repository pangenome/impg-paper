import csv,collections
W={r['region']:r for r in csv.DictReader(open('why.tsv'),delimiter='\t')}
def load(p,m): return {(r['sample'],r['region']):sum(float(r[q])>33 for q in ('QV_1','QV_2')) for r in csv.DictReader(open(p),delimiter='\t') if r['method']==m and r['true_2'] not in ('','NA') and r['QV_1'] not in ('','NA')}
D='../cmrg-hgsvc.'; T={'SYNG':load(D+'syng.score.tsv','syng.x'),'Locityper':load(D+'loc.1.8.2--hd612981_0.score.tsv','loc.1.8.2--hd612981_0'),'FastGA':load(D+'fastga.score.tsv','graph.x.fastga'),'COSIGT':load(D+'cosigt.score.tsv','cosigt.fair')}
g=collections.defaultdict(lambda:collections.Counter())
for k in T['FastGA']:
    w=W[k[1]]; c='U twice' if int(w['U_keys']) else 'real duplication' if w['keys_with_two_copies'] else 'none'; g[c]['n']+=2; g['all']['n']+=2
    for m in T: g[c][m]+=T[m].get(k,0); g['all'][m]+=T[m].get(k,0)
for c,v in g.items(): print('64 people',c,v['n'],*[f'{m} {v[m]} ({100*v[m]/v["n"]:.1f}%)' for m in T])
