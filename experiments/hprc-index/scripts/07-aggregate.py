#!/usr/bin/env python3
# Aggregate per-host results (rsynced to AGG/<host>/{tables,out}) into OUT: index.tsv, query_summary.tsv, e1_summary.tsv, e1_regions.tsv.
# Usage: 07-aggregate.py AGG OUT. Hosts: octopus09 (timed: index, Shredtools, TPA approximate), octopus10 (timed: index replicate,
# Shredtools replicate, TPA exact; untimed E1 exact in out/impg.tpa.e1), octopus08 (PAF index and PAF queries, E1).
import csv, statistics as st, sys, collections, os
A, O = sys.argv[1], sys.argv[2]
hosts = sorted(h for h in os.listdir(A) if os.path.isdir(f'{A}/{h}'))
def tsv(p): return list(csv.DictReader(open(p), delimiter='\t'))
with open(f'{O}/index.tsv', 'w') as f:
    w = None
    for h in hosts:
        for r in tsv(f'{A}/{h}/tables/index.tsv'):
            r = {'host': h, **r}
            if w is None: w = csv.DictWriter(f, r.keys(), delimiter='\t'); w.writeheader()
            w.writerow(r)
def margin(p):  # Shredtools prints left and right margin (bp) on stderr
    v = [int(l.split(':')[1]) for l in open(p) if l.startswith(('left margin', 'right margin'))]
    return sum(v) if len(v) == 2 else None
with open(f'{O}/query_summary.tsv', 'w') as f:
    f.write('host\tsetting\tsize\tn\tno_answer\twall_median_s\twall_p90_s\twall_max_s\trss_median_mb\trss_max_mb\trows_median\tshred_margin_median_bp\tshred_margin_ge_size\n')
    for h in hosts:
        for s in ('shred', 'impg.tpa.approx', 'impg.tpa', 'impg.paf'):
            p = f'{A}/{h}/tables/query.{s}.tsv'
            if not os.path.exists(p): continue
            g = collections.defaultdict(list)
            for r in tsv(p): g[int(r['size'])].append(r)
            for z, v in sorted(g.items()):
                ok = [r for r in v if r['exit'] == '0']
                wl = sorted(float(r['wall_s']) for r in v); m = sorted(int(r['max_rss_kb']) / 1024 for r in v)
                mg = [margin(f'{A}/{h}/out/{s}/{r["id"]}.err') for r in ok] if s == 'shred' else []
                f.write(f"{h}\t{s}\t{z}\t{len(v)}\t{len(v) - len(ok)}\t{st.median(wl):.2f}\t{wl[int(0.9 * (len(wl) - 1))]:.2f}\t{wl[-1]:.2f}\t{st.median(m):.0f}\t{m[-1]:.0f}\t"
                        f"{st.median(int(r['rows']) for r in ok):.0f}\t{st.median(mg) if mg else 'NA'}\t{sum(x >= z for x in mg) if mg else 'NA'}\n")
# E1: exact TPA (octopus10 out/impg.tpa.e1) against PAF (octopus08 out/impg.paf), rows compared as whole BED lines
e1 = {r[0]: r for r in csv.reader(open(f'{A}/octopus10/tables/e1.impg.tpa.exit.tsv'), delimiter='\t')}
tot = collections.defaultdict(collections.Counter)
with open(f'{O}/e1_regions.tsv', 'w') as f:
    f.write('id\tsize\trows_tpa\trows_paf\tidentical\tonly_tpa\tonly_paf\tmax_shift_bp\n')
    for i in sorted(e1, key=lambda x: (int(x.split('_')[0]), x)):
        assert e1[i][2] == '0', f'E1 query failed: {e1[i]}'
        a = collections.Counter(open(f'{A}/octopus10/out/impg.tpa.e1/{i}.bed')); b = collections.Counter(open(f'{A}/octopus08/out/impg.paf/{i}.bed'))
        da, db = collections.defaultdict(list), collections.defaultdict(list)
        for l in (a - b).elements(): x = l.split('\t'); da[x[0]].append((int(x[1]), int(x[2])))
        for l in (b - a).elements(): x = l.split('\t'); db[x[0]].append((int(x[1]), int(x[2])))
        shifts = [max(abs(p[0] - q[0]), abs(p[1] - q[1])) for k in set(da) | set(db) for p, q in zip(sorted(da[k]), sorted(db[k]))]
        z = i.split('_')[0]; c = tot[z]
        c['regions'] += 1; c['regions_identical'] += a == b; c['rows_tpa'] += sum(a.values()); c['rows_paf'] += sum(b.values()); c['identical'] += sum((a & b).values())
        c['max_shift_bp'] = max(c['max_shift_bp'], max(shifts, default=0))
        f.write(f"{i}\t{z}\t{sum(a.values())}\t{sum(b.values())}\t{sum((a & b).values())}\t{sum((a - b).values())}\t{sum((b - a).values())}\t{max(shifts, default=0)}\n")
with open(f'{O}/e1_summary.tsv', 'w') as f:
    k = ['regions', 'regions_identical', 'rows_tpa', 'rows_paf', 'identical', 'max_shift_bp']
    f.write('size\t' + '\t'.join(k) + '\n')
    for z in sorted(tot, key=int): f.write(z + '\t' + '\t'.join(str(tot[z][x]) for x in k) + '\n')
