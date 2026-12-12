#!/usr/bin/env python3
"""Why a region turns wrong in one sample between two impg settings (score A of genotype_score.py).

For every region that is both_correct with setting OLD and not both_correct with setting NEW, every wrong phase row of NEW
(ok_true1 and ok_true2 False in rows.tsv) is matched to its candidate copy in candidates.tsv (03-candidates.sh, every copy
before the span and ratio filters) and labelled with: anchors, span fraction, anchor ratio (anchors over the most anchors of
any copy with at least MIN_ANCHORS anchors and span >= SPAN, the set the ratio filter of #406 sees), chromosome, and whether
it overlaps a FastGA homolog interval of the region on its contig (homologs.tsv, 05-homologs.sh): 'axis' or 'elsewhere'.

Usage: cause.py SAMPLE SCORE_DIR OLD NEW CANDIDATES.tsv HOMOLOGS.tsv SPAN OUT.tsv
Writes OUT.tsv (one row per wrong phase) and prints the counts per cause."""
import collections, csv, sys

sample, sdir, old, new, cand_f, hom_f, span_min, out = sys.argv[1:9]
span_min, MIN_ANCHORS = float(span_min), 2
rd = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
status = {t: {r['window']: r['status'] for r in rd(f'{sdir}/A.{t}/windows.tsv') if r['sample'] == sample} for t in (old, new)}
rows = [r for r in rd(f'{sdir}/A.{new}/rows.tsv') if r['sample'] == sample]
cands = collections.defaultdict(list)
for r in rd(cand_f): cands[r['region']].append(r)
hom = collections.defaultdict(list)
for l in open(hom_f):
    reg, ctg, s, e = l.rstrip('\n').split('\t'); hom[(reg, ctg)].append((int(s), int(e)))
chrom = lambda ctg: ctg.split('#')[-1].split('_')[0]
turned = sorted(w for w, st in status[old].items() if st == 'both_correct' and status[new].get(w) not in (None, 'both_correct'))
print(f'{sample}: {sum(st == "both_correct" for st in status[old].values())} both_correct with {old}, '
      f'{sum(st == "both_correct" for st in status[new].values())} with {new}; {len(turned)} turn from both_correct to '
      f'{dict(collections.Counter(status[new][w] for w in turned))}', file=sys.stderr)
res = []
for w in turned:
    reg = rows_reg = None
    for r in rows:
        if r['window'] != w or r['ok_true1'] == 'True' or r['ok_true2'] == 'True': continue
        reg = r['partition']; cs = cands[reg]
        if not cs: raise SystemExit(f'{reg}: no candidates in {cand_f}')
        best = max(int(c['anchors']) for c in cs if int(c['anchors']) >= MIN_ANCHORS and float(c['span_fraction']) >= span_min)
        m = [c for c in cs if c['path'] == r['path'] and int(c['start']) == int(r['path_start']) and int(c['end']) == int(r['path_end'])]
        if len(m) != 1: raise SystemExit(f'{reg} phase {r["phase"]}: {len(m)} candidates match {r["path"]}:{r["path_start"]}-{r["path_end"]}')
        c = m[0]; s, e = int(c['start']), int(c['end'])
        axis = any(s < he and hs < e for hs, he in hom.get((reg, c['path']), []))
        res.append(dict(region=reg, window=w, status_new=status[new][w], phase=r['phase'], candidate=f'{c["path"]}:{s}-{e}({c["strand"]})',
                        chrom=chrom(c['path']), region_chrom=reg.split('_')[0], same_chrom=chrom(c['path']) == reg.split('_')[0],
                        haplotype='#'.join(c['path'].split('#')[:2]), axis='axis' if axis else 'elsewhere', anchors=c['anchors'],
                        best_anchors=best, anchor_ratio=f'{int(c["anchors"]) / best:.4f}', span_fraction=c['span_fraction'],
                        length=e - s, region_length=int(reg.split('_')[2]) - int(reg.split('_')[1])))
with open(out, 'w') as f:
    wr = csv.DictWriter(f, fieldnames=list(res[0]), delimiter='\t'); wr.writeheader(); wr.writerows(res)
cause = lambda x: f'{"S288C#0 copy" if x["haplotype"] == "S288C#0" else "other haplotype"} {x["axis"]}, span {"< 0.8" if float(x["span_fraction"]) < 0.8 else ">= 0.8"}'
print('wrong phases per cause:', file=sys.stderr)
for k, v in collections.Counter(cause(x) for x in res).most_common(): print(f'  {k}: {v}', file=sys.stderr)
per_region = collections.Counter(' + '.join(sorted({cause(x) for x in res if x['window'] == w})) for w in turned)
print('regions per cause set:', file=sys.stderr)
for k, v in per_region.most_common(): print(f'  {k}: {v}', file=sys.stderr)
