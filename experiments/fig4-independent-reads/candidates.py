#!/usr/bin/env python3
# Candidate strains for a Fig. 4b test with Illumina reads independent of the assembly.
# For every S. cerevisiae strain of scrap135-outgroups: ScRAP Supp. Table 1 source, the Illumina runs of the study that
# built the assembly (ScRAP PRJEB50706, Istace 2017 PRJEB14774), and the Illumina runs of the 1,011 Genomes project
# (Peter 2018, PRJEB13017) of the same strain, matched by the 3-letter code of the library name (BCM_<code>OSW_rN)
# or by the strain name in the sample title.
# Usage: candidates.py SUPP_TABLE1.tsv HAPLOTYPES.txt ENA_DIR > candidates.tsv
import sys, csv, re, collections
supp, haps, ena = sys.argv[1:4]
rows = list(csv.DictReader(open(supp), delimiter='\t'))
hap = collections.defaultdict(list)
for l in open(haps):
    s, h = l.strip().split('#'); hap[s].append(h)
def runs(f):
    return [r for r in csv.DictReader(open(f'{ena}/{f}'), delimiter='\t') if r['instrument_model'].startswith('Illumina')]
scrap, istace, p1011 = runs('prjeb50706.tsv'), runs('prjeb14774.tsv'), runs('prjeb13017.tsv')
def code_of(r):
    m = re.match(r'BCM_([A-Z]{3})OSW', r['library_name']); return m.group(1) if m else None
def fmt(rs, size):
    return ';'.join(f"{r['run_accession']}:{int(r['base_count'])/1e9:.2f}Gbp:{int(r['base_count'])/size:.0f}X" for r in rs) or 'none'
print('\t'.join(['strain', 'strain_name', 'panel_haplotypes', 'zygosity', 'ploidy', 'project', 'study', 'assembly_raw_data',
                 'assembly_study_illumina_runs', 'p1011_illumina_runs']))
seen = set()
n = collections.Counter()
for r in rows:
    s = r['standardized_name']
    if s not in hap or s in seen: continue
    seen.add(s)
    size = int(r['assembly_size'])
    code = s.split('_')[0]
    own = [x for x in scrap if x['sample_title'] == s] if 'This study' == r['study'] else \
          [x for x in istace if code_of(x) == code] if r['study'].startswith('Istace') else []
    name = r['strain_name']
    ind = [x for x in p1011 if code_of(x) == code] if len(code) == 3 and r['project'] != 'Public assemblies' else \
          [x for x in p1011 if re.search(rf'sample {re.escape(name)}$', x['sample_title'])]
    n[(r['project'], bool(ind))] += 1
    print('\t'.join([s, name, ','.join(f'{s}#{h}' for h in hap[s]), r['original_Zygosity'], r['ploidy'], r['project'], r['study'],
                     r['bioproject_accession_raw_data'], fmt(own, size), fmt(ind, size)]))
for k, v in sorted(n.items()): print(f'{k[0]}: 1011 run {"found" if k[1] else "not found"}: {v} strains', file=sys.stderr)
