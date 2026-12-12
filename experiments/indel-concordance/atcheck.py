#!/usr/bin/env python3
"""Check that every allele of a VCF spells the graph walk in its AT tag. Usage: atcheck.py GRAPH.gfa IN.vcf
For each record and allele i, the walk AT[i] (>ID or <ID steps) is spelled from the GFA segments. The allele must equal
the spelled walk, or be its suffix (povu prefixes mixed-type sites with the last base of the start node only).
Prints records checked, alleles equal, alleles that are a proper suffix, alleles that differ (with up to 10 examples)."""
import sys, re
gfa, vcf = sys.argv[1:3]
seg = {}
for l in open(gfa):
    if l[0] == 'S':
        f = l.rstrip('\n').split('\t'); seg[f[1]] = f[2].upper()
comp = str.maketrans('ACGTN', 'TGCAN')
def spell(w):
    return ''.join(seg[i] if o == '>' else seg[i].translate(comp)[::-1] for o, i in re.findall(r'([<>])([^<>]+)', w))
n = eq = suf = 0; bad = []
for l in open(vcf):
    if l[0] == '#': continue
    f = l.split('\t'); info = dict(x.split('=', 1) for x in f[7].split(';') if '=' in x)
    if 'AT' not in info: sys.exit(f'{vcf}: record at {f[1]} has no AT')
    al = [f[3]] + f[4].split(','); at = info['AT'].split(',')
    if len(al) != len(at): sys.exit(f'{vcf}: {len(al)} alleles and {len(at)} AT walks at {f[1]}')
    n += 1
    for a, w in zip(al, at):
        s = spell(w)
        if s == a.upper(): eq += 1
        elif s.endswith(a.upper()): suf += 1
        else: bad.append((f[1], a[:30], w[:60], s[:30]))
print(f'{vcf}: {n} records, alleles equal to their walk {eq}, proper suffix {suf}, different {len(bad)}')
for b in bad[:10]: print('  POS {} allele {} AT {} spells {}'.format(*b))
