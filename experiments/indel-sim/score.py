#!/usr/bin/env python3
"""Score one tool's per-haplotype calls against the simulated truth, per divergence group, and classify its gap pairs.
Usage: score.py TOOL TRUTHDIR CALLDIR EVALDIR HAP...
TRUTHDIR/HAP.vcf and CALLDIR/HAP.vcf: normalized haploid VCFs; EVALDIR/HAP: rtg vcfeval output (baseline truth, calls),
whose tp-baseline/fn hold truth records and tp/fp the call records. Group of a haplotype = its name without the digits.
Gap pair (as experiments/indel-concordance/classify.py, with the simulation as truth): a called indel with no true indel of
the same kind and size within W bp in the haplotype, and a called indel of the opposite kind within W bp in the haplotype.
Split: a = vcfeval TP (the haplotype sequence equals the truth, only the representation differs), b = vcfeval FP (wrong
sequence). truth_snv_cluster = the truth has 2 or more SNVs and no indel within W bp of it.
Prints one row per group and type (snv, indel): TP, FP, FN, precision, recall, then gap pair counts on the indel row."""
import sys, gzip, os, bisect, collections, re
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'indel-concordance'))
from compare import typ
tool, T, C, E, haps = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5:]; W = 10
def recs(p):
    out = []
    for l in (gzip.open(p, 'rt') if p.endswith('.gz') else open(p)):
        if l[0] != '#':
            f = l.split('\t', 6); out.append((int(f[1]), f[3].upper(), f[4].upper()))
    return sorted(out)
kind = lambda r, a: 'ins' if len(a) > len(r) else 'del' if len(a) < len(r) else 'sub'
def near(rs, pos, pred):
    i = bisect.bisect_left(rs, (pos - W,)); n = 0
    while i < len(rs) and rs[i][0] <= pos + W:
        n += pred(*rs[i]); i += 1
    return n
cnt = collections.defaultdict(collections.Counter)
for h in haps:
    g = re.sub(r'\d+$', '', h.split('#')[0])
    tr, ca = recs(f'{T}/{h}.vcf'), recs(f'{C}/{h}.vcf')
    ev = {p: set(recs(f'{E}/{h}/{p}.vcf.gz')) for p in ('tp-baseline', 'fn', 'tp', 'fp')}
    for part, src in (('tp-baseline', tr), ('fn', tr), ('tp', ca), ('fp', ca)):
        for k in ev[part]:
            cnt[(g, typ(k[1], k[2])[0])][part] += 1
    for k in ca:
        if not any(k in ev[p] for p in ('tp', 'fp')): cnt[(g, typ(k[1], k[2])[0])]['call_not_evaluated'] += 1
    for k in tr:
        if not any(k in ev[p] for p in ('tp-baseline', 'fn')): cnt[(g, typ(k[1], k[2])[0])]['truth_not_evaluated'] += 1
    for pos, r, a in ca:
        kd, n = kind(r, a), abs(len(a) - len(r))
        if kd == 'sub': continue
        c = cnt[(g, 'indel')]; c['indel_records'] += 1
        if near(tr, pos, lambda q, rr, aa: kind(rr, aa) == kd and abs(len(aa) - len(rr)) == n): c['same_true_indel_within_10'] += 1; continue
        if not near(ca, pos, lambda q, rr, aa: kind(rr, aa) == ('del' if kd == 'ins' else 'ins')): continue
        c['gap_pair'] += 1
        k = (pos, r, a); c['gap_pair_a_same_seq' if k in ev['tp'] else 'gap_pair_b_wrong_seq' if k in ev['fp'] else 'gap_pair_not_evaluated'] += 1
        if near(tr, pos, lambda q, rr, aa: kind(rr, aa) == 'sub') >= 2 and not near(tr, pos, lambda q, rr, aa: kind(rr, aa) != 'sub'):
            c['gap_pair_truth_snv_cluster'] += 1
        if near(tr, pos, lambda q, rr, aa: kind(rr, aa) != 'sub'): c['gap_pair_truth_indel_within_10'] += 1
cols = ['gap_pair', 'gap_pair_a_same_seq', 'gap_pair_b_wrong_seq', 'gap_pair_not_evaluated', 'gap_pair_truth_snv_cluster', 'gap_pair_truth_indel_within_10']
print('tool\tgroup\ttype\ttruth_tp\tcall_tp\tfp\tfn\tprecision\trecall\tcall_not_evaluated\ttruth_not_evaluated\tindel_records\tsame_true_indel_within_10\t' + '\t'.join(cols))
for g in sorted({g for g, _ in cnt}, key=['cer', 'mid', 'par'].index):
    for t in ('snv', 'indel', 'other'):
        c = cnt[(g, t)]
        if not sum(c.values()): continue
        pr = c['tp'] / (c['tp'] + c['fp']) if c['tp'] + c['fp'] else 0
        rc = c['tp-baseline'] / (c['tp-baseline'] + c['fn']) if c['tp-baseline'] + c['fn'] else 0
        extra = [c['indel_records'], c['same_true_indel_within_10']] + [c[k] for k in cols] if t == 'indel' else [''] * (2 + len(cols))
        print('\t'.join(map(str, [tool, g, t, c['tp-baseline'], c['tp'], c['fp'], c['fn'], f'{pr:.4f}', f'{rc:.4f}', c['call_not_evaluated'], c['truth_not_evaluated']] + extra)))
