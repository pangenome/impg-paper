#!/usr/bin/env python3
"""Call PHRs with the 2026 window rule from `impg untangle` output.

The 2026 caller (phrs/scripts/phr-detection/find-multichr-regions-incremental.py)
runs one direct `impg query` per 5 kb window, from each telomere inward, and
counts the BED lines of each chromosome (the window itself is one line of its
own chromosome). A window passes when at least --min-diff-chrs chromosomes have
at least --min-count lines; the scan stops after --min-consecutive-stop
consecutive failing windows; the PHR runs from the sequence end to the last
passing window, failing windows in between included.

This script applies the same rule to one `impg untangle` run with fixed windows
and every target interval reported:

  impg untangle -a ... -w 5000 -n 0 -j 0 --min-result-identity 0.95 -l 3000 \\
      --cut-points-output cuts.tsv > untangle.bedpe

An untangle target interval is what `impg query -d 0` prints as one BED line:
the records of one target sequence that pass the identity and length filters,
merged when they overlap or touch, on either strand. Windows are anchored at
position 0 as in the 2026 caller (a q-arm scan starts at the last full window of
the sequence, also when the sequence is longer than --max).
Sequence lengths and the list of sequences come from the cut points file.

Chromosome and arm of a sequence: --chromosome-map (sequence, chromosome,
parm|qarm), or the naming convention of the 2026 caller (<contig>_chrN_parm or
<contig>_chrN_qarm; targets without a chromosome are ignored, as there).

Output: the 2026 caller's TSV (seq, arm, self_chr, region_start, region_end,
chrs_involved, arms_involved), sorted by sequence name.
"""
import argparse
import sys
import time
from collections import defaultdict


def log(msg):
    print(f"[phr_count {time.strftime('%Y-%m-%d %H:%M:%S %Z')}] {msg}", file=sys.stderr, flush=True)


def strip_pansn(name):
    return name.split('#')[-1] if '#' in name else name


# The next three functions copy the naming rules of the 2026 caller.
def self_chr_from_name(name):
    parts = name.rsplit('_', 2)
    if len(parts) >= 3 and parts[-1] in ('parm', 'qarm') and parts[-2].startswith('chr'):
        return parts[-2]
    for p in strip_pansn(name).split('_'):
        if p.startswith('chr'):
            return p
    return None


def arm_from_name(name):
    if '_parm' in name:
        return 'parm'
    if '_qarm' in name:
        return 'qarm'
    return None


def target_chr_and_chrarm(name):
    """(chromosome, chromosome+arm) of a target, as the 2026 caller counts it."""
    chrom = None
    t = name.rsplit('_', 2)
    if len(t) >= 3 and t[-1].split(':')[0] in ('parm', 'qarm') and t[-2].startswith('chr'):
        chrom = t[-2]
    else:
        for p in strip_pansn(name).split('_'):
            if p.startswith('chr'):
                chrom = p
                break
    chrarm = None
    if len(t) >= 3:
        arm_part, chr_part = t[-1].split(':')[0], t[-2]
        if arm_part in ('parm', 'qarm') and chr_part.startswith('chr'):
            chrarm = chr_part + ('p' if arm_part == 'parm' else 'q')
    if chrarm is None:
        c = a = None
        for p in strip_pansn(name).split('_'):
            if p.startswith('chr'):
                c = p
            bare = p.split(':')[0]
            if bare == 'parm':
                a = 'p'
            elif bare == 'qarm':
                a = 'q'
        chrarm = f"{c}{a}" if c and a else c
    return chrom, chrarm


def chr_sort_key(x):
    return (len(x), x)


def read_chromosome_map(path):
    m = {}
    with open(path) as f:
        for i, line in enumerate(f, 1):
            line = line.rstrip('\n\r')
            if not line or line.startswith('#'):
                continue
            fields = line.split('\t')
            if len(fields) != 3 or fields[2] not in ('parm', 'qarm'):
                sys.exit(f"ERROR: {path} line {i}: expected sequence<TAB>chromosome<TAB>parm|qarm, found '{line}'")
            if fields[0] in m:
                sys.exit(f"ERROR: {path} line {i}: sequence {fields[0]} listed twice")
            m[fields[0]] = (fields[1], fields[2])
    log(f"chromosome map {path}: {len(m)} sequences")
    return m


def read_cut_points(path):
    cuts = defaultdict(list)
    with open(path) as f:
        for i, line in enumerate(f, 1):
            if line.startswith('#') or not line.strip():
                continue
            fields = line.rstrip('\n\r').split('\t')
            if len(fields) != 2:
                sys.exit(f"ERROR: {path} line {i}: expected sequence<TAB>position")
            cuts[fields[0]].append(int(fields[1]))
    return {k: sorted(v) for k, v in cuts.items()}


def read_bedpe(path):
    """{(query, start, end): [(target, tstart, tend, rank)]}"""
    hits = defaultdict(list)
    n = 0
    with open(path) as f:
        header = f.readline().rstrip('\n').split('\t')
        if header[:10] != ['#query.name', 'query.start', 'query.end', 'ref.name', 'ref.start', 'ref.end',
                           'score', 'inv', 'self.cov', 'nth.best']:
            sys.exit(f"ERROR: {path} does not start with the impg untangle BEDPE header")
        for line in f:
            x = line.rstrip('\n').split('\t')
            hits[(x[0], int(x[1]), int(x[2]))].append((x[3], int(x[4]), int(x[5]), int(x[9])))
            n += 1
    for seg, rows in hits.items():
        ranks = sorted(r[3] for r in rows)
        if ranks != list(range(1, len(rows) + 1)):
            sys.exit(f"ERROR: segment {seg} has ranks {ranks}: run impg untangle with -n 0 -j 0")
    log(f"BEDPE {path}: {n} target intervals over {len(hits)} segments")
    return hits


def merged_count(intervals):
    """Number of intervals after merging those that overlap or touch."""
    n, end = 0, None
    for s, e in sorted(intervals):
        if end is None or s > end:
            n += 1
            end = e
        else:
            end = max(end, e)
    return n


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--bedpe', required=True, help='impg untangle BEDPE (-w WINDOW -n 0 -j 0)')
    ap.add_argument('--cut-points', required=True, help='impg untangle --cut-points-output of the same run')
    ap.add_argument('--window', type=int, default=5000, help='window size, the untangle -w (default: 5000)')
    ap.add_argument('--max', type=int, default=500000, help='scan at most this far from the sequence end (default: 500000)')
    ap.add_argument('--min-count', type=int, default=5, help='hits for a chromosome to count (default: 5)')
    ap.add_argument('--min-diff-chrs', type=int, default=2, help='chromosomes for a window to pass (default: 2)')
    ap.add_argument('--min-consecutive-stop', type=int, default=4, help='failing windows that stop a scan (default: 4)')
    ap.add_argument('--require-own-chromosome', action='store_true',
                    help="also require the sequence's own chromosome among the counted ones "
                         "(the 2026 paper text says so; the 2026 caller does not check it)")
    ap.add_argument('--chromosome-map', help='TSV: sequence, chromosome, parm|qarm (default: names)')
    ap.add_argument('--per-window-output', help='write the 2026 caller per-window TSV here')
    a = ap.parse_args()
    log(f"start: {vars(a)}")
    for k in ('window', 'max', 'min_count', 'min_diff_chrs', 'min_consecutive_stop'):
        if getattr(a, k) <= 0:
            sys.exit(f"ERROR: --{k.replace('_', '-')} must be positive")

    cmap = read_chromosome_map(a.chromosome_map) if a.chromosome_map else None

    def chrom_arm(name):
        if cmap is None:
            return self_chr_from_name(name), arm_from_name(name)
        if name not in cmap:
            sys.exit(f"ERROR: sequence {name} is not in --chromosome-map")
        return cmap[name]

    def target_labels(name):
        if cmap is None:
            return target_chr_and_chrarm(name)
        c, arm = chrom_arm(name)
        return c, c + arm[0]

    cuts = read_cut_points(a.cut_points)
    hits = read_bedpe(a.bedpe)
    lengths = {}
    for seq, points in cuts.items():
        length = points[-1]
        grid = list(range(0, length, a.window)) + [length]
        if points != grid:
            sys.exit(f"ERROR: {seq}: cut points are not {a.window} bp windows from 0 (run impg untangle -w {a.window} -m 0)")
        lengths[seq] = length
    unknown = {q for q, _, _ in hits} - set(lengths)
    if unknown:
        sys.exit(f"ERROR: {len(unknown)} BEDPE queries have no cut points, e.g. {sorted(unknown)[:3]}")
    log(f"cut points: {len(lengths)} sequences of {min(lengths.values())}-{max(lengths.values())} bp")

    results, window_rows = [], []
    skipped_name = skipped_short = ignored_targets = 0
    queried = 0
    for seq in sorted(lengths):
        self_chr, arm = chrom_arm(seq)
        if not self_chr or not arm:
            skipped_name += 1
            continue
        seq_max = min(a.max, lengths[seq])
        if seq_max < a.window:
            skipped_short += 1
            continue
        windows = [(i * a.window, i * a.window + a.window) for i in range(lengths[seq] // a.window)]
        if arm == 'qarm':
            windows.reverse()
        windows = windows[:seq_max // a.window]
        region, pending, chrs_all, arms_all, fails = [], [], set(), set(), 0
        for start, end in windows:
            queried += 1
            chr_counts, arm_counts = defaultdict(int), defaultdict(int)
            rows = hits.get((seq, start, end), [])
            own = [(start, end)] + [(ts, te) for t, ts, te, _ in rows if t == seq]
            per_target = [(seq, merged_count(own))] + [(t, 1) for t, _, _, _ in rows if t != seq]
            for t, n in per_target:
                c, ca = target_labels(t)
                if c is None:
                    ignored_targets += n
                    continue
                chr_counts[c] += n
                if ca:
                    arm_counts[ca] += n
            chrs = {c for c, n in chr_counts.items() if n >= a.min_count}
            arms = {c for c, n in arm_counts.items() if n >= a.min_count}
            passes = len(chrs) >= a.min_diff_chrs and (not a.require_own_chromosome or self_chr in chrs)
            if a.per_window_output:
                window_rows.append((seq, arm, self_chr, start, end,
                                    start if arm == 'parm' else lengths[seq] - end, len(chrs), len(arms),
                                    ','.join(sorted(chrs, key=chr_sort_key)) or '.',
                                    ','.join(sorted(arms, key=chr_sort_key)) or '.', passes))
            w = {'start': start, 'end': end, 'chrs': chrs, 'arms': arms}
            if passes:
                for pw in pending + [w]:
                    chrs_all |= pw['chrs']
                    arms_all |= pw['arms']
                region += pending + [w]
                pending, fails = [], 0
            else:
                fails += 1
                pending.append(w)
                if fails >= a.min_consecutive_stop:
                    break
        if region:
            lo, hi = (region[0], region[-1]) if arm == 'parm' else (region[-1], region[0])
            results.append((seq, arm, self_chr, lo['start'], hi['end'],
                            ','.join(sorted(chrs_all, key=chr_sort_key)),
                            ','.join(sorted(arms_all, key=chr_sort_key))))
        else:
            results.append((seq, arm, self_chr, '.', '.', '.', '.'))

    print("seq\tarm\tself_chr\tregion_start\tregion_end\tchrs_involved\tarms_involved")
    for r in results:
        print('\t'.join(map(str, r)))
    if a.per_window_output:
        with open(a.per_window_output, 'w') as f:
            f.write("seq\tarm\tself_chr\twindow_start\twindow_end\tdist_from_telomere\tn_chrs\tn_arms\t"
                    "chrs_involved\tarms_involved\tpasses_threshold\n")
            for r in window_rows:
                f.write('\t'.join(map(str, r)) + '\n')
    log(f"end: {len(results)} sequences scanned ({sum(r[3] != '.' for r in results)} with a PHR), "
        f"{queried} windows evaluated; skipped {skipped_name} sequences without chromosome/arm in the name, "
        f"{skipped_short} shorter than --window; {ignored_targets} hits on targets without a chromosome ignored")


if __name__ == '__main__':
    main()
