# For the named paths of a GFA, list the runs where the spelled sequence differs from the FASTA (position, length,
# whether the run equals the reverse complement of the expected bases), with the steps that cover each run.
# Usage: pathdiff.py GRAPH.gfa SEQUENCES.fa PATH...
import re, sys
gfa, fa, names = sys.argv[1], sys.argv[2], set(sys.argv[3:])
seqs, name, buf = {}, None, []
for line in open(fa):
    if line.startswith('>'):
        if name: seqs[name] = ''.join(buf).upper()
        name, buf = line[1:].split()[0], []
    else: buf.append(line.strip())
if name: seqs[name] = ''.join(buf).upper()
comp = str.maketrans('ACGTN', 'TGCAN')
seg, paths = {}, {}
for line in open(gfa):
    f = line.rstrip('\n').split('\t')
    if f[0] == 'S': seg[f[1]] = f[2].upper()
    elif f[0] == 'P' and f[1] in names: paths[f[1]] = f[2].split(',')
for pname, steps in paths.items():
    m = re.match(r'^(.*):(\d+)-(\d+)$', pname); want = seqs[m.group(1)][int(m.group(2)):int(m.group(3))]
    parts, pos, starts = [], 0, []
    for st in steps:
        s = seg[st[:-1]] if st[-1] == '+' else seg[st[:-1]][::-1].translate(comp)
        starts.append(pos); parts.append(s); pos += len(s)
    spelled = ''.join(parts)
    diff = [i for i in range(min(len(spelled), len(want))) if spelled[i] != want[i]]
    runs = []
    for i in diff:
        if runs and i <= runs[-1][1] + 50: runs[-1][1] = i
        else: runs.append([i, i])
    print(f"{pname}: {len(diff)} differing bp in {len(runs)} runs, {len(steps)} steps")
    import bisect
    for a, b in runs[:8]:
        rc = spelled[a:b+1] == want[a:b+1][::-1].translate(comp)
        k0, k1 = bisect.bisect_right(starts, a) - 1, bisect.bisect_right(starts, b) - 1
        print(f"  run {a}-{b+1} ({b+1-a} bp) reverse-complement {rc} steps {k0}-{k1}: {','.join(steps[max(0,k0-1):k1+2][:12])}")
        print(f"    spelled {spelled[a:a+40]}\n    wanted  {want[a:a+40]}")
