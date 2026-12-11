#!/usr/bin/env python3
"""Two-pass exclusion: drop the BEDPE rows whose target is a S. cerevisiae haplotype that was itself called as a donor segment (any donor
species) over that target interval in the previous pass, then re-rank each window (score as printed, then target name, start, end,
strand; nth.best rewritten), so that a S. cerevisiae strain that carries the same introgression no longer hides it.
Usage: 26-twopass.py IN_UNTANGLE_DIR CALLS_DIR LABEL SPECIES_TSV OUT_UNTANGLE_DIR
CALLS_DIR/segments.LABEL.QUERY.tsv: introgression_call.py output of the previous pass, for every S. cerevisiae haplotype."""
import bisect, collections, os, sys, time

ind, calls, label, spf, outd = sys.argv[1:6]


def log(m):
    print("[%s] %s" % (time.strftime("%F %T %Z"), m), file=sys.stderr, flush=True)


sp = dict(l.rstrip("\n").split("\t") for l in open(spf))
sc = [h for h, s in sp.items() if s == "Saccharomyces cerevisiae"]
called = collections.defaultdict(list)  # contig -> sorted (start, end)
for h in sc:
    p = "%s/segments.%s.%s.tsv" % (calls, label, h.replace("#", "-"))
    n = 0
    for l in open(p):
        f = l.rstrip("\n").split("\t")
        if f[0] == "query" or f[11] != "yes":
            continue
        called[f[0]].append((int(f[1]), int(f[2])))
        n += 1
    log("%s: %d kept donor segments in the previous pass" % (h, n))
for c in called:
    called[c].sort()
starts = {c: [a for a, b in v] for c, v in called.items()}


def hit(c, a, b):
    v = called.get(c)
    if not v:
        return False
    i = bisect.bisect_left(starts[c], b)
    return any(v[j][1] > a for j in range(max(0, i - 50), i))


os.makedirs(outd, exist_ok=True)
for h in sc:
    q = h.replace("#", "-")
    rows = dropped = 0
    win = collections.OrderedDict()
    header = None
    for l in open("%s/%s.bedpe" % (ind, q)):
        if l.startswith("#"):
            header = l
            continue
        f = l.rstrip("\n").split("\t")
        rows += 1
        th = "#".join(f[3].split("#")[:2])
        if sp.get(th) == "Saccharomyces cerevisiae" and hit(f[3], int(f[4]), int(f[5])):
            dropped += 1
            continue
        win.setdefault((f[0], f[1], f[2]), []).append(f)
    with open("%s/%s.bedpe" % (outd, q), "w") as out:
        out.write(header)
        for k, fs in win.items():
            fs.sort(key=lambda f: (-float(f[6]), f[3], int(f[4]), int(f[5]), f[7]))
            for i, f in enumerate(fs):
                f[9] = str(i + 1)
                out.write("\t".join(f) + "\n")
    log("%s: %d rows, %d dropped (target S. cerevisiae interval called as donor in the previous pass), %d windows kept" % (h, rows, dropped, len(win)))
