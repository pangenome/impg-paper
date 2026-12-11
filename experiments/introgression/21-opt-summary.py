#!/usr/bin/env python3
"""Join the grid files of 19-opt-grid-run.sh (one per panel and untangle configuration) into one table, and print the number we tune.
The number: tune_found (D'Angiolo 2020 segments found in AHL#0 or AIE#0, of 114) of the best configuration among those with
tune_false_int_bp <= 40,000 (interior bp outside the known segments, both haplotypes); ties: fewer tune_false_int_bp, then higher
tune_bp_recall. Holdout columns (hold_*, ais_*, end_*, y12_*) are never used to choose.
Usage: 21-opt-summary.py GRID_DIR OUT_DIR [PREFIX]   (PREFIX: grid file prefix, default none; grid. for 20-opt-targeted.sh, whose
files grid.PANEL.ALIGNER.UNTANGLE.tsv get untangle = ALIGNER.UNTANGLE)
Writes OUT_DIR/grid.tsv (every configuration, every column), pareto.tune.tsv and pareto.hold.tsv (configurations not beaten on
found and interior false bp), one_knob.tsv (each knob changed alone from the baseline and from the tuned best)."""
import collections, glob, os, sys, time

KEYS = ["untangle", "mode", "metric", "scref", "mind", "margin", "bridge", "minlen"]
BASE = dict(untangle="w1k", mode="all", metric="jaccard", scref="best", mind="none", margin="0.1", bridge="5000", minlen="10000")
CAP = 40000


def log(m):
    print("[%s] %s" % (time.strftime("%F %T %Z"), m), file=sys.stderr, flush=True)


def pareto(rows, f, b):
    """Rows not dominated: no other row has f >= and b <= with one strict."""
    best = sorted(rows, key=lambda r: (-r[f], r[b]))
    out, lowest = [], None
    for r in best:
        if lowest is None or r[b] < lowest:
            out.append(r)
            lowest = r[b]
    return out


def main():
    gdir, odir = sys.argv[1], sys.argv[2]
    prefix = sys.argv[3] if len(sys.argv) > 3 else ""
    os.makedirs(odir, exist_ok=True)
    data = collections.OrderedDict()
    cols = list(KEYS)
    files = sorted(glob.glob("%s/%s*.tsv" % (gdir, prefix)))
    log("%d grid files in %s" % (len(files), gdir))
    for f in files:
        lines = open(f).read().split("\n")
        h = lines[0].split("\t")
        if h[:len(KEYS)] != KEYS:
            raise SystemExit("%s: unexpected header %s" % (f, h[:len(KEYS)]))
        name = os.path.basename(f)[len(prefix):-4]
        n = 0
        for l in lines[1:]:
            if not l:
                continue
            v = l.split("\t")
            if prefix:  # targeted: grid.PANEL.ALIGNER.UNTANGLE.tsv, the aligner goes into the untangle column
                v[0] = name.split(".", 1)[1]
            k = tuple(v[:len(KEYS)])
            d = data.setdefault(k, dict(zip(KEYS, k)))
            for c, x in zip(h[len(KEYS):], v[len(KEYS):]):
                if c in d and d[c] != x:
                    raise SystemExit("%s: column %s given twice with different values for %s" % (f, c, k))
                d[c] = x
            n += 1
        cols += [c for c in h[len(KEYS):] if c not in cols]
        log("%s (%s): %d configurations" % (f, name, n))
    rows = list(data.values())
    missing = [(r["untangle"], c) for r in rows for c in cols if c not in r]
    if missing:
        raise SystemExit("%d missing values, first %s" % (len(missing), missing[:5]))
    for r in rows:
        for c in cols[len(KEYS):]:
            r[c] = float(r[c]) if "." in r[c] else int(r[c])
    with open(odir + "/grid.tsv", "w") as out:
        out.write("\t".join(cols) + "\n")
        for r in rows:
            out.write("\t".join(str(r[c]) for c in cols) + "\n")
    log("grid: %d configurations x %d columns" % (len(rows), len(cols)))
    ok = [r for r in rows if r["tune_false_int_bp"] <= CAP]
    best = sorted(ok, key=lambda r: (-r["tune_found"], r["tune_false_int_bp"], -r["tune_bp_recall"]))[0]
    base = data[tuple(BASE[k] for k in KEYS)] if tuple(BASE[k] for k in KEYS) in data else None
    for name, f, b in (("tune", "tune_found", "tune_false_int_bp"), ("hold", "hold_found", "hold_false_int_bp")):
        pf = pareto(rows, f, b)
        with open("%s/pareto.%s.tsv" % (odir, name), "w") as out:
            out.write("\t".join(cols) + "\n")
            for r in pf:
                out.write("\t".join(str(r[c]) for c in cols) + "\n")
        log("pareto %s: %d configurations" % (name, len(pf)))
    with open(odir + "/one_knob.tsv", "w") as out:
        out.write("from\tknob\tvalue\t" + "\t".join(cols) + "\n")
        for fname, start in (("baseline", base), ("tuned_best", best)):
            if start is None:
                continue
            for k in KEYS:
                for v in sorted({r[k] for r in rows}):
                    key = tuple(v if kk == k else start[kk] for kk in KEYS)
                    if key in data:
                        out.write("%s\t%s\t%s\t" % (fname, k, v) + "\t".join(str(data[key][c]) for c in cols) + "\n")
    for name, r in (("baseline", base), ("tuned best", best)):
        if r:
            log("%s: %s | %s" % (name, " ".join("%s=%s" % (k, r[k]) for k in KEYS), " ".join("%s=%s" % (c, r[c]) for c in cols[len(KEYS):])))
    print("tune_found %d of 114 (tune_false_int_bp %d <= %d), configuration %s" % (best["tune_found"], best["tune_false_int_bp"], CAP, " ".join(best[k] for k in KEYS)))


main()
