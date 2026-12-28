# every scored call of the six 30X tests and five programs, read once, without HG00514 (the HGSVC withdrew its assembly)
# rows[test][program][(person,region)] = (gene, pred_1, pred_2, true_1, true_2, QV_1, QV_2, status); best[test][(person,region)] = [(true, best panel sequence, QV_best)] for the new people
import csv, collections, glob, os, pickle, sys
D0 = "/mnt/nvme3n1/guarracino/impg-paper/yeast235/ci-tmp/rescore/new/"
exec(open(D0 + "where.py").read().split("t=sys.argv[1]")[0])
SIX = ("cmrg-hprc", "cmrg-hgsvc", "cmrg-new", "sv-hgsvc", "sv-hprc", "sv-new"); PROG = ("SYNG", "FastGA", "wfmash", "COSIGT", "Locityper"); OUT = {"HG00514"}
PANEL = {"cmrg-new": "cmrg-hgsvc", "sv-new": "sv-hprc"}   # panel of the new people
PK = D0 + "why-magnets/calls.pkl"
def build():
    rows = {}; best = {}
    for t in SIX:
        S = collections.defaultdict(dict)
        for g in T[t] + ([SY[t]] if t in SY else []):
            if g == SY.get(t): S.pop("SYNG", None)
            for f in sorted(glob.glob(g)):
                for r in csv.DictReader(open(f), delimiter="\t"):
                    n = nm(r["method"])
                    if not n or r["sample"] in rel.get(t, ()) or r["sample"] in OUT or r["true_1"] in ("", "NA") or r["true_2"] in ("", "NA"): continue
                    S[n][r["sample"], r["region"]] = (r["gene"], r["pred_1"], r["pred_2"], r["true_1"], r["true_2"], float(r["QV_1"]) if r["QV_1"] not in ("", "NA") else None, float(r["QV_2"]) if r["QV_2"] not in ("", "NA") else None, r["status"])
        rows[t] = dict(S)
        if t.endswith("new"):
            b = collections.defaultdict(list)
            for r in csv.DictReader(open(D0 + f"{t}.best.tsv"), delimiter="\t"):
                if r["status"] == "ok" and r["sample"] not in rel.get(t, ()) and r["sample"] not in OUT: b[r["sample"], r["region"]].append((r["true"], r["best"], float(r["QV_best"])))
            best[t] = dict(b)
    return rows, best
def load():
    return pickle.load(open(PK, "rb"))
if __name__ == "__main__":
    x = build(); pickle.dump(x, open(PK + ".tmp", "wb")); os.rename(PK + ".tmp", PK); rows, best = x
    for t in SIX:
        for p in PROG:
            v = rows[t].get(p, {}); st = collections.Counter(x[7] for x in v.values()); ok = [x for x in v.values() if x[7] == "ok"]
            print(t, p, "people", len({k[0] for k in v}), "sample-regions", len(v), "ok", len(ok), "good haplotypes", sum((x[5] > 33) + (x[6] > 33) for x in ok), "wrong haplotypes (QV <= 33)", sum((x[5] <= 33) + (x[6] <= 33) for x in ok), "wrong sample-regions", sum(min(x[5], x[6]) <= 33 for x in ok), "| other status", {k: n for k, n in st.items() if k != "ok"})
        if t in best: b = best[t]; print("   best", len(b), "with two", sum(len(x) == 2 for x in b.values()), "haplotypes over 33", sum(y[2] > 33 for x in b.values() for y in x))
