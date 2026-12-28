# the four regions: class of every wrong person per program and test, and the counterfactual on the decisive features in all people (four.syng, four.graph and four.loc, made with ALLWRONG=1)
import csv, collections
R4 = {"chr9_128702503_128720916": "PKN3", "chr11_627187_643988": "DRD4", "chr16_46689018_46699019": "ORC6", "chr16_81081641_81096825": "GCSH"}; C = collections.defaultdict(dict); M = {}
for f in ("four.syng", "four.graph"):
    for x in csv.DictReader(open(f + ".hap.tsv"), delimiter="\t"): C[R4[x["region"]], x["test"], x.get("program", "SYNG")][x["person"]] = x["class"]
    for x in csv.DictReader(open(f + ".mag.tsv"), delimiter="\t"): M[R4[x["region"]], x["test"], x.get("program", "SYNG")] = x
LC = collections.defaultdict(dict)
for x in csv.DictReader(open("four.loc.hap.tsv"), delimiter="\t"): LC[R4[x["region"]], x["test"]][x["person"]] = "a right pair is in the last stage, within 1 sd of the call" if x["right_pair_among_them"] == "1" and float(x["in_sd"]) <= 1 else "a right pair is in the last stage, over 1 sd below the call" if x["right_pair_among_them"] == "1" else "no right pair in the last stage"
o = open("four.tsv", "w"); H = ("gene", "test", "program", "wrong_people", "classes", "decisive_features", "seen_over_expected_wrong", "seen_over_expected_right", "wrong_right_if_expected", "wrong_right_if_left_out", "right_people", "right_wrong_if_expected", "right_wrong_if_left_out", "control_wrong_right_if_expected", "control_wrong_right_if_left_out", "control_right_wrong_if_expected", "control_right_wrong_if_left_out"); print(*H, sep="\t", file=o)
for g in ("PKN3", "DRD4", "ORC6", "GCSH"):
    for p in ("SYNG", "FastGA", "wfmash", "COSIGT"):
        for t in ("cmrg-hprc", "cmrg-hgsvc", "cmrg-new"):
            if (g, t, p) not in C: continue
            c = collections.Counter(C[g, t, p].values()); m = M[g, t, p]; u = "reads" if p == "SYNG" else "bases"; q = lambda a: f"{float(m[f'{a}_{u}']) / float(m[f'{a}_expected']):.2f}" if float(m[f"{a}_expected"]) else "none"
            r = (g, t, p, len(C[g, t, p]), "; ".join(f"{k} {v}" for k, v in c.most_common()), m["decisive"], q("wrong_on_it"), q("right"), m["decisive_expected_right"], m["decisive_leftout_right"], m["decisive_right_calls"], m["decisive_expected_wrong"], m["decisive_leftout_wrong"], *[m["control_" + k] for k in ("expected_right", "leftout_right", "expected_wrong", "leftout_wrong")]); print(*r, sep="\t", file=o); print(*r, sep=" | ")
    for t in ("cmrg-hprc", "cmrg-hgsvc", "cmrg-new"):
        if (g, t) in LC: r = (g, t, "Locityper", len(LC[g, t]), "; ".join(f"{k} {v}" for k, v in collections.Counter(LC[g, t].values()).most_common()), *[""] * 12); print(*r, sep="\t", file=o); print(*r[:5], sep=" | ")
