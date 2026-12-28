# summary of the magnet tables: rank of the magnet by weight, the decisive features in the other people of the region, counterfactual on all people, control
import csv, sys, collections, statistics as st
f, unit = sys.argv[1], sys.argv[2]; R = list(csv.DictReader(open(f), delimiter="\t")); K = collections.OrderedDict()
for x in R: K.setdefault((x["test"], x.get("program", "SYNG")), []).append(x)
h = "candidates" if unit == "reads" else "paths"
print("test\tprogram\tmagnets\thaplotypes\tlowest 10% by weight\tseen/expected wrong on it\twrong elsewhere\tright\twrong calls\tright if expected\tright if left out\tright calls\twrong if expected\twrong if left out\tcontrol: right if expected\tright if left out\twrong if expected\twrong if left out")
for k, v in K.items():
    s = lambda c: sum(float(x[c]) for x in v if x[c] not in ("", "None")); q = lambda a: f"{s(a + "_" + unit) / max(1e-9, s(a + "_expected")):.2f}"
    rk = [int(x["rank_of_weight"]) / int(x[h]) for x in v if x["rank_of_weight"]]
    print(*k, len(v), int(s("haplotypes")), f"{sum(a <= .1 for a in rk)} of {len(rk)}", q("wrong_on_it"), q("wrong_elsewhere"), q("right"), *[int(s("decisive_" + c)) for c in ("wrong", "expected_right", "leftout_right", "right_calls", "expected_wrong", "leftout_wrong")], *[int(s("control_" + c)) for c in ("expected_right", "leftout_right", "expected_wrong", "leftout_wrong")], sep="\t")
