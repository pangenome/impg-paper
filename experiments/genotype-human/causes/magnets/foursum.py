# the four regions, graph programs: who wins with error-free reads of the person's own two sequences (four.ideal: people of the panel, four.perfect: new people), and which real reads lie on the extra nodes of the called pair (four.origin)
import csv, collections, statistics as st
R4 = {"chr9_128702503_128720916": "PKN3", "chr11_627187_643988": "DRD4", "chr16_46689018_46699019": "ORC6", "chr16_81081641_81096825": "GCSH"}; rd = lambda f: list(csv.DictReader(open(f), delimiter="\t")); G = collections.defaultdict(lambda: collections.defaultdict(dict)); new = collections.defaultdict(dict)
for x in rd("four.ideal.tsv"): G[R4[x["region"]], x["program"], x["test"]][{"on the magnet": "wrong"}.get(x["real_call"], x["real_call"])][x["person"]] = (x["right_call_with_ideal_reads"], x["same_call"], x["extra_nodes_real_reads"], x["extra_with_ideal_reads_too"])
for x in rd("four.perfect.tsv"): G[R4[x["region"]], x["program"], x["test"]]["wrong"][x["person"]] = (x["right_call_with_perfect_reads"], x["same_wrong_call"], x["extra_nodes_only_magnet"], x["extra_with_perfect_reads_too"])
O = collections.defaultdict(list)
for x in rd("four.origin.tsv"):
    if x["extra_nodes"] != "0": O[R4[x["region"]], x["program"], x["test"]].append(x)
c = ("bases_in_the_own_sequences", "only_in_other_panel_sequences", "in_none_of_them", "mapping_quality_0", "mate_elsewhere", "two_or_more_edits", "clipped"); I = lambda L, i: sum(int(y[i] or 0) for y in L)
o = open("four.clean.tsv", "w"); H = ("gene", "program", "test", "wrong_people_not_ties", "error_free_right_call", "error_free_same_call", "extra_nodes", "extra_with_error_free_reads_too", "ties", "ties_error_free_right_call", "right_people_tested", "error_free_stay_right", "people_with_extra_nodes", *[f"{a}_{b}" for b in c for a in ("extra", "all_reads")])
for f in (o, None): print(*H, sep="\t", file=f)
for k in sorted(G, key=lambda k: (list(R4.values()).index(k[0]), k[1], k[2])):
    w, t, r = (list(G[k][a].values()) for a in ("wrong", "tie", "right")); L = O[k]; m = lambda n: (lambda v: f"{st.median(v):.2f}" if v else "")([float(x[n]) for x in L if x[n]]); row = (*k, len(w), I(w, 0), I(w, 1), I(w, 2), I(w, 3), len(t), I(t, 0), len(r), I(r, 0), len(L), *[m(a + b) for b in c for a in ("", "all_")])
    for f in (o, None): print(*row, sep="\t", file=f)
