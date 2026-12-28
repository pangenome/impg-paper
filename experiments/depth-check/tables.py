#!/usr/bin/env python3
"""The tables of the README, from the files in results/. Usage: tables.py RESULTS_DIR"""
import sys, collections, gzip, os
D = sys.argv[1]; C = ("47", "24-46", "5-23", "1-4")
rd = lambda f: [dict(zip(h, l.rstrip("\n").split("\t"))) for q in [f"{D}/{f}"] for ls in [(open(q) if os.path.exists(q) else gzip.open(q + ".gz", "rt")).read().splitlines()] for h in [ls[0].split("\t")] for l in ls[1:]]
name = {"paper": "impg depth, old command of the paper", "nomerge": "impg depth, `--merge-tolerance 0`", "ext": "our count, same alignments, extents", "col": "our count, same alignments, aligned columns",
        "region": "impg depth, region mode (`-b`)", "region.unfiltered": "impg depth, region mode, FastGA without the filter"}
for k, v in {"raw": "FastGA without the filter", "only1to1": "FastGA, only the 1:1 step", "onlyscaffold": "FastGA, only the scaffold step", **{x: f"minimap2 `{x}`" for x in ("asm20", "sens", "all.asm20", "all.sens")}}.items():
    name[k] = v + ", aligned columns"; name[k + ".ext"] = v + ", extents"
def table(title, head, rows):
    print(f"\n### {title}\n\n| " + " | ".join(head) + " |\n|" + "---|" * len(head)); [print("| " + " | ".join(map(str, r)) + " |") for r in rows]
n = lambda x: f"{round(x):,}"
p = lambda x, t: f"{100 * x / t:.2f}%"

num = collections.defaultdict(collections.Counter)
for r in rd("numbers.tsv"):
    k, d, top = (r["view"], r["set"]), int(r["samples"]), {"cerevisiae": 42, "near": 45}.get(r["view"], 47)
    num[k][C[0] if d == top else C[1] if 2 * d > top else C[2] if 10 * d > top else C[3]] += int(r["bp"]); num[k]["1"] += int(r["bp"]) * (d == 1); num[k]["all"] += int(r["bp"])
sets = [s for v, s in num if v == "every"]
region = {q: dict(l.rstrip("\n").split("\t")[:2] for l in open(f"{D}/{q}.tsv")) for q in ("region", "region.unfiltered")}
for v, what in (("every", "Every reported base, from its own sequence"), ("weighted", "The same anchor intervals, each base with the bases of its row"), ("S288C", "The bases of S288C"), ("cerevisiae", "S. cerevisiae only: 42 samples (classes 42, 22 to 41, 5 to 21, 1 to 4)"), ("near", "Without CL216 and CR85: 45 samples (classes 45, 23 to 44, 5 to 22, 1 to 4)"), ("AIS", "The two haplotypes of AIS")):
    rows = [[name[s], *(p(num[v, s][c], num[v, s]["all"]) for c in (*C, "1")), n(num[v, s]["all"])] for s in sets]
    if v == "every": rows[2:2] = [[name[q], *(p(int(x[f"class {c} bp"]), t) for c in C), "", n(t)] for q, x in region.items() for t in [int(x["bp of all sequences"])]]
    table(what, ["count", *C, "only its own", "bp"], rows)

ex = rd("extents.tsv"); num2 = {(r["alignments"], r["counted_by"], r["place"]): r for r in ex if r["samples"] == "47"}; H = ("all_samples", "more_than_half", "more_than_a_tenth", "the_rest")
for q in dict.fromkeys(r["samples"] for r in ex):
    table(f"Each base once, {q} samples, by record extents (gaps included, as impg counts) and by aligned columns", ["alignments", "counted by", *(h.replace("_", " ") for h in H), "bp"], [[r["alignments"], r["counted_by"], *(p(int(r[c]), int(r["bp"])) for c in H), n(int(r["bp"]))] for w in ("extents", "aligned columns") for r in ex if r["samples"] == q and r["place"] == "all" and r["counted_by"] == w])
table("Pairs in the extents that face a gap", ["alignments", "place", "pairs in the extents", "face a gap", "share"], [[a, x, n(int(r["pairs"])), n(g), p(g, int(r["pairs"]))] for (a, h, x), r in num2.items() if h == "extents" for g in [int(r["pairs"]) - int(num2[a, "aligned columns", x]["pairs"])]])

eq = rd("equal.tsv")
for v in ("every", "anchor", "weighted", "S288C", "cerevisiae", "near"):
    table(f"Agreement, view {v}", ["rows", "set", "same number", "", "same samples", "", "same class", "", "pairs only in the row", "pairs only in the set"],
          [[r["rows"], r["set"], n(int(r["same_number_bp"])), p(int(r["same_number_bp"]), int(r["bp"])), n(int(r["same_samples_bp"])), p(int(r["same_samples_bp"]), int(r["bp"])), n(int(r["same_class_bp"])), p(int(r["same_class_bp"]), int(r["bp"])), n(int(r["pairs_only_row"])), n(int(r["pairs_only_set"]))]
           for r in eq if r["view"] == v and r["set"] != r["rows"] and not (r["rows"] == "ext" and r["set"] in ("paper", "nomerge"))])

cls = lambda d: C[0] if d == 47 else C[1] if d > 23 else C[2] if d > 4 else C[3]
m, dif = collections.Counter(), collections.Counter()
for r in rd("matrix.tsv"):
    a, b, z, k = int(r["samples_row"]), int(r["samples_set"]), int(r["bp"]), (r["view"], r["rows"], r["set"])
    m[*k, cls(a), cls(b)] += z; g = abs(a - b); dif[*k, "0" if g == 0 else "1" if g == 1 else "2" if g == 2 else "3-5" if g < 6 else "6-10" if g < 11 else ">10"] += z; dif[*k, "all"] += z
for a, b in [("paper", "ext"), ("nomerge", "ext")] + [(x, y) for y in sets if y in ("sens.ext", "sens", "asm20.ext", "asm20") for x in ("paper", "nomerge", "ext")]:
    table(f"Classes, {name[a]} (lines) against {name[b]} (columns), bp, view every", ["", *C, "sum"], [[x, *(n(m["every", a, b, x, y]) for y in C), n(sum(m["every", a, b, x, y] for y in C))] for x in C] + [["sum", *(n(sum(m["every", a, b, x, y] for x in C)) for y in C), ""]])
B = ("0", "1", "2", "3-5", "6-10", ">10")
table("Difference in the number of samples, share of the bases, view every", ["rows", "set", *B], [[a, b, *(p(dif["every", a, b, x], dif["every", a, b, "all"]) for x in B)] for a in ("paper", "nomerge", "ext") for b in sets if a != b and dif["every", a, b, "all"]])

L = rd("left_out.tsv"); O = ("no_base", "some_bases", "every_base")
for b in ("anchor", "homolog"):
    w = collections.defaultdict(collections.Counter)
    for r in L:
        if r["base"] == b: w[r["why"]][r["the_sample_aligns_to_the_anchor_interval_at"]] += int(r["pairs"]); w["all"][r["the_sample_aligns_to_the_anchor_interval_at"]] += int(r["pairs"])
    table(f"Pairs of base and sample that the alignments have and the row leaves out, base = {b}, by where the sample aligns to the anchor interval of the row", ["why", *(o.replace("_", " ") for o in O), "all"], [[k, *(n(x[o]) for o in O), n(sum(x.values()))] for k, x in sorted(w.items(), key=lambda y: y[0] == "all")])
ru = rd("rules.tsv")
for q, what in (("rule", "a sample aligns to the anchor if it does at one base of the interval"), ("rule_if_every_base_must_align", "a sample aligns to the anchor if it does at every base of the interval")):
    w = collections.defaultdict(collections.Counter)
    for r in ru: w[r["the_row_has"], r["base"]][r[q]] += int(r["bp"])
    R = ("each_base_once", "count_of_the_anchor", "either", "both"); t = sum(sum(x.values()) for x in w.values())
    table(f"Which rule of the rows changes the class, test A without merging, bp ({what})", ["the row has", "base", *(x.replace("_", " ") for x in R), "all"], [[*k, *(n(x[c]) for c in R), n(sum(x.values()))] for k, x in w.items()] + [["all", "", *(n(sum(x[c] for x in w.values())) for c in R), n(t)]])

km = rd("kmers.tsv"); low = lambda r: r["class"] == "1-4"
for k in dict.fromkeys(r["k"] for r in km):
    t = collections.defaultdict(collections.Counter)
    for r in km:
        if r["k"] == k:
            for q in (r["count"], (r["count"], r["place"])):
                for c in ("kmer_pairs", "kmer_pairs_in_the_count", "pairs_of_the_count", "Sc_kmer_pairs", "Sc_kmer_pairs_in_the_count", "Sc_pairs_of_the_count"): t[q][c] += int(r[c])
                if low(r): t[q]["low"] += int(r["bp"]); t[q]["more"] += int(r["bp"]) * (r["class_by_kmers"] != "1-4")
    cs = [q for q in t if isinstance(q, str)]; ps = sorted({q[1] for q in t if not isinstance(q, str)})
    table(f"Homologs that an exact shared {k}-mer proves: how many has each count", ["count", "pairs with a shared k-mer", "in the count", "share", "S. cerevisiae pairs with a shared k-mer", "in the count", "share", "bases in at most 4 samples", "with a k-mer of 4 other samples or more", "share"],
          [[name[q], n(x["kmer_pairs"]), n(x["kmer_pairs_in_the_count"]), p(x["kmer_pairs_in_the_count"], x["kmer_pairs"]), n(x["Sc_kmer_pairs"]), n(x["Sc_kmer_pairs_in_the_count"]), p(x["Sc_kmer_pairs_in_the_count"], x["Sc_kmer_pairs"]), n(x["low"]), n(x["more"]), p(x["more"], x["low"])] for q in cs for x in [t[q]]])
    table(f"Share of the pairs with a shared {k}-mer that each count has, by place", ["count", *ps], [[name[q], *(p(t[q, x]["kmer_pairs_in_the_count"], t[q, x]["kmer_pairs"]) for x in ps)] for q in cs])
    a, b = t["paper"], t["nomerge"]; d = lambda c: a[c] - b[c]
    table(f"Pairs that the merging adds, and those with a shared {k}-mer", ["pairs", "added", "with a shared k-mer", "share", "share in all pairs without merging"], [[w, n(d(x + "pairs_of_the_count")), n(d(x + "kmer_pairs_in_the_count")), p(d(x + "kmer_pairs_in_the_count"), d(x + "pairs_of_the_count")), p(b[x + "kmer_pairs_in_the_count"], b[x + "pairs_of_the_count"])] for w, x in (("all", ""), ("S. cerevisiae", "Sc_"))])

both = rd("classes.tsv"); ch = [r for r in both if r["rows"] == "paper"]; K = ("merge", "rows", "gap", "filter", "aligner")
for key in ("place", "group"):
    w = collections.defaultdict(collections.Counter)
    for r in ch:
        w[r[key], r["set"]][r["class_set"]] += int(r["bp"])
        if r["set"] == "ext": w[r[key], "paper"][r["class_rows"]] += int(r["bp"])
    table(f"The four classes by {key}", [key, "bp", "count", *C], [[k, n(sum(x.values())), name[s], *(p(x[c], sum(x.values())) for c in C)] for (k, s), x in sorted(w.items(), key=lambda y: (y[0][0], ["paper", *sets].index(y[0][1])))])
for start, s in [("paper", "ext"), *((q, x + e) for x in ("sens", "asm20", "all.sens", "all.asm20") for e in (".ext", "") for q in ("paper", "ext"))]:
    old = {"paper": "the old rows", "ext": "region mode"}[start]; ch1 = [r for r in both if r["rows"] == start and r["set"] == s and r["class_rows"] != r["class_set"]]
    def tab(title, key, only=lambda r: True):
        w, t = collections.defaultdict(collections.Counter), collections.Counter()
        for r in ch1:
            if only(r): w[key(r)][r["cause"]] += int(r["bp"]); t[key(r)] += int(r["bp"]); w["all"][r["cause"]] += int(r["bp"]); t["all"] += int(r["bp"])
        if t: table(f"{title}, {name[s]}", ["", *K, "bp", "share"], [[k, *(n(w[k][c]) for c in K), n(z), p(z, t["all"])] for k, z in t.most_common()])
    tab(f"Bases with another class than in {old}, by change of class", lambda r: f'{r["class_rows"]} to {r["class_set"]}')
    w = collections.defaultdict(collections.Counter)
    for r in ch1: w[r["cause"], "more" if C.index(r["class_rows"]) < C.index(r["class_set"]) else "fewer"][r["samples_that_the_step_changes"]] += int(r["bp"])
    table(f"Bases with another class than in {old}, by the samples that the last step changes, {name[s]}", ["step", f"{old} has", "only S. cerevisiae samples", "share", "only outgroup samples", "share", "both", "bp"],
          [[k, d, n(x["cerevisiae"]), p(x["cerevisiae"], sum(x.values())), n(x["outgroup"]), p(x["outgroup"], sum(x.values())), n(x["both"]), n(sum(x.values()))] for k in K for d in ("more", "fewer") if (x := w[k, d])])
    tab(f"Bases with another class than in {old}, by place", lambda r: r["place"])
    tab(f"Bases with another class than in {old}, by species of the base", lambda r: r["group"])
    tab(f"Class 1-4 of {old} that the other count puts higher, by species of the base", lambda r: r["group"], lambda r: r["class_rows"] == "1-4")
    tab(f"Class 1-4 of {old} that the other count puts higher, by place", lambda r: r["place"], lambda r: r["class_rows"] == "1-4")
    if start == "ext" or s.endswith("ext"): continue
    pr = [r for r in rd("pairs.tsv") if r["set"] == s]; places = sorted({r["place"] for r in pr})
    w = collections.defaultdict(collections.Counter); sp = lambda g: "cerevisiae" if g == "AIS" else g
    for r in pr: w[" and ".join(sorted({sp(r["group"]), sp(r["group_of_the_sample"])}))][r["why"] if r["why"] in ("both", "not_in_FastGA", "FastGA_only") else r["direction"]] += int(r["pairs"])
    row = lambda k, x: [k, n(sum(x.values()) - x["FastGA_only"] - x["only_impg"]), n(x["not_in_FastGA"]), p(x["not_in_FastGA"], sum(x.values()) - x["FastGA_only"] - x["only_impg"]), n(x["both"] + x["FastGA_only"]), n(x["FastGA_only"]), p(x["FastGA_only"], x["both"] + x["FastGA_only"])]
    table(f"(base, sample) pairs that only one aligner finds, by species of base and sample, {name[s]}", ["species", "minimap2 pairs", "not in FastGA (unfiltered)", "share", "pairs of the impg rows with an aligned FastGA column", "not in minimap2", "share"], [row(k, x) for k, x in sorted(w.items(), key=lambda y: -sum(y[1].values()))])
    w = collections.defaultdict(collections.Counter)
    for r in pr: w[r["direction"], r["why"]][r["copies"]] += int(r["pairs"])
    table(f"(base, sample) pairs by copies of the base in the other haplotype, {name[s]}", ["pairs", "why", "0", "1", "2", "3 or more", "all"], [[*k, *(f"{n(x[q])} ({p(x[q], sum(x.values()))})" for q in "0123"), n(sum(x.values()))] for k, x in w.items()])
    w = collections.defaultdict(collections.Counter)
    for r in pr:
        if sp(r["group"]) == sp(r["group_of_the_sample"]) == "cerevisiae" and r["direction"] != "only_impg": w[r["why"]][r["same_chromosome"]] += int(r["pairs"])
    table(f"S. cerevisiae pairs with an alignment to the chromosome of the same name, {name[s]}", ["why", "same name", "share", "only another chromosome", "all"], [[k, n(x["1"]), p(x["1"], x["0"] + x["1"]), n(x["0"]), n(x["0"] + x["1"])] for k, x in w.items()])
    for d in ("only_minimap2", "only_impg"):
        w = collections.defaultdict(collections.Counter)
        for r in pr:
            if r["direction"] == d: w[r["why"]][r["place"]] += int(r["pairs"])
        t = sum(sum(x.values()) for x in w.values())
        table(f"(base, sample) pairs {d}, {name[s]}", ["why", *places, "all", "share"], [[k, *(n(x[q]) for q in places), n(sum(x.values())), p(sum(x.values()), t)] for k, x in sorted(w.items(), key=lambda y: -sum(y[1].values()))] + [["all", *(n(sum(x[q] for x in w.values())) for q in places), n(t), ""]])
fl = rd("filter.tsv"); I = [h for h in fl[0] if h.startswith("in_")]; T = ("filter_1to1", "filter_scaffold", "filter_each_step", "filter_both_steps")
def by(key, only=lambda r: True):
    w = collections.defaultdict(collections.Counter)
    for r in fl:
        if only(r):
            for h in ("pairs", *I): w[key(r)][h] += int(r[h])
    return w
gone = lambda r: r["step"] != "kept"; tail = lambda x: [n(x["pairs"]), *(f'{n(x[h])} ({p(x[h], x["pairs"])})' for h in I)]
for title, key, only in (("by step of the filter", lambda r: r["step"], lambda r: True), ("removed by the filter, by place", lambda r: r["place"], gone), ("removed by the filter, by alignments of the base to the haplotype (`all.sens`)", lambda r: r["copies"], gone),
                         ("removed by the filter, S. cerevisiae only, with an alignment to the chromosome of the same name (1) or not (0)", lambda r: r["same_chromosome"], lambda r: gone(r) and {r["group"], r["group_of_the_sample"]} <= {"cerevisiae", "AIS"}), ("removed by the filter, all", lambda r: "all", gone)):
    table(f"Pairs of FastGA before the filter (aligned columns, each base once), {title}, and those that minimap2 has too", ["", "pairs", *(h[3:] for h in I)], [[k, *tail(x)] for k, x in by(key, only).items()])
table("The four classes by place, each base once, by extents", ["place", "bp", "alignments", *(h.replace("_", " ") for h in H), "the rest, bp"], [[x, n(int(r["bp"])), a, *(p(int(r[c]), int(r["bp"])) for c in H), n(int(r["the_rest"]))] for x in dict.fromkeys(k[2] for k in num2) for (a, h, y), r in num2.items() if y == x and h == "extents"])

e = lambda a, h="extents": {c: int(num2[a, h, "all"][c]) for c in (*H, "bp", "pairs")}
F = []; add = lambda what, x, t=None: F.append([what, n(x), p(x, t) if t else ""])
cov = {r["sample"]: r for r in rd("coverage.tsv")}
for x in ("CL216", "CR85"):
    for c in ("ext", "asm20.ext", "sens.ext", "col", "asm20", "sens"): add(f"bases of S288C aligned to {x}, {name[c]}", int(cov[x][c]), num["S288C", "ext"]["all"])
for a in ("FastGA of the paper", "FastGA before the filter", "minimap2 sens", "minimap2 all.sens", "minimap2 asm20", "minimap2 all.asm20"): x = e(a); add(f"bases in at least 24 samples, {a}, extents", x["all_samples"] + x["more_than_half"], x["bp"])
f4, r4 = e("FastGA of the paper")["the_rest"], e("FastGA before the filter")["the_rest"]
add("bases in at most 4 samples with the alignments of the paper that have 5 or more before the filter (every filtered record is in the unfiltered file)", f4 - r4, f4)
for x in ("Ty_LTR", "chromosome_end", "rDNA", "contig_end", "mitochondrion", "other"): add(f"of these, in {x}", int(num2["FastGA of the paper", "extents", x]["the_rest"]) - int(num2["FastGA before the filter", "extents", x]["the_rest"]), f4 - r4)
add("of these, in Ty_LTR and chromosome_end", sum(int(num2["FastGA of the paper", "extents", x]["the_rest"]) - int(num2["FastGA before the filter", "extents", x]["the_rest"]) for x in ("Ty_LTR", "chromosome_end")), f4 - r4)
add("bases in at most 4 samples with the alignments of the paper that have 5 or more with minimap2 sens, extents, view every", sum(m["every", "ext", "sens.ext", "1-4", c] for c in C[:3]), sum(m["every", "ext", "sens.ext", "1-4", c] for c in C))
low4 = sum(m["every", "paper", "ext", "1-4", c] for c in C); up = low4 - m["every", "paper", "ext", "1-4", "1-4"]
add("bases in at most 4 samples in the old rows that have at most 4 in our count too", low4 - up, low4); add("that have 5 or more in our count", up, low4)
add("of these, in AIS", sum(int(r["bp"]) for r in ch if r["set"] == "ext" and r["group"] == "AIS" and r["class_rows"] == "1-4" and r["class_set"] != "1-4"), up)
for q in ("each_base_once", "count_of_the_anchor", "either", "both"): add(f"of these, by the rule {q}", sum(int(r["bp"]) for r in ru if r["class_paper"] == "1-4" and r["the_row_has"] == "fewer" and r["rule"] == q), up)
add("of these, by the last three together", sum(int(r["bp"]) for r in ru if r["class_paper"] == "1-4" and r["the_row_has"] == "fewer" and r["rule"] != "each_base_once"), up)
wrong = sum(int(r["bp"]) for r in ch if r["set"] == "ext" and r["class_rows"] != r["class_set"]); merged = sum(int(r["bp"]) for r in ch if r["set"] == "ext" and r["class_rows"] != r["class_set"] and r["cause"] == "merge")
add("bases of the old rows in another class than in our count", wrong, wrong); add("by merging", merged, wrong)
for q in ("each_base_once", "count_of_the_anchor", "either", "both"): add(f"by the rule {q}", sum(int(r["bp"]) for r in ru if r["rule"] == q), wrong)
add("the row has fewer samples", sum(int(r["bp"]) for r in ru if r["the_row_has"] == "fewer"), wrong)
for q in ("each_base_once", "count_of_the_anchor", "either", "both"): add(f"the row has fewer samples, by the rule {q}", sum(int(r["bp"]) for r in ru if r["the_row_has"] == "fewer" and r["rule"] == q), sum(int(r["bp"]) for r in ru if r["the_row_has"] == "fewer"))
add("the row has more samples", merged + sum(int(r["bp"]) for r in ru if r["the_row_has"] == "more"), wrong)
mg = [l.rstrip("\n").split("\t") for l in open(f"{D}/merge.tsv")]; part = {int(k.split()[4]): int(v) for k, v, *_ in mg if k.startswith("class 47, part with")}
add("bases that the merging puts in all 47 samples, from 42 to 46", sum(v for k, v in part.items() if k < 47)); add("from 42 to 44", sum(v for k, v in part.items() if k < 45))
add("bases that the rows report twice", num["every", "paper"]["all"] - e("FastGA of the paper")["bp"])
a_lost = {k: sum(int(r["pairs"]) for r in L if r["base"] == "anchor" and (r["why"] == k or k == "all")) for k in ("earlier", "gap", "all")}; add("pairs left out on the anchors, the homolog is in an earlier row", a_lost["earlier"], a_lost["all"])
lost = sum(int(r["pairs"]) for r in L); none = sum(int(r["pairs"]) for r in L if r["the_sample_aligns_to_the_anchor_interval_at"] == "no_base")
add("pairs that the rows without merging leave out", lost, lost); add("of a sample that aligns to a base of the anchor interval", lost - none, lost); add("of a sample that aligns to no base of it", none, lost)
for start, q in (("paper", "the old rows"), ("ext", "region mode")):
    for s in ("sens.ext", "sens", "all.sens.ext", "asm20.ext", "asm20"):
        w = collections.Counter()
        for r in both:
            if r["rows"] == start and r["set"] == s and r["class_rows"] != r["class_set"]: w[r["cause"]] += int(r["bp"]); w["all steps"] += int(r["bp"])
        for k in (*K, "all steps"): add(f"bases in another class in {q} than with {name[s]}, last step {k}", w[k], w["all steps"])
for s in ("sens.ext", "all.sens.ext", "asm20.ext"): add(f"bases in another class in region mode than with {name[s]}", sum(int(r["bp"]) for r in both if r["rows"] == "ext" and r["set"] == s and r["class_rows"] != r["class_set"]), num["every", "ext"]["all"])
g = [r for r in fl if r["step"] != "kept"]; t = sum(int(r["pairs"]) for r in g); add("pairs that the filter removes", t, sum(int(r["pairs"]) for r in fl))
for k, c in (("two or more", "23"), ("one", "1"), ("no", "0")): add(f"of these, with {k} alignments to the haplotype in all.sens", sum(int(r["pairs"]) for r in g if r["copies"] in c), t)
sc = [r for r in g if {r["group"], r["group_of_the_sample"]} <= {"cerevisiae", "AIS"}]; t = sum(int(r["pairs"]) for r in sc); add("pairs that the filter removes, S. cerevisiae only", t); add("of these, with an alignment to the chromosome of the same name", sum(int(r["pairs"]) for r in sc if r["same_chromosome"] == "1"), t)
for s in ("sens", "all.sens", "asm20"): add(f"pairs only in minimap2 {s} and not in the old rows because of the filter", sum(int(r["pairs"]) for r in rd("pairs.tsv") if r["set"] == s and r["direction"] == "only_minimap2" and r["why"] in T))
k101 = [r for r in km if r["k"] == "101"]; lack = lambda q, x=None: sum(int(r["kmer_pairs"]) - int(r["kmer_pairs_in_the_count"]) for r in k101 if r["count"] == q and x in (None, r["place"]))
for q in ("ext", "paper"):
    add(f"101-mer pairs that the count lacks, {name[q]}", lack(q), lack(q))
    for x in ("Ty_LTR", "chromosome_end", "rDNA", "other"): add(f"of these, in {x}", lack(q, x), lack(q))
for k in ("31", "101"):
    for c, w in (("1-4", "fewer than 4 other samples"), ("47", "all 46 other samples")): add(f"bases that share a {k}-mer with {w}", sum(int(r["bp"]) for r in km if r["k"] == k and r["count"] == "ext" and r["class_by_kmers"] == c), e("FastGA of the paper")["bp"])
co = rd("columns.tsv"); add("aligned columns of the eight files, all equal to the bases of the sequences", sum(int(r["equal_columns"]) + int(r["mismatch_columns"]) for r in co)); assert len(co) == 8 and not any(int(r["columns_that_disagree_with_the_bases"]) for r in co)
tr = rd("tracks.tsv"); add("values of the tracks of Fig. 5a", sum(int(r["values"]) for r in tr)); add("equal to our count", sum(int(r["equal values"]) for r in tr), sum(int(r["values"]) for r in tr)); add("bins", sum(int(r["bins"]) for r in tr))
en = rd("ends.tsv")
for r in en: F.append([f"mean samples {r['kb_from_the_end']} kb from the end of a chromosome, minimap2 sens minus our count of the same alignments, extents", f"{float(r['sens.ext_mean_samples']) - float(r['ext_mean_samples']):.2f}", ""])
for a, b in (("paper", "sens.ext"), ("nomerge", "sens.ext"), ("ext", "sens.ext"), ("paper", "asm20.ext"), ("ext", "asm20.ext")): add(f"bases at most 2 samples apart, {name[a]} and {name[b]}", sum(dif["every", a, b, x] for x in "012"), dif["every", a, b, "all"])
nr = collections.Counter()
for l in open(f"{D}/noref.summary.txt").read().split("epth distribution:")[2].splitlines():
    if "depth=" in l: d, x = l.split("depth=")[1].split(" bp")[0].split(": "); nr[cls(int(d))] += int(x)
for c in C: add(f"bases in {c} samples, impg depth without --ref and without merging", nr[c], sum(nr.values()))
table("Sums and ratios of the README", ["what", "number", "share"], F)
print("\n### merge.tsv\n"); print(open(f"{D}/merge.tsv").read())
