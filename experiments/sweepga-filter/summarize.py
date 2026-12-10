#!/usr/bin/env python3
"""One table over all settings: alignment records and cost, then projected bp of the 129 tiles by kind and repeat class.
Usage: summarize.py W OUT_TSV LABEL...   (W = work dir; reads W/align/LABEL/{stats.tsv,prof/*.summary.tsv} and W/class/LABEL.tsv)"""
import sys, os, glob, csv, collections, time
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] {m}", file=sys.stderr, flush=True)
W, out, labels = sys.argv[1], sys.argv[2], sys.argv[3:]
C = ["Ty/LTR", "Y'/X/telomere", "tRNA", "none"]
cols = ["label", "records", "query_aligned_Mb", "wall", "peak_tree_rss_GiB", "self_Mb", "same_chrom_Mb", "other_chrom_Mb", "other_rows"] + \
       [f"other_{c}_Mb" for c in C] + ["other_ty_bp_Mb"] + [f"S288C_other_lift_{c}_Mb" for c in C + ["unlifted"]]
with open(out, "w") as o:
    o.write("\t".join(cols) + "\n")
    for lb in labels:
        r = {"label": lb}
        st = f"{W}/align/{lb}/stats.tsv"
        if os.path.exists(st):
            s = list(csv.DictReader(open(st), delimiter="\t"))[0]
            r["records"] = s["records"]; r["query_aligned_Mb"] = f"{int(s['query_aligned_bp'])/1e6:.2f}"
            p = list(csv.DictReader(open(glob.glob(f"{W}/align/{lb}/prof/*.summary.tsv")[0]), delimiter="\t"))[0]
            r["wall"] = p["wall"]; r["peak_tree_rss_GiB"] = f"{int(p['peak_tree_rss_kib'])/2**20:.2f}"
        bp = collections.Counter(); n = 0
        for x in csv.DictReader(open(f"{W}/class/{lb}.tsv"), delimiter="\t"):
            L = int(x["len"]); bp[x["kind"]] += L
            if x["kind"] == "other":
                n += 1; bp["c", x["content_class"]] += L; bp["ty"] += int(x["ty_bp"])
                if x["hap"] == "S288C#0": bp["l", x["lift_class"]] += L
        r.update({"self_Mb": bp["self"], "same_chrom_Mb": bp["same"], "other_chrom_Mb": bp["other"], "other_rows": n, "other_ty_bp_Mb": bp["ty"]})
        r.update({f"other_{c}_Mb": bp["c", c] for c in C}); r.update({f"S288C_other_lift_{c}_Mb": bp["l", c] for c in C + ["unlifted"]})
        o.write("\t".join(f"{r[c]/1e6:.2f}" if isinstance(r.get(c), int) and c.endswith("_Mb") else str(r.get(c, "NA")) for c in cols) + "\n")
log(f"wrote {out}: {len(labels)} settings")
