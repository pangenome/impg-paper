"""Write the two FASTA files of the ragc format-2 test fixture: sample s1 with contigs c1 (6,000 bp) and c2 (4,000 bp)
of seeded random DNA, sample s2 = s1 with a SNP every 97 bp and a 10 bp deletion in c1.
Usage: python3 ragc_fixture.py OUTDIR"""
import random, sys
r = random.Random(7)
s1 = {"c1": "".join(r.choice("ACGT") for _ in range(6000)), "c2": "".join(r.choice("ACGT") for _ in range(4000))}
s2 = {}
for n, s in s1.items():
    t = [("A" if b != "A" else "C") if i % 97 == 50 else b for i, b in enumerate(s)]
    s2[n] = "".join(t[:3000] + t[3010:]) if n == "c1" else "".join(t)
for name, d in (("s1", s1), ("s2", s2)):
    with open(f"{sys.argv[1]}/{name}.fa", "w") as f:
        for n, s in d.items():
            f.write(f">{n}\n" + "".join(s[i:i + 60] + "\n" for i in range(0, len(s), 60)))
