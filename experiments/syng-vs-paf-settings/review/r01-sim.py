"""Simulated haplotype SIM#0 with known events on S288C#0 chrV, to test the experiment's truth (03-truth.py) on a known answer.
All 16 S288C#0 chromosomes get 0.5% random substitutions; chrV also gets the events below (S288C coordinates).
Writes SIM.fa and windows.tsv (name, chrom, start, end, expected spans, expected span_minus_len).
Usage: python3 -I r01-sim.py S288C_FA OUT_DIR
"""
import sys, random, time
ref_fa, out = sys.argv[1:3]
log = lambda m: print(f"[{time.strftime('%F %T %Z')}] {m}", file=sys.stderr, flush=True)
rng = random.Random(20261221)
seqs, name = {}, None
for l in open(ref_fa):
    if l.startswith(">"):
        name = l[1:].split()[0]; seqs[name] = []
    else:
        seqs[name].append(l.strip().upper())
seqs = {k: "".join(v) for k, v in seqs.items()}
log(f"read {len(seqs)} chromosomes, {sum(map(len, seqs.values()))} bp")
rand = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
C, CHR3 = "S288C#0#chrV", "S288C#0#chrIII"
ty1 = seqs["S288C#0#chrI"][160238:166162]  # YARCTy1-1 as placed by the experiment (README, tile20k:ty:000)
# (name, op, start, end or length, payload); window (s, e), expected spans, expected span_minus_len (None = not checked)
EV = [("ins8k", "ins", 50000, rand(8000), (45000, 55000), 1, 8000),
      ("ins30k", "ins", 100000, rand(30000), (95000, 105000), 1, 30000),
      ("ins150k", "ins", 160000, rand(150000), (155000, 165000), 0, 150000),
      ("del10k", "del", 210000, 220000, (205000, 225000), 1, -10000),
      ("inv5k_inside", "inv", 260000, 265000, (255000, 270000), 1, 0),
      ("transloc", "tra", 320000, 340000, (315000, 325000), 0, None),
      ("tandem_dup5k", "dup", 380000, 385000, (375000, 390000), 1, None),
      ("del_right_flank", "del", 432000, 440000, (425000, 433000), 0, None),
      ("inv_whole", "inv", 480000, 500000, (485000, 495000), 1, 0),
      ("control", None, 0, 0, (530000, 540000), 1, 0),
      ("ty1_ins", "ins", 560000, ty1, (555000, 565000), 1, len(ty1)),
      ("segdup30k_ins", "ins", 20000, seqs["S288C#0#chrXII"][300000:330000], (15000, 25000), 1, 30000),
      ("ins25k_in_left_flank", "ins", 568600, rand(25000), (568000, 574000), 1, 25000)]
comp = str.maketrans("ACGT", "TGCA")
s = seqs[C]
moved = ""
for n, op, a, b, *_ in sorted(EV, key=lambda x: -x[2]):  # right to left keeps S288C coordinates valid
    if op == "ins":
        s = s[:a] + b + s[a:]
    elif op == "del":
        s = s[:a] + s[b:]
    elif op == "inv":
        s = s[:a] + s[a:b].translate(comp)[::-1] + s[b:]
    elif op == "tra":
        moved = s[a:b]; s = s[:a] + s[b:]
    elif op == "dup":
        s = s[:b] + s[a:b] + s[b:]
seqs[C] = s
seqs[CHR3] = seqs[CHR3] + moved
nsub = 0
with open(f"{out}/SIM.fa", "w") as fh:
    for k, v in seqs.items():
        v = list(v)
        for i in rng.sample(range(len(v)), len(v) // 200):
            v[i] = rng.choice([x for x in "ACGT" if x != v[i]]); nsub += 1
        fh.write(f">{k.replace('S288C#0', 'SIM#0')}\n" + "\n".join("".join(v[i:i + 80]) for i in range(0, len(v), 80)) + "\n")
with open(f"{out}/windows.tsv", "w") as fh:
    fh.write("name\tchrom\tstart\tend\texpect_spans\texpect_span_minus_len\n")
    for n, op, a, b, (ws, we), sp, d in EV:
        fh.write(f"sim:{n}\t{C}\t{ws}\t{we}\t{sp}\t{'NA' if d is None else d}\n")
log(f"wrote {out}/SIM.fa ({nsub} substitutions) and {out}/windows.tsv ({len(EV)} windows)")
