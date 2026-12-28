# md5 of every sequence of the four panels on the strand of GRCh38: (panel, name) -> md5, to count different true haplotypes. thash.py JOBS
import sys, glob, pickle, hashlib
from concurrent.futures import ProcessPoolExecutor
from goodmat import RD, seqs
def one(a): p, r = a; return p, r, {n: hashlib.md5(s.encode()).hexdigest() for n, s in seqs(RD[p], r.split("_")[0], r).items()}
if __name__ == "__main__":
    J = [(p, f.split("/")[-2]) for p in RD for f in glob.glob(f"{RD[p]}/bedtools/getfasta/chr*/*/*.fasta.gz")]; H = {}
    with ProcessPoolExecutor(int(sys.argv[1])) as x:
        for p, r, d in x.map(one, J, chunksize=2): H[p, r] = d
    pickle.dump(H, open("thash.pkl", "wb")); print("regions", len(H), "sequences", sum(len(v) for v in H.values()), "distinct per region", sum(len(set(v.values())) for v in H.values()))
