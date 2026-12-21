"""Shared helpers of syng-vs-paf-settings: PAF liftover through the CIGAR, interval unions, logging."""
import re, sys, time, bisect
from collections import defaultdict

OPS = re.compile(r"(\d+)([MIDNSHP=X])")


def log(m):
    print(f"[{time.strftime('%F %T %Z')}] {m}", file=sys.stderr, flush=True)


def chrom_label(contig):
    """PanSN contig ABA#0#chrVII_8 -> chrVII (assembly pieces keep their chromosome)."""
    return contig.split("#")[-1].split("_")[0]


class Rec:
    """One PAF record with cg:Z. u = position along the CIGAR walk (query offset from qs on +, from qe on -)."""
    __slots__ = ("qn", "qs", "qe", "strand", "tn", "ts", "te", "us", "ts_at", "match")

    def __init__(self, f):
        self.qn, self.qs, self.qe, self.strand = f[0], int(f[2]), int(f[3]), f[4]
        self.tn, self.ts, self.te = f[5], int(f[7]), int(f[8])
        cg = next(x[5:] for x in f[12:] if x.startswith("cg:Z:"))
        u = t = 0
        self.us, self.ts_at, self.match = [0], [0], []  # op boundaries along the walk; match[i]: op i aligns bases
        for n, op in OPS.findall(cg):
            n = int(n)
            if op in "M=X":
                u += n; t += n
            elif op == "I":
                u += n
            elif op == "D":
                t += n
            else:
                raise ValueError(f"unexpected CIGAR op {op} in {self.qn}:{self.qs}-{self.qe}")
            self.us.append(u); self.ts_at.append(t); self.match.append(op in "M=X")
        if u != self.qe - self.qs or t != self.te - self.ts:
            raise ValueError(f"CIGAR length mismatch in {self.qn}:{self.qs}-{self.qe} -> {self.tn}:{self.ts}-{self.te}")

    def lift(self, b):
        """Target boundary of query boundary b (qs <= b <= qe)."""
        if not self.qs <= b <= self.qe:
            raise ValueError(f"boundary {b} outside {self.qs}-{self.qe}")
        u = b - self.qs if self.strand == "+" else self.qe - b
        i = bisect.bisect_right(self.us, u) - 1
        if i == len(self.us) - 1:
            return self.ts + self.ts_at[i]
        du, dt = self.us[i + 1] - self.us[i], self.ts_at[i + 1] - self.ts_at[i]
        return self.ts + self.ts_at[i] + (min(u - self.us[i], dt) if dt else 0)

    def aligned(self, s, e):
        """Query intervals of [s, e) whose bases are aligned (M, =, X), not inserted relative to the target."""
        s, e = max(s, self.qs), min(e, self.qe)
        if s >= e:
            return []
        a, b = (s - self.qs, e - self.qs) if self.strand == "+" else (self.qe - e, self.qe - s)
        out, i = [], max(0, bisect.bisect_right(self.us, a) - 1)
        while i < len(self.match) and self.us[i] < b:
            if self.match[i]:
                x, y = max(a, self.us[i]), min(b, self.us[i + 1])
                if x < y:
                    out.append((self.qs + x, self.qs + y) if self.strand == "+" else (self.qe - y, self.qe - x))
            i += 1
        return out

    def lift_range(self, s, e):
        """Target interval of query [s, e) clipped to the record, or None."""
        s, e = max(s, self.qs), min(e, self.qe)
        if s >= e:
            return None
        a, b = self.lift(s), self.lift(e)
        return (min(a, b), max(a, b))


def read_paf(path, primary_only=True):
    """Records grouped by query name, sorted by query start."""
    by_q, n, kept = defaultdict(list), 0, 0
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        n += 1
        if primary_only and "tp:A:P" not in f[12:]:
            continue
        by_q[f[0]].append(Rec(f)); kept += 1
    for v in by_q.values():
        v.sort(key=lambda r: r.qs)
    log(f"read {path}: {n} records, kept {kept} ({'primary' if primary_only else 'all'})")
    return by_q


def union(iv):
    """Sorted union of (s, e) intervals."""
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [tuple(x) for x in out]


def covered(iv, s, e):
    """Bases of [s, e) covered by the union of iv."""
    return sum(max(0, min(b, e) - max(a, s)) for a, b in union(iv))


def overlap_bp(a, b):
    """Bases shared by two interval unions (each a sorted list of disjoint intervals)."""
    i = j = n = 0
    while i < len(a) and j < len(b):
        n += max(0, min(a[i][1], b[j][1]) - max(a[i][0], b[j][0]))
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return n
