# Layout of a GFA: for each L line, the distance in node ranks (S line order) between its two nodes.
# Prints links, mean, median, and the share of links that join neighbouring ranks (distance 1). Lower distance = more linear order.
import sys
rank = {}; d = []
with open(sys.argv[1]) as f:
    for line in f:
        if line[0] == 'S':
            rank[line.split('\t', 2)[1]] = len(rank)
        elif line[0] == 'L':
            p = line.split('\t', 4); d.append(abs(rank[p[1]] - rank[p[3]]))
d.sort(); n = len(d)
print(f"{sys.argv[1]}\tnodes {len(rank)}\tlinks {n}\tmean {sum(d)/n:.1f}\tmedian {d[n//2]}\tdist1 {100*sum(1 for x in d if x == 1)/n:.2f}%")
