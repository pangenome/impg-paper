// By the reviewer of this experiment. Homologs of every region, projected through the CIGAR of the PAF without impg: for each alignment that touches S288C on either side, the first and the last
// aligned base (= or X) that faces the region. Usage: proj REGIONS.bed < PAF > "region seq start end strand region_start region_end aligned_bases"
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>
using namespace std;
struct Reg { long s, e; string name; }; struct Hit { long q0 = -1, q1 = -1, t0 = -1, t1 = -1, n = 0; };
int main(int argc, char **argv) {
  ifstream f(argv[1]); map<string, vector<Reg>> R; string c, n; long s, e, lines = 0, used = 0; while (f >> c >> s >> e >> n) R[c].push_back({s, e, n}); for (auto &x : R) sort(x.second.begin(), x.second.end(), [](const Reg &a, const Reg &b) { return a.s < b.s; });
  char *l = nullptr; size_t cap = 0; ssize_t len; while ((len = getline(&l, &cap, stdin)) > 0) {
    lines++; if (l[len - 1] == '\n') l[--len] = 0; char *v[12], *p = l; for (int i = 0; i < 12; i++) { v[i] = p; p = strchr(p, '\t'); if (!p) { cerr << "short line " << lines << endl; return 1; } *p++ = 0; }
    char *cg = strstr(p, "cg:Z:"); auto a = R.find(v[5]), b = R.find(v[0]); if (a == R.end() && b == R.end()) continue; if (!cg) { cerr << "no CIGAR in line " << lines << endl; return 1; } cg += 5; used++; bool rev = v[4][0] == '-'; long qs = atol(v[2]), qe = atol(v[3]), ts = atol(v[7]), te = atol(v[8]);
    for (int side = 0; side < 2; side++) { // 0: the region is on the target, 1: on the query
      auto z = side ? b : a; if (z == R.end()) continue; vector<Reg> &G = z->second; vector<Hit> H(G.size()); long q = rev ? qe : qs, t = ts;
      for (char *x = cg; *x && *x != '\t';) {
        long k = strtol(x, &x, 10); char o = *x++; bool al = o == '=' || o == 'X' || o == 'M';
        if (al) for (size_t g = 0; g < G.size(); g++) { // blocks of aligned bases: target [t, t+k), query [q, q+k) or (q-k, q]
          long bs = side ? (rev ? q - k : q) : t, be = bs + k, lo = max(bs, G[g].s), hi = min(be, G[g].e); if (lo >= hi) continue;
          long o0, o1; if (!side) { long d0 = lo - t, d1 = hi - t; if (rev) { o0 = q - d1; o1 = q - d0; } else { o0 = q + d0; o1 = q + d1; } } else { if (rev) { o0 = t + (q - hi); o1 = t + (q - lo); } else { o0 = t + (lo - q); o1 = t + (hi - q); } }
          Hit &h = H[g]; h.q0 = h.q0 < 0 ? o0 : min(h.q0, o0); h.q1 = max(h.q1, o1); h.t0 = h.t0 < 0 ? lo : min(h.t0, lo); h.t1 = max(h.t1, hi); h.n += hi - lo;
        }
        if (al || o == 'I') q += rev ? -k : k; if (al || o == 'D') t += k; if (!al && o != 'I' && o != 'D') { cerr << "operation " << o << endl; return 1; }
      }
      if (t != te || q != (rev ? qs : qe)) { cerr << "CIGAR ends elsewhere, line " << lines << endl; return 1; }
      for (size_t g = 0; g < G.size(); g++) if (H[g].n) printf("%s\t%s\t%ld\t%ld\t%c\t%ld\t%ld\t%ld\n", G[g].name.c_str(), side ? v[5] : v[0], H[g].q0, H[g].q1, v[4][0], H[g].t0, H[g].t1, H[g].n);
    }
  }
  cerr << lines << " alignments, " << used << " with S288C" << endl;
}
