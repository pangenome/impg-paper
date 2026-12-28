// Every pair of sequences of each region, aligned end to end by two programs that are not impg, and counted in the POA alignment of impg.
// edlib: exact unit-cost edit distance. ksw2 (extd2): exact two-piece affine alignment with the scores of the impg POA (2,4,6,2,24,1).
// Usage: pairs THREADS < list of "REGION<tab>MAF" (impg query -o maf) > table; pairs THREADS msa counts only in the MAF and writes 0 for the two programs;
// pairs --test checks ksw2 against a plain dynamic programming.
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#include "edlib.h"
#include "ksw2.h"
using namespace std;
static const long RUN[3] = {15, 20, 30}, WIN = 64, GOOD[2] = {45, 48};
// end: gap bases at the two ends (ksw2 only, then longest is internal). run: matches that stand in exact runs of at least RUN bases, which unrelated bases do not reach.
// good: matches in stretches of WIN alignment columns with at least GOOD matches (70% and 75%), which also see diverged sequence
struct Count { long eq = 0, x = 0, gaps = 0, gapbp = 0, longest = 0, end = 0, cost = 0, m = 0, run[3] = {0, 0, 0}, good[2] = {0, 0}; vector<char> col; };
static void hit(Count &c, bool match, long n = 1) { c.col.insert(c.col.end(), n, match); if (match) { c.m++; return; } for (int k = 0; k < 3; k++) if (c.m >= RUN[k]) c.run[k] += c.m; c.m = 0; }
static void stretches(Count &c) {
  long n = c.col.size(); vector<int> p(n + 1, 0); for (long i = 0; i < n; i++) p[i + 1] = p[i] + c.col[i];
  for (int k = 0; k < 2; k++) for (long i = 0, last = 0; i + WIN <= n; i++) if (p[i + WIN] - p[i] >= GOOD[k]) { c.good[k] += p[i + WIN] - p[max(i, last)]; last = i + WIN; }
  c.col = {};
}
static void die(const string &m) { cerr << "error: " << m << endl; exit(1); }
static vector<uint8_t> code(const string &s) { vector<uint8_t> v; for (char c : s) v.push_back(c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : 4); return v; }
static long cost(long n) { return min(4 + 2 * n, 23 + n); } // a gap of n bases
static void gap(Count &c, long n) { c.gaps++; c.gapbp += n; c.longest = max(c.longest, n); c.cost += cost(n); }
static long total(const Count &c) { return 2 * c.eq - 4 * c.x - c.cost; } // the score of any alignment of the two sequences
// Pairwise view of two alignment rows: `split` counts a gap again after columns where both rows are gapped, as impg does
static Count rows(const string &a, const string &b, long &split) {
  Count c; int prev = 0, impg = 0; long run = 0; split = 0;
  for (size_t i = 0; i < a.size(); i++) {
    int s = a[i] == '-' ? (b[i] == '-' ? 3 : 1) : (b[i] == '-' ? 2 : 0);
    if ((s == 1 || s == 2) && s != impg) split++;
    impg = s;
    if (s == 3) continue;
    if (s != prev && run) { gap(c, run); run = 0; }
    hit(c, !s && a[i] == b[i]); if (s) run++; else if (a[i] == b[i]) c.eq++; else c.x++;
    prev = s;
  }
  if (run) gap(c, run);
  hit(c, false, 0); stretches(c); return c;
}
static Count edit(const string &a, const string &b, long &distance) {
  EdlibAlignResult r = edlibAlign(a.data(), a.size(), b.data(), b.size(), edlibNewAlignConfig(-1, EDLIB_MODE_NW, EDLIB_TASK_PATH, nullptr, 0));
  if (r.status != EDLIB_STATUS_OK) die("edlib failed");
  Count c; distance = r.editDistance;
  for (int i = 0, j; i < r.alignmentLength; i = j) {
    for (j = i; j < r.alignmentLength && r.alignment[j] == r.alignment[i]; j++) {}
    int o = r.alignment[i]; if (o == EDLIB_EDOP_MATCH) c.eq += j - i; else if (o == EDLIB_EDOP_MISMATCH) c.x += j - i; else gap(c, j - i);
  }
  edlibFreeAlignResult(r); return c;
}
// N is a mismatch, as for impg and edlib (N never faces N: 11-checks.py). Exact: the band doubles until no path that leaves it can score more. Such a path has at least w+1 gap bases on one side and w+1-d on
// the other (d: difference of the lengths), so at most (la + lb - g - h) / 2 matches.
static Count affine(const string &a, const string &b, const vector<uint8_t> &qa, const vector<uint8_t> &qb, long &score) {
  static const int8_t M = 2, X = -4; int8_t mat[25]; for (int i = 0; i < 25; i++) mat[i] = i / 5 == i % 5 && i < 24 ? M : X;
  long la = a.size(), lb = b.size(), d = labs(la - lb);
  for (long w = d + 100;; w *= 2) {
    if (w >= max(la, lb)) w = -1;
    ksw_extz_t z = {}; ksw_extd2_sse(nullptr, la, qa.data(), lb, qb.data(), 5, mat, 4, 2, 23, 1, w, -1, 0, KSW_EZ_APPROX_MAX, &z);
    Count c; long i = 0, j = 0;
    for (int k = 0; k < z.n_cigar; k++) {
      long n = z.cigar[k] >> 4; int o = z.cigar[k] & 15;
      if (o == KSW_CIGAR_MATCH) for (long e = i + n; i < e; i++, j++) { hit(c, a[i] == b[j]); a[i] == b[j] ? c.eq++ : c.x++; }
      else { hit(c, false, n); long l = c.longest; gap(c, n); if (k == 0 || k == z.n_cigar - 1) c.end += n, c.longest = l; (o == KSW_CIGAR_INS ? i : j) += n; }
    }
    if (i != la || j != lb) die("ksw2 alignment does not end at both ends");
    hit(c, false, 0); stretches(c); free(z.cigar); score = total(c); long g = w + 1, h = w + 1 - d;
    if (w < 0 || score >= la + lb - g - h - cost(g) - cost(h)) return c;
  }
}
static long dp(const string &a, const string &b) { // best global two-piece affine score
  const long N = -1e9; size_t m = b.size(); vector<long> H(m + 1), E(m + 1, N), E2(m + 1, N);
  for (size_t j = 1; j <= m; j++) H[j] = -min(4 + 2 * (long)j, 23 + (long)j);
  for (size_t i = 1; i <= a.size(); i++) {
    long diag = H[0], F = N, F2 = N; H[0] = -min(4 + 2 * (long)i, 23 + (long)i);
    for (size_t j = 1; j <= m; j++) {
      E[j] = max(E[j], H[j] - 4) - 2; E2[j] = max(E2[j], H[j] - 23) - 1; F = max(F, H[j - 1] - 4) - 2; F2 = max(F2, H[j - 1] - 23) - 1;
      long h = max({diag + (a[i - 1] == b[j - 1] ? 2 : -4), E[j], E2[j], F, F2}); diag = H[j]; H[j] = h;
    }
  }
  return H[m];
}
int main(int n, char **v) {
  if (n != 2 && !(n == 3 && string(v[2]) == "msa")) die("usage: pairs THREADS [msa]|--test");
  if (string(v[1]) == "--test") {
    mt19937 g(1); long same = 0, edits = 0, all = 2000;
    for (long t = 0; t < all; t++) { // random sequence, then substitutions, insertions and deletions of 1 to 60 bp
      string a, b; for (int i = 0; i < 300 + int(g() % 500); i++) a += "ACGT"[g() % 4];
      int rate = 5 + g() % 60;
      for (size_t i = 0; i < a.size(); i++) { int r = g() % 1000; if (r < rate) b += "ACGT"[g() % 4]; else if (r < rate + rate / 4) i += g() % 60; else { if (r < rate + rate / 2) for (int k = g() % 60; k--;) b += "ACGT"[g() % 4]; b += a[i]; } }
      if (b.empty()) continue;
      if (t % 2) for (size_t k = g() % b.size(), e = k + g() % 60; k < min(e, b.size()); k++) b[k] = 'N'; // a run of N in every second pair
      long s, d; affine(a, b, code(a), code(b), s); same += s == dp(a, b); Count c = edit(a, b, d); edits += d == c.x + c.gapbp;
      if (c.eq * 2 + c.x * 2 + c.gapbp != long(a.size() + b.size())) die("edlib path does not cover both sequences");
    }
    cout << "ksw2 score equals the dynamic programming\t" << same << "\tof\t" << all << "\nedlib distance equals its path\t" << edits << "\tof\t" << all << endl; return same != all || edits != all;
  }
  int T = atoi(v[1]); string line; long np = 0;
  puts("region\ti\tj\tlen_i\tlen_j\tmsa_eq\tmsa_x\tmsa_split\tmsa_gaps\tmsa_gapbp\tmsa_longest\ted\ted_eq\ted_x\ted_gaps\ted_gapbp\ted_longest\taf_score\taf_eq\taf_x\taf_gaps\taf_gapbp\taf_longest\taf_end\tmsa_score\tmsa_run15\tmsa_run20\tmsa_run30\taf_run15\taf_run20\taf_run30\tmsa_good45\tmsa_good48\taf_good45\taf_good48");
  while (getline(cin, line)) {
    size_t tab = line.find('\t'); string region = line.substr(0, tab); ifstream in(line.substr(tab + 1)); if (!in) die("cannot open " + line);
    vector<string> R, S; vector<vector<uint8_t>> Q; string l;
    while (getline(in, l)) if (l[0] == 's') { stringstream s(l); string w, q; while (s >> w) q = w; R.push_back(q); q.erase(remove(q.begin(), q.end(), '-'), q.end()); S.push_back(q); Q.push_back(code(q)); }
    vector<pair<int, int>> P; for (int i = 0; i < (int)R.size(); i++) for (int j = i + 1; j < (int)R.size(); j++) P.push_back({i, j});
    vector<string> out(P.size());
    #pragma omp parallel for schedule(dynamic, 1) num_threads(T)
    for (size_t p = 0; p < P.size(); p++) {
      int i = P[p].first, j = P[p].second; long split, d = 0, sc = 0; Count m = rows(R[i], R[j], split), e, a; if (n == 2) e = edit(S[i], S[j], d), a = affine(S[i], S[j], Q[i], Q[j], sc);
      stringstream o; o << region << '\t' << i << '\t' << j << '\t' << S[i].size() << '\t' << S[j].size() << '\t' << m.eq << '\t' << m.x << '\t' << split << '\t' << m.gaps << '\t' << m.gapbp << '\t' << m.longest
        << '\t' << d << '\t' << e.eq << '\t' << e.x << '\t' << e.gaps << '\t' << e.gapbp << '\t' << e.longest << '\t' << sc << '\t' << a.eq << '\t' << a.x << '\t' << a.gaps << '\t' << a.gapbp << '\t' << a.longest << '\t' << a.end << '\t' << total(m); for (const Count &c : {m, a}) for (long r : c.run) o << '\t' << r; for (const Count &c : {m, a}) for (long g : c.good) o << '\t' << g; o << '\n';
      out[p] = o.str();
    }
    for (auto &s : out) fputs(s.c_str(), stdout);
    np += P.size(); fflush(stdout); cerr << region << "\t" << R.size() << " sequences\t" << P.size() << " pairs\t" << np << " so far" << endl;
  }
}
