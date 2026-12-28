// Second count of every pair of sequences of each region. The reviewer of this experiment wrote it without the code of pairs.cpp, and we keep it as it is.
// 1. counts in the common alignment of impg (MAF); 2. best two-piece affine alignment with WFA2-lib (not ksw2); 3. edit distance with WFA2-lib (not edlib);
// 4. matches of haplotypes with the rule of impg and as shared bases.
// Best score of 2M - 4X - sum min(4+2n, 23+n) = la + lb - (6X + sum min(4+3n, 23+2n)), so WFA2-lib gets the penalties 6, 4, 3, 23, 2.
// Usage: rev THREADS OUT_PREFIX < "REGION<tab>MAF" lines; rev THREADS --unrelated < "NAME<tab>FASTA of two sequences"-like lines "seqA<tab>seqB"; rev --test
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <fstream>
#include <iostream>
#include <map>
#include <random>
#include <string>
#include <vector>
#include <omp.h>
extern "C" {
#include "wavefront/wavefront_align.h"
}
using namespace std;
static void die(const string &m) { cerr << "error: " << m << endl; exit(1); }
static string now() { time_t t = time(nullptr); char b[40]; strftime(b, 40, "[%F %T %Z]", localtime(&t)); return b; }
struct Aln { vector<char> op; int32_t M = 0, X = 0, G = 0, g = 0, longest = 0, inner = 0, end = 0, run20 = 0, good45 = 0, good48 = 0; long pen = 0; }; // op: M X I(only b) D(only a)
static void measure(Aln &r) { // everything from the columns, both-gap columns already removed
  const vector<char> &o = r.op; long n = o.size(); long run = 0;
  for (long i = 0, j; i < n; i = j) {
    for (j = i; j < n && o[j] == o[i]; j++) {}
    long k = j - i;
    if (o[i] == 'M') { r.M += k; if (k >= 20) r.run20 += k; }
    else if (o[i] == 'X') { r.X += k; r.pen += 6 * k; }
    else { r.G += k; r.g++; r.pen += min(4 + 3 * k, 23 + 2 * k); r.longest = max<long>(r.longest, k); if (i == 0 || j == n) r.end += k; else r.inner = max<long>(r.inner, k); }
  }
  (void)run; const int W = 64; if (n < W) return;
  vector<int> p(n + 1, 0); for (long i = 0; i < n; i++) p[i + 1] = p[i] + (o[i] == 'M');
  for (int t : {45, 48}) { long last = 0, s = 0; for (long i = 0; i + W <= n; i++) if (p[i + W] - p[i] >= t) { long a = max(i, last); s += p[i + W] - p[a]; last = i + W; } (t == 45 ? r.good45 : r.good48) = s; }
}
struct Wfa {
  wavefront_aligner_t *w;
  explicit Wfa(bool edit) {
    wavefront_aligner_attr_t a = wavefront_aligner_attr_default; a.distance_metric = edit ? ::edit : gap_affine_2p;
    a.affine2p_penalties.match = 0; a.affine2p_penalties.mismatch = 6; a.affine2p_penalties.gap_opening1 = 4; a.affine2p_penalties.gap_extension1 = 3; a.affine2p_penalties.gap_opening2 = 23; a.affine2p_penalties.gap_extension2 = 2;
    a.alignment_scope = compute_alignment; a.alignment_form.span = alignment_end2end; a.heuristic.strategy = wf_heuristic_none; a.memory_mode = wavefront_memory_ultralow; w = wavefront_aligner_new(&a);
  }
  Aln align(const string &a, const string &b) {
    if (wavefront_align(w, a.data(), a.size(), b.data(), b.size()) != WF_STATUS_ALG_COMPLETED) die("WFA2-lib did not finish");
    Aln r; const cigar_t *c = w->cigar; size_t i = 0, j = 0;
    for (int k = c->begin_offset; k < c->end_offset; k++) {
      char o = c->operations[k];
      if (o == 'M' || o == 'X') { if (i >= a.size() || j >= b.size() || (a[i] == b[j]) != (o == 'M')) die("wrong operation in the CIGAR"); i++; j++; r.op.push_back(o); }
      else if (o == 'I') { j++; r.op.push_back('I'); } else if (o == 'D') { i++; r.op.push_back('D'); } else die("unknown operation");
    }
    if (i != a.size() || j != b.size()) die("CIGAR does not cover both sequences");
    measure(r); return r;
  }
};
static long dp(const string &a, const string &b) { // smallest penalty, plain dynamic programming
  const long I = 1e9; size_t m = b.size(); auto gp = [](long n) { return min(4 + 3 * n, 23 + 2 * n); }; vector<long> H(m + 1), D1(m + 1, I), D2(m + 1, I); H[0] = 0; for (size_t j = 1; j <= m; j++) H[j] = gp(j);
  for (size_t i = 1; i <= a.size(); i++) {
    long diag = H[0], I1 = I, I2 = I; H[0] = gp(i);
    for (size_t j = 1; j <= m; j++) { D1[j] = min(D1[j], H[j] + 4) + 3; D2[j] = min(D2[j], H[j] + 23) + 2; I1 = min(I1, H[j - 1] + 4) + 3; I2 = min(I2, H[j - 1] + 23) + 2; long h = min({diag + (a[i - 1] == b[j - 1] ? 0 : 6), D1[j], D2[j], I1, I2}); diag = H[j]; H[j] = h; }
  }
  return H[m];
}
static long lev(const string &a, const string &b) { vector<long> H(b.size() + 1); for (size_t j = 0; j <= b.size(); j++) H[j] = j; for (size_t i = 1; i <= a.size(); i++) { long d = H[0]; H[0] = i; for (size_t j = 1; j <= b.size(); j++) { long h = min({d + (a[i - 1] != b[j - 1]), H[j] + 1, H[j - 1] + 1}); d = H[j]; H[j] = h; } } return H[b.size()]; }
static const char *COLS = "region i j la lb m_M m_X m_G m_g m_split m_longest m_run20 m_good45 m_good48 w_pen w_M w_X w_G w_g w_longest w_inner w_end w_run20 w_good45 w_good48 e_dist e_M e_X e_g common common_good45";
static const int NC = 31;
int main(int argc, char **argv) {
  if (argc == 2 && string(argv[1]) == "--test") {
    mt19937 g(77); long ok = 0, oke = 0, n = 3000; Wfa A(false), E(true);
    for (long t = 0; t < n; t++) {
      string a, b; int la = 100 + g() % 900; for (int i = 0; i < la; i++) a += "ACGT"[g() % 4]; int rate = t % 5 == 0 ? 1000 : g() % 250;
      if (rate == 1000) { int lb = 50 + g() % 900; for (int i = 0; i < lb; i++) b += "ACGT"[g() % 4]; }
      else for (size_t i = 0; i < a.size(); i++) { int r = g() % 1000; if (r < rate) b += "ACGT"[g() % 4]; else if (r < rate + 8) i += g() % 90; else { if (r < rate + 16) for (int k = g() % 90; k--;) b += "ACGT"[g() % 4]; b += a[i]; } }
      if (b.empty()) b = "A";
      Aln x = A.align(a, b), e = E.align(a, b); ok += x.pen == dp(a, b); oke += e.X + e.G == lev(a, b);
    }
    printf("WFA2-lib affine penalty equals the dynamic programming\t%ld\tof\t%ld\nWFA2-lib edit distance equals the dynamic programming\t%ld\tof\t%ld\n", ok, n, oke, n); return ok != n || oke != n;
  }
  if (argc != 3) die("usage"); int T = atoi(argv[1]); string pre = argv[2], line; vector<Wfa> A, E; for (int t = 0; t < T; t++) { A.emplace_back(false); E.emplace_back(true); }
  if (pre == "--unrelated") { // seqA <tab> seqB per line
    vector<pair<string, string>> P; while (getline(cin, line)) { size_t t = line.find('\t'); P.push_back({line.substr(0, t), line.substr(t + 1)}); } vector<Aln> R(P.size());
    #pragma omp parallel for schedule(dynamic, 1) num_threads(T)
    for (size_t p = 0; p < P.size(); p++) { R[p] = A[omp_get_thread_num()].align(P[p].first, P[p].second); R[p].op.clear(); }
    puts("la\tlb\tM\tX\tG\tg\trun20\tgood45\tgood48"); for (size_t p = 0; p < P.size(); p++) printf("%zu\t%zu\t%d\t%d\t%d\t%d\t%d\t%d\t%d\n", P[p].first.size(), P[p].second.size(), R[p].M, R[p].X, R[p].G, R[p].g, R[p].run20, R[p].good45, R[p].good48); return 0;
  }
  FILE *fb = fopen((pre + ".i32").c_str(), "wb"), *fh = fopen((pre + ".hap.tsv").c_str(), "w"), *fn = fopen((pre + ".names.tsv").c_str(), "w"); if (!fb || !fh || !fn) die("cannot write"); { ofstream c(pre + ".cols"); c << COLS << endl; }
  fprintf(fh, "region\ta\tb\tna\tnb\tla\tlb\trule\tset\n"); long np = 0, lower = 0; int ri = -1; auto t0 = chrono::steady_clock::now();
  while (getline(cin, line)) {
    ri++; size_t tab = line.find('\t'); string region = line.substr(0, tab), l; ifstream in(line.substr(tab + 1)); if (!in) die("cannot open " + line); vector<string> R, S, N; map<string, vector<int>> hap;
    while (getline(in, l)) if (l[0] == 's') {
      char name[300], strand; long st, k, tot; int off = 0; if (sscanf(l.c_str(), "s %299s %ld %ld %c %ld %n", name, &st, &k, &strand, &tot, &off) != 5) die("MAF row: " + l.substr(0, 100)); string row = l.substr(off); while (!row.empty() && isspace(row.back())) row.pop_back();
      for (char &c : row) { lower += c >= 'a' && c <= 'z'; c = toupper(c); } string s; for (char c : row) if (c != '-') s += c; if (long(s.size()) != k) die("length of a MAF row"); long a = strand == '+' ? st : tot - st - k; string nm = name; size_t h = nm.find('#', nm.find('#') + 1); hap[nm.substr(0, h)].push_back(R.size());
      fprintf(fn, "%s\t%zu\t%s:%ld-%ld\t%c\n", region.c_str(), R.size(), name, a, a + k, strand); R.push_back(row); S.push_back(s);
    }
    int n = R.size(); size_t W = R[0].size(); for (auto &r : R) if (r.size() != W) die("rows of different length"); vector<pair<int, int>> P; for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) P.push_back({i, j}); vector<int32_t> out(P.size() * NC);
    vector<string> S2 = S, R2 = R; for (auto *v : {&S, &R}) for (auto &s : *v) for (char &c : s) if (!strchr("ACGT-", c)) c = '1'; for (auto *v : {&S2, &R2}) for (auto &s : *v) for (char &c : s) if (!strchr("ACGT-", c)) c = '2'; // any other letter is a mismatch
    #pragma omp parallel for schedule(dynamic, 1) num_threads(T)
    for (size_t p = 0; p < P.size(); p++) {
      int i = P[p].first, j = P[p].second, t = omp_get_thread_num(); Aln m; int split = 0; char prev = 0; const string &a = R[i], &b = R2[j]; vector<int32_t> mate(S[i].size(), -1); int32_t x = 0, y = 0;
      for (size_t c = 0; c < W; c++) { // split: a gap counts again after a column where both rows have a gap
        bool ga = a[c] == '-', gb = b[c] == '-'; char o = ga && gb ? 'B' : ga ? 'I' : gb ? 'D' : a[c] == b[c] ? 'M' : 'X'; if ((o == 'I' || o == 'D') && o != prev) split++; prev = o; if (o != 'B') m.op.push_back(o); if (o == 'M') mate[x] = y; x += !ga; y += !gb;
      }
      measure(m); Aln w = A[t].align(S[i], S2[j]), e = E[t].align(S[i], S2[j]); int32_t common = 0, cg = 0; x = y = 0; const vector<char> &o = w.op; long L = o.size(); vector<int> pf(L + 1, 0); for (long c = 0; c < L; c++) pf[c + 1] = pf[c] + (o[c] == 'M'); vector<char> good(L, 0); { long last = 0; for (long c = 0; c + 64 <= L; c++) if (pf[c + 64] - pf[c] >= 45) { for (long q = max(c, last); q < c + 64; q++) good[q] = 1; last = c + 64; } }
      for (long c = 0; c < L; c++) { if (o[c] == 'M' && mate[x] == y) { common++; cg += good[c]; } x += o[c] != 'I'; y += o[c] != 'D'; }
      int32_t v[NC] = {ri, i, j, (int32_t)S[i].size(), (int32_t)S[j].size(), m.M, m.X, m.G, m.g, split, m.longest, m.run20, m.good45, m.good48, (int32_t)w.pen, w.M, w.X, w.G, w.g, w.longest, w.inner, w.end, w.run20, w.good45, w.good48, e.X + e.G, e.M, e.X, e.g, common, cg}; copy(v, v + NC, out.begin() + p * NC);
    }
    fwrite(out.data(), 4, out.size(), fb); np += P.size(); vector<string> H; for (auto &h : hap) H.push_back(h.first); int nh = H.size(); vector<vector<uint8_t>> C(nh, vector<uint8_t>(W * 5, 0)); vector<long> len(nh, 0);
    for (int h = 0; h < nh; h++) for (int r : hap[H[h]]) for (size_t c = 0; c < W; c++) if (R[r][c] != '-') { const char *q = strchr("ACGT", R[r][c]); C[h][c * 5 + (q ? q - "ACGT" : 4)]++; len[h]++; }
    #pragma omp parallel for schedule(dynamic, 1) num_threads(T) ordered
    for (int h = 0; h < nh; h++) {
      string s; for (int k = h; k < nh; k++) { long rule = 0, set = 0; for (size_t c = 0; c < W; c++) { int pm = 0, ca = 0, cb = 0, sm = 0; for (int q = 0; q < 5; q++) { int u = C[h][c * 5 + q], v = C[k][c * 5 + q]; pm += u * v; ca += u; cb += v; sm += min(u, v); } rule += min(pm, min(ca, cb)); set += sm; } s += region + "\t" + H[h] + "\t" + H[k] + "\t" + to_string(hap[H[h]].size()) + "\t" + to_string(hap[H[k]].size()) + "\t" + to_string(len[h]) + "\t" + to_string(len[k]) + "\t" + to_string(rule) + "\t" + to_string(set) + "\n"; }
      #pragma omp ordered
      fputs(s.c_str(), fh);
    }
    fflush(fb); cerr << now() << " " << region << " " << n << " sequences " << P.size() << " pairs " << np << " so far, " << chrono::duration<double>(chrono::steady_clock::now() - t0).count() << " s" << endl;
  }
  fclose(fb); fclose(fh); fclose(fn); cerr << now() << " end: " << ri + 1 << " regions, " << np << " pairs, " << lower << " lower-case letters" << endl;
}
