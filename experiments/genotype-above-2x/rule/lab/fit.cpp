// Fit of every read pair of a region to every candidate, the input of the score of units.py.
//   fit graph GRAPH.gfa   READS.tsv.gz OUT.bin [name=value ...]   reads of feat/reads/graph[-wfmash], candidates = P lines
//   fit syng  WALKS.tsv   READS.tsv.gz OUT.bin [name=value ...]   reads of feat/reads/syng, candidates = W lines with positions
//   READS = tile: virtual read pairs without errors, one every "step" bases of every candidate (2 x 150 bases, "mean" apart), the "people" of OUT.bin are then the candidates and a pair counts "step"
// A placement of a read on a candidate has a cost in nats: edits and clipped bases (graph), or syncmers of the read that miss on the candidate, "skip" each, and syncmers of the candidate in the span of the read that the read lacks, "gone" each, and syncmers of the read that no candidate holds, "none" each (SYNG).
// Fit of a pair to a candidate = sum over the placements of both mates that face each other at a plausible distance of exp(-cost), divided by the best placement on any candidate,
// so 1 = one copy that fits as well as the best place, 2 = two such copies. A mate that the candidate does not hold costs "miss" more than its best place, mates that do not face each other cost "imp" (mm = 1: only when the candidate holds both mates).
// OUT.bin: int64 H, R, P, NNZ | int64 length[H] | uint8 row[R][H + 1] (code of the fit, last byte = code of the best cost) | int64 ptr[P + 1] | int32 row_id[NNZ] | int32 count[NNZ] | names of the candidates and people, one per line
// code = round((ln fit + 9) / 0.05), 0 = under e^-9. Code of the best cost = round(cost / 0.1), at most 255.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std; using i64 = int64_t;
static void die(const string& m) { fprintf(stderr, "fit: %s\n", m.c_str()); exit(1); }
struct Par { map<string, double> v = {{"edit", 4}, {"gapo", 4}, {"gape", 0.5}, {"clip0", 4}, {"clip", 0.4}, {"miss", 4}, {"imp", 6}, {"mean", 450}, {"sd", 110}, {"lo", 100}, {"hi", 1000}, {"pair", 1}, {"mm", 0}, {"skip", 3}, {"diag", 30}, {"cap", 1e9}, {"step", 10}, {"gone", 0}, {"none", 0}, {"single", 1}, {"near", 1}};
  double operator[](const char* k) const { auto i = v.find(k); if (i == v.end()) die(string("no parameter ") + k); return i->second; } } par;
struct Pl { int c; i64 b, e; bool fwd; double cost; };           // placement: candidate, first and last base of the read without its clips, strand, cost
struct Frag { vector<Pl> m[2]; double best[2] = {1e18, 1e18}; };
static vector<string> cut(char* l, char c) { vector<string> f; char* p = l; for (char* q = l;; q++) if (*q == c || !*q || *q == '\n') { f.emplace_back(p, q - p); if (*q != c) break; p = q + 1; } return f; }
static vector<string> names; static vector<i64> len;

// graph: walks of the candidates, places of a path on them
struct Walk { vector<int> n; vector<i64> off; };
static vector<Walk> W; static vector<vector<pair<int, int>>> occ;   // node: (candidate, index)
struct At { int c; i64 base; bool fwd; };
static void graph(const char* f) {
  FILE* h = fopen(f, "r"); if (!h) die(string("cannot open ") + f);
  char* L = 0; size_t cap = 0; ssize_t m; vector<i64> nl; map<string, vector<int>> P;
  while ((m = getline(&L, &cap, h)) > 0) {
    if (L[m - 1] == '\n') L[--m] = 0;
    if (L[0] == 'S') { auto x = cut(L, '\t'); size_t i = stoul(x[1]); if (i >= nl.size()) nl.resize(i + 1, 0); nl[i] = x[2].size(); }
    else if (L[0] == 'P') { char* a = strchr(L + 2, '\t'); *a = 0; string n = L + 2; char* s = a + 1; char* t = strchr(s, '\t'); if (t) *t = 0; auto& v = P[n]; while (*s) { char* q; int k = strtol(s, &q, 10); v.push_back(*q == '+' ? k : -k); s = q + 1; if (*s == ',') s++; } }
    else if (L[0] == 'W') die("W line in the graph");
  }
  fclose(h); occ.resize(nl.size());
  for (auto& x : P) { Walk w; w.n = x.second; w.off.push_back(0); for (size_t i = 0; i < w.n.size(); i++) { w.off.push_back(w.off.back() + nl[abs(w.n[i])]); occ[abs(w.n[i])].push_back({(int)W.size(), (int)i}); } names.push_back(x.first); len.push_back(w.off.back()); W.push_back(move(w)); }
}
static vector<At> places(const string& p) {
  vector<int> x; const char* s = p.c_str(); while (*s) { char* q; int k = strtol(s + 1, &q, 10); x.push_back(*s == '>' ? k : -k); s = q; }
  vector<At> o;
  for (auto& a : occ.at(abs(x[0]))) { auto& w = W[a.first]; int i = a.second, K = x.size(), n = w.n.size(), t = 0;
    if (w.n[i] == x[0]) { while (t < K && i + t < n && w.n[i + t] == x[t]) t++; if (t == K) o.push_back({a.first, w.off[i], true}); }
    else { while (t < K && i - t >= 0 && w.n[i - t] == -x[t]) t++; if (t == K) o.push_back({a.first, w.off[i + 1], false}); } }
  return o;
}
// SYNG: syncmers of the candidates with their positions
struct Sy { int c; i64 p; bool fwd; };
static unordered_map<int, vector<Sy>> syn; static vector<vector<i64>> pos;   // syncmer: places, candidate: positions of its syncmers in order
static void walks(const char* f) {
  unordered_map<int, char> mask; if (const char* mf = getenv("FIT_MASK")) { FILE* q = fopen(mf, "r"); if (!q) die("cannot open the mask"); int k; while (fscanf(q, "%d", &k) == 1) mask[k] = 1; fclose(q); }
  FILE* h = fopen(f, "r"); if (!h) die(string("cannot open ") + f);
  char* L = 0; size_t cap = 0; ssize_t m;
  while ((m = getline(&L, &cap, h)) > 0) { if (L[0] != 'W') continue; auto x = cut(L, '\t'); int c = names.size(); i64 a = stoll(x[2]), b = stoll(x[3]); names.push_back(x[1] + ":" + x[2] + "-" + x[3] + "(" + x[4] + ")"); len.push_back(b - a); pos.emplace_back();
    const char* s = x[5].c_str(); while (*s) { char* q; int k = strtol(s, &q, 10); i64 p = strtoll(q + 1, &q, 10); if (!mask.count(abs(k))) { syn[abs(k)].push_back({c, p - a, k > 0}); pos.back().push_back(p - a); } s = *q ? q + 1 : q; } sort(pos.back().begin(), pos.back().end()); }
  fclose(h);
}

static vector<string> people; static vector<i64> ptr = {0}; static vector<int> nid, ncount; static vector<string> rows; static unordered_map<string, int> rid;
static size_t n_frag = 0, n_both = 0, n_line = 0, n_rec = 0, n_place = 0, n_less = 0, n_more = 0, n_single = 0;
static double gd(double d) { static const double mean = par["mean"], sd = par["sd"], lo = par["lo"], hi = par["hi"]; if (d < lo || d > hi) return 0; if (sd <= 0) return 1; double z = (d - mean) / sd; return exp(-z * z / 2); }
static string row(Frag& f) {   // fits of one pair to all candidates
  int H = names.size(); vector<double> S(H, 0); vector<int> at[2]; double wm = 0; bool both = f.best[0] < 1e17 && f.best[1] < 1e17 && par["pair"] > 0, any0 = f.best[0] < 1e17;
  if (!both) { int m = any0 ? 0 : 1; double miss = exp(-par["miss"]); vector<double> s(H, 0); for (auto& p : f.m[m]) { double w = exp(-(p.cost - f.best[m])); s[p.c] += w; } for (int c = 0; c < H; c++) S[c] = max(s[c], miss); wm = 1; }
  else {
    if (par["near"] <= 0) { static const double ms = exp(-par["miss"]); vector<double> s[2]; for (int m = 0; m < 2; m++) { s[m].assign(H, 0); for (auto& p : f.m[m]) s[m][p.c] += exp(-(p.cost - f.best[m])); } for (int c = 0; c < H; c++) S[c] = min(max(s[0][c], ms), max(s[1][c], ms)); wm = 1; }
    else {
    static const double miss = exp(-par["miss"]), imp = exp(-par["imp"]), one = par["mm"] > 0 ? 1 : imp;
    for (int m = 0; m < 2; m++) { sort(f.m[m].begin(), f.m[m].end(), [](const Pl& a, const Pl& b) { return a.c < b.c; }); at[m].assign(H + 1, f.m[m].size()); for (int i = (int)f.m[m].size() - 1; i >= 0; i--) at[m][f.m[m][i].c] = i; for (int c = H - 1; c >= 0; c--) at[m][c] = min(at[m][c], at[m][c + 1]); }
    vector<double> alone(H);
    for (int c = 0; c < H; c++) { double w[2] = {miss, miss}, s = 0;
      for (int m = 0; m < 2; m++) for (int i = at[m][c]; i < at[m][c + 1]; i++) w[m] = max(w[m], exp(-(f.m[m][i].cost - f.best[m])));
      for (int i = at[0][c]; i < at[0][c + 1]; i++) for (int j = at[1][c]; j < at[1][c + 1]; j++) { auto &a = f.m[0][i], &b = f.m[1][j]; if (a.fwd == b.fwd) continue; double g = gd(a.fwd ? b.e - a.b : a.e - b.b); if (g <= 0) continue; double q = exp(-(a.cost - f.best[0]) - (b.cost - f.best[1])) * g; s += q; wm = max(wm, q); }
      alone[c] = (at[0][c] < at[0][c + 1] && at[1][c] < at[1][c + 1] ? imp : one) * w[0] * w[1]; S[c] = s; }
    for (int c = 0; c < H; c++) { S[c] = max(S[c], alone[c]); wm = max(wm, alone[c]); } } }
  string o(H + 1, 0); for (int c = 0; c < H; c++) { double q = (log(S[c] / wm) + 9) / 0.05; o[c] = (char)(unsigned char)max(0., min(255., round(q))); }
  double k = (any0 ? f.best[0] : 0) + (f.best[1] < 1e17 ? f.best[1] : 0); o[H] = (char)(unsigned char)min(255., round(k / 0.1)); return o;
}
static void flush(vector<Frag>& F) {
  map<int, int> n; for (auto& f : F) { if (f.best[0] > 1e17 && f.best[1] > 1e17) continue; n_frag++; n_both += f.best[0] < 1e17 && f.best[1] < 1e17;
    if (par["pair"] > 0 || f.best[0] > 1e17 || f.best[1] > 1e17) { string r = row(f); auto z = rid.emplace(r, rows.size()); if (z.second) rows.push_back(r); n[z.first->second]++; }
    else for (int m = 0; m < 2; m++) { Frag g; g.m[m] = f.m[m]; g.best[m] = f.best[m]; string r = row(g); auto z = rid.emplace(r, rows.size()); if (z.second) rows.push_back(r); n[z.first->second]++; } }
  for (auto& x : n) { nid.push_back(x.first); ncount.push_back(x.second); } ptr.push_back(nid.size()); F.clear();
}
static void add(Frag& f, int m, const Pl& p) {   // the same place in two lines (clips written on the two strands) counts once
  for (auto& q : f.m[m]) if (q.c == p.c && q.fwd == p.fwd && llabs(q.b - p.b) <= 2) { q.cost = min(q.cost, p.cost); f.best[m] = min(f.best[m], p.cost); return; }
  f.m[m].push_back(p); f.best[m] = min(f.best[m], p.cost);
}
static vector<pair<i64, int>> line_of(int c) { vector<pair<i64, int>> o; for (auto& x : syn) for (auto& a : x.second) if (a.c == c) o.push_back({a.p, a.fwd ? x.first : -x.first}); sort(o.begin(), o.end()); return o; }
struct Hit { int c; bool fwd; i64 d; int q; };
static void chain(vector<Hit>& hit, int n, int no, i64 rl, Frag& g, int mt) {   // SYNG: one place = the same distance from the start of the read, up to small gaps
  static const double sk = par["skip"], go = par["gapo"], cp = par["cap"], gn = par["gone"], nn = par["none"]; static const i64 dg = par["diag"];
  sort(hit.begin(), hit.end(), [](const Hit& a, const Hit& b) { return a.c != b.c ? a.c < b.c : a.fwd != b.fwd ? a.fwd < b.fwd : a.d < b.d; });
  for (size_t i = 0, j; i < hit.size(); i = j) { for (j = i + 1; j < hit.size() && hit[j].c == hit[i].c && hit[j].fwd == hit[i].fwd && hit[j].d - hit[j - 1].d <= dg; j++) {}
    vector<int> q; for (size_t u = i; u < j; u++) q.push_back(hit[u].q);
    sort(q.begin(), q.end()); int got = unique(q.begin(), q.end()) - q.begin(); i64 d = hit[(i + j) / 2].d; bool w = hit[i].fwd; auto& P = pos[hit[i].c]; i64 b = w ? d : d - rl; i64 in = upper_bound(P.begin(), P.end(), b + rl - 63) - lower_bound(P.begin(), P.end(), b); g.m[mt].push_back({hit[i].c, w ? d : d - rl, w ? d + rl : d, w, min(nn * no + sk * (n - got) + gn * max<i64>(0, in - got) + (hit[j - 1].d > hit[i].d ? go : 0), cp)}); g.best[mt] = min(g.best[mt], g.m[mt].back().cost); }   // places of one read are over "diag" bases apart, so none is there twice
}
static void tile(bool gr) {   // virtual pairs of every candidate
  if (par["pair"] <= 0) die("virtual pairs need pair=1");
  int H = names.size(); i64 st = par["step"], ins = par["mean"], rl = 150; unordered_map<string, vector<At>> cache; unordered_map<string, int> seen;   // two mates with the same nodes or syncmers at the same bases: the same row
  for (int c = 0; c < H; c++) { people.push_back(names[c]); vector<pair<i64, int>> sy; if (!gr) sy = line_of(c); map<int, int> n;
    struct Read { i64 a = 0; size_t i = 0; string k; vector<pair<int, i64>> s; } R[2];
    auto look = [&](Read& r, i64 a) { r.a = a; r.k.clear(); r.s.clear(); i64 b = a + rl; if (a < 0 || b > len[c]) return;
      if (gr) { auto& w = W[c]; r.i = upper_bound(w.off.begin(), w.off.end(), a) - w.off.begin() - 1; for (size_t j = r.i; j < w.n.size() && w.off[j] < b; j++) r.k += (w.n[j] > 0 ? ">" : "<") + to_string(abs(w.n[j])); }
      else for (auto x = lower_bound(sy.begin(), sy.end(), make_pair(a, INT32_MIN)); x != sy.end() && x->first + 63 <= b; x++) { r.s.push_back({x->second, x->first - a}); r.k += to_string(x->second) + ":" + to_string(x->first - a) + ","; } };
    auto place = [&](Read& r, Frag& f, int m) { if (r.k.empty()) return;
      if (gr) { auto& w = W[c]; auto z = cache.find(r.k); if (z == cache.end()) z = cache.emplace(r.k, places(r.k)).first; i64 ps = r.a - w.off[r.i], pn = ps + rl; for (auto& t : z->second) add(f, m, {t.c, t.fwd ? t.base + ps : t.base - pn, t.fwd ? t.base + pn : t.base - ps, t.fwd == (m == 0), 0}); }
      else { static vector<Hit> hit; hit.clear(); int q = 0; for (auto& x : r.s) { q++; for (auto& t : syn[abs(x.first)]) { bool w = t.fwd == (x.first > 0); hit.push_back({t.c, w, w ? t.p - x.second : t.p + 63 + x.second, q}); } } chain(hit, q, 0, rl, f, m); if (m) for (auto& t : f.m[m]) t.fwd = !t.fwd; } };
    for (i64 x = -(ins - rl); x + rl <= len[c]; x += st) { look(R[0], x); look(R[1], x + ins - rl); if (R[0].k.empty() && R[1].k.empty()) continue; string k;
      for (auto& r : R) k += r.k + (gr && !r.k.empty() ? ":" + to_string(r.a - W[c].off[r.i]) : "") + "|";
      auto z = seen.find(k); if (z == seen.end()) { Frag f; place(R[0], f, 0); place(R[1], f, 1); string o = row(f); auto y = rid.emplace(o, rows.size()); if (y.second) rows.push_back(o); if (seen.size() > 500000) seen.clear(); z = seen.emplace(k, y.first->second).first; }
      n[z->second]++; n_frag++; n_both += !R[0].k.empty() && !R[1].k.empty(); }
    for (auto& x : n) { nid.push_back(x.first); ncount.push_back(x.second * st); } ptr.push_back(nid.size()); }
}
int main(int c, char** v) {
  if (c < 5) die("usage: fit graph|syng CANDIDATES READS.tsv.gz OUT.bin [name=value ...]");
  bool gr = !strcmp(v[1], "graph"); for (int i = 5; i < c; i++) { char* e = strchr(v[i], '='); if (!e || !par.v.count(string(v[i], e - v[i]))) die(string("bad parameter ") + v[i]); par.v[string(v[i], e - v[i])] = atof(e + 1); }
  if (gr) graph(v[2]); else walks(v[2]);
  int H = names.size(); bool vt = !strcmp(v[3], "tile"); if (vt) tile(gr);
  FILE* h = vt ? fopen("/dev/null", "r") : popen((string("gzip -dc ") + v[3]).c_str(), "r"); if (!h) die("cannot read the reads");
  char* L = 0; size_t cap = 0; ssize_t m; vector<Frag> F; unordered_map<string, int> fid; string who, last; int cur = -1; unordered_map<string, vector<At>> cache; bool head = true;
  const double pe = par["edit"], go = par["gapo"], ge = par["gape"], c0 = par["clip0"], c1 = par["clip"], cp = par["cap"];
  while ((m = getline(&L, &cap, h)) > 0) {
    if (L[m - 1] == '\n') L[--m] = 0;
    if (head) { head = false; continue; }
    char* f[12]; int k = 0; char* p = L; int nf = gr ? 12 : 5; while (k < nf) { f[k++] = p; p = strchr(p, '\t'); if (!p) break; *p++ = 0; } if (k != nf) die("short line in the reads");
    if (who != f[0]) { if (!who.empty()) flush(F); who = f[0]; people.push_back(who); fid.clear(); last.clear(); }
    if (last != f[1]) { last = f[1]; auto z = fid.emplace(last, F.size()); if (z.second) F.emplace_back(); cur = z.first->second; }
    Frag& g = F[cur]; int mt = f[2][0] == '2'; n_line++; if (f[2][0] == '0' && par["single"] <= 0) { n_single++; continue; }
    if (gr) {
      i64 rl = atoll(f[3]), qs = atoll(f[4]), qe = atoll(f[5]), ps = atoll(f[7]), pn = atoll(f[8]), ed = atoll(f[10]), rec = atoll(f[11]); auto z = cache.find(f[6]); if (z == cache.end()) z = cache.emplace(f[6], places(f[6])).first;
      i64 gap = llabs((pn - ps) - (qe - qs)); if (gap > ed) gap = ed; double k0 = pe * (ed - gap) + (gap ? go + ge * gap : 0); n_rec += rec; n_place += z->second.size(); n_less += (i64)z->second.size() < rec; n_more += (i64)z->second.size() > rec;
      for (auto& a : z->second) { i64 b = a.fwd ? a.base + ps : a.base - pn, e = a.fwd ? a.base + pn : a.base - ps, l = min(qs, b), r = min(rl - qe, len[a.c] - e); double k = k0 + (l > 0 ? c0 + c1 * l : 0) + (r > 0 ? c0 + c1 * r : 0); add(g, mt, {a.c, b - qs, e + rl - qe, a.fwd, min(k, cp)}); }
    } else {
      i64 rl = atoll(f[3]); static vector<Hit> hit; hit.clear(); const char* s = f[4]; int n = 0, no = 0;
      while (*s) { char* q; int k = strtol(s, &q, 10); i64 x = strtoll(q + 1, &q, 10); s = *q ? q + 1 : q; auto z = syn.find(abs(k)); if (z == syn.end()) { no++; continue; } n++; for (auto& a : z->second) { bool w = a.fwd == (k > 0); hit.push_back({a.c, w, w ? a.p - x : a.p + 63 + x, n}); } }
      if (n) chain(hit, n, no, rl, g, mt);
    }
  }
  if (!who.empty()) flush(F);
  if (vt ? fclose(h) : pclose(h)) die("cannot unpack the reads");
  FILE* o = fopen(v[4], "wb"); if (!o) die(string("cannot write ") + v[4]); i64 hd[4] = {H, (i64)rows.size(), (i64)people.size(), (i64)nid.size()}; fwrite(hd, 8, 4, o); fwrite(len.data(), 8, H, o);
  for (auto& r : rows) fwrite(r.data(), 1, H + 1, o);
  fwrite(ptr.data(), 8, ptr.size(), o); fwrite(nid.data(), 4, nid.size(), o); fwrite(ncount.data(), 4, ncount.size(), o); for (auto& n : names) fprintf(o, "%s\n", n.c_str()); for (auto& n : people) fprintf(o, "%s\n", n.c_str()); if (fclose(o)) die("cannot write the output");
  printf("%s candidates %d people %zu lines %zu pairs %zu with_both_mates %zu records %zu places %zu lines_with_fewer_places %zu lines_with_more_places %zu rows %zu entries %zu lines_without_mate %zu\n", v[4], H, people.size(), n_line, n_frag, n_both, n_rec, n_place, n_less, n_more, rows.size(), nid.size(), n_single);
}
