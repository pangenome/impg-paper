// How well every read pair of a region fits every candidate sequence (RULE.md, steps 1 and 2), for the reads of all people of a test or for virtual read pairs of the candidates.
//   fit graph GRAPH.gfa READS.tsv.gz|virtual OUT.bin              reads of feat/reads/graph or graph-wfmash, candidates = P lines
//   fit syng  WALKS.tsv READS.tsv.gz|virtual OUT.bin MASKED.txt   reads of feat/reads/syng, candidates = W lines, MASKED.txt = syncmers that impg leaves out, one per line
// OUT.bin: int64 H, R, P, N | int64 length[H] | uint8 row[R][H + 1] | int64 ptr[P + 1] | int32 row_id[N] | int32 count[N] | names of the H candidates and of the P people, one per line
//   row = one distinct fit: code round((ln S + 9) / 0.05) per candidate, 0 when S is under e^-9, last byte = round(10 C), at most 255. The person p has count[q] pairs with the fit row_id[q], q = ptr[p] .. ptr[p + 1] - 1
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
using namespace std; using i64 = int64_t;
const double MISMATCH = 2, OPEN = 4, BASE = 0.4, ABSENT = 3;                   // cost in nats: a mismatch, a gap or clipped end, each of its bases, a syncmer of the read that the place lacks
const double MISS = exp(-4.); const i64 NEAR = 100, FAR = 1000;                // least fit of a mate, bases from outer end to outer end of two mates that face each other
const i64 READ = 150, INSERT = 450, STEP = 30, K = 63; const double NONE = 1e18;   // virtual pairs: read, outer distance, one every STEP bases. K = bases of a syncmer
static void die(const string& m) { fprintf(stderr, "fit: %s\n", m.c_str()); exit(1); }
struct Place { int c; i64 b, e; bool fwd; double cost; };                      // candidate, first and last base of the whole read there, strand
struct Pair { vector<Place> m[2]; double best[2] = {NONE, NONE}; void add(int k, const Place& p) { m[k].push_back(p); best[k] = min(best[k], p.cost); } };
struct At { int c; i64 base; bool fwd; };                                      // a node path or a syncmer on a candidate
static vector<string> names, people, rows; static vector<i64> len, ptr = {0}; static vector<int> ids, counts; static unordered_map<string, int> known; static i64 pairs_seen = 0;
static vector<string> split(char* l, char c) { vector<string> f; for (char* q = l;; q++) if (*q == c || !*q || *q == '\n') { f.emplace_back(l, q - l); if (*q != c) return f; l = q + 1; } }

// candidates of a graph
struct Walk { vector<int> n; vector<i64> off; };
static vector<Walk> W; static vector<vector<pair<int, int>>> on;               // on[node] = (candidate, index in its walk)
static void read_graph(const char* f) {
  FILE* h = fopen(f, "r"); if (!h) die(string("cannot open ") + f);
  char* L = 0; size_t cap = 0; ssize_t m; vector<i64> bases; map<string, vector<int>> P;
  while ((m = getline(&L, &cap, h)) > 0) {
    if (L[0] == 'S') { auto x = split(L, '\t'); size_t i = stoul(x[1]); if (i >= bases.size()) bases.resize(i + 1, 0); bases[i] = x[2].size(); }
    if (L[0] == 'P') { auto x = split(L, '\t'); for (auto& s : split(&x[2][0], ',')) P[x[1]].push_back(s.back() == '+' ? stoi(s) : -stoi(s)); }
    if (L[0] == 'W') die("W line in the graph");
  }
  fclose(h); on.resize(bases.size());
  for (auto& x : P) { Walk w; w.n = x.second; w.off = {0}; for (size_t i = 0; i < w.n.size(); i++) { w.off.push_back(w.off.back() + bases[abs(w.n[i])]); on[abs(w.n[i])].push_back({(int)W.size(), (int)i}); } names.push_back(x.first); len.push_back(w.off.back()); W.push_back(w); }
}
static const vector<At>& places(const string& path) {                          // every occurrence of a node path on the candidates, both strands. base = where the path starts, in its direction
  static unordered_map<string, vector<At>> seen; static size_t kept = 0; auto z = seen.find(path); if (z != seen.end()) return z->second; if (kept > 50000000) seen.clear(), kept = 0;
  vector<int> x; for (const char* s = path.c_str(); *s;) { char* q; int k = strtol(s + 1, &q, 10); x.push_back(*s == '>' ? k : -k); s = q; }
  vector<At> o; int k = x.size();
  for (auto& a : on.at(abs(x[0]))) { auto& w = W[a.first]; int i = a.second, n = w.n.size(), t = 0;
    if (w.n[i] == x[0]) { while (t < k && i + t < n && w.n[i + t] == x[t]) t++; if (t == k) o.push_back({a.first, w.off[i], true}); }
    else { while (t < k && i - t >= 0 && w.n[i - t] == -x[t]) t++; if (t == k) o.push_back({a.first, w.off[i + 1], false}); } }
  kept += o.size(); return seen.emplace(path, o).first->second;
}
static void graph_read(Pair& p, int mate, const string& path, i64 rl, i64 qs, i64 qe, i64 ps, i64 pe, i64 edits) {   // one alignment: bases qs to qe of the read on bases ps to pe of the path
  i64 gap = min<i64>(llabs((pe - ps) - (qe - qs)), edits); double k = MISMATCH * (edits - gap) + (gap ? OPEN + BASE * gap : 0);
  static vector<vector<int>> by; by.resize(W.size()); auto& O = p.m[mate]; for (size_t i = 0; i < O.size(); i++) by[O[i].c].push_back(i);   // places so far, by candidate
  for (auto& a : places(path)) { i64 b = a.fwd ? a.base + ps : a.base - pe, e = a.fwd ? a.base + pe : a.base - ps, l = min(qs, b), r = min(rl - qe, len[a.c] - e); double c = k + (l > 0 ? OPEN + BASE * l : 0) + (r > 0 ? OPEN + BASE * r : 0); Place q = {a.c, b - qs, e + rl - qe, a.fwd, c}; bool old = false;
    for (int i : by[q.c]) if (auto& o = O[i]; o.fwd == q.fwd && llabs(o.b - q.b) <= 2) { o.cost = min(o.cost, c); p.best[mate] = min(p.best[mate], c); old = true; break; }   // the same place in two lines
    if (!old) { by[q.c].push_back(O.size()); p.add(mate, q); } }
  for (auto& o : O) by[o.c].clear();
}
// candidates of a SYNG index
static unordered_map<int, vector<At>> syncmer; static vector<vector<pair<i64, int>>> line;   // line[candidate] = its syncmers in order, with a sign
static void read_walks(const char* f, const char* masked) {
  FILE* h = fopen(masked, "r"); if (!h) die("cannot open the masked syncmers"); unordered_set<int> mask; int k; while (fscanf(h, "%d", &k) == 1) mask.insert(k); fclose(h);
  h = fopen(f, "r"); if (!h) die(string("cannot open ") + f); char* L = 0; size_t cap = 0; ssize_t m;
  while ((m = getline(&L, &cap, h)) > 0) { if (L[0] != 'W') continue; auto x = split(L, '\t'); int c = names.size(); i64 a = stoll(x[2]), b = stoll(x[3]); names.push_back(x[1] + ":" + x[2] + "-" + x[3] + "(" + x[4] + ")"); len.push_back(b - a); line.emplace_back();
    for (const char* s = x[5].c_str(); *s;) { char* q; int n = strtol(s, &q, 10); i64 p = strtoll(q + 1, &q, 10) - a; if (!mask.count(abs(n))) { syncmer[abs(n)].push_back({c, p, n > 0}); line[c].push_back({p, n}); } s = *q ? q + 1 : q; }
    sort(line[c].begin(), line[c].end()); }
  fclose(h);
}
static void syng_read(Pair& p, int mate, const vector<pair<int, i64>>& read, i64 rl) {   // syncmers of a read with their positions. One place = the syncmers that lie as far apart there as in the read
  struct Hit { int c; bool fwd; i64 d; int q; }; static vector<Hit> h; h.clear(); int n = 0;
  for (auto& x : read) { auto z = syncmer.find(abs(x.first)); if (z == syncmer.end()) continue; n++; for (auto& a : z->second) { bool w = a.fwd == (x.first > 0); h.push_back({a.c, w, w ? a.base - x.second : a.base + K + x.second, n}); } }
  sort(h.begin(), h.end(), [](const Hit& a, const Hit& b) { return a.c != b.c ? a.c < b.c : a.fwd != b.fwd ? a.fwd < b.fwd : a.d < b.d; });
  for (size_t i = 0, j; i < h.size(); i = j) { for (j = i + 1; j < h.size() && h[j].c == h[i].c && h[j].fwd == h[i].fwd && h[j].d == h[i].d; j++) {}
    unordered_set<int> got; for (size_t u = i; u < j; u++) got.insert(h[u].q); i64 d = h[i].d; bool w = h[i].fwd; p.add(mate, {h[i].c, w ? d : d - rl, w ? d + rl : d, w, ABSENT * (n - (int)got.size())}); }
}

static int fit(Pair& p) {   // row of the fits of one read pair to all candidates, S and C of RULE.md
  int H = names.size(); vector<double> S(H, 0), w[2]; double top = 0, C = 0; bool both = p.best[0] < NONE && p.best[1] < NONE;
  for (int m = 0; m < 2; m++) if (p.best[m] < NONE) { C += p.best[m]; w[m].assign(H, MISS); for (auto& a : p.m[m]) { double f = exp(p.best[m] - a.cost); if (both) w[m][a.c] = max(w[m][a.c], f); else S[a.c] += f; } }
  if (!both) { for (auto& s : S) s = max(s, MISS); top = 1; }
  else { static vector<vector<Place*>> at; at.resize(H); for (auto& x : at) x.clear(); for (auto& b : p.m[1]) at[b.c].push_back(&b);
    for (auto& a : p.m[0]) for (auto b : at[a.c]) { if (a.fwd == b->fwd) continue; i64 d = a.fwd ? b->e - a.b : a.e - b->b; if (d < NEAR || d > FAR) continue; double f = exp(p.best[0] - a.cost + p.best[1] - b->cost); S[a.c] += f; top = max(top, f); }
    for (int c = 0; c < H; c++) { double f = MISS * w[0][c] * w[1][c]; S[c] = max(S[c], f); top = max(top, f); } }
  string r(H + 1, 0); for (int c = 0; c < H; c++) r[c] = (char)(unsigned char)max(0., min(255., round((log(S[c] / top) + 9) / 0.05)));
  r[H] = (char)(unsigned char)min(255., round(C / 0.1)); auto z = known.emplace(r, rows.size()); if (z.second) rows.push_back(r); pairs_seen++; return z.first->second;
}
static void close_person(map<int, int>& n) { for (auto& x : n) { ids.push_back(x.first); counts.push_back(x.second); } ptr.push_back(ids.size()); n.clear(); }
static void real_reads(const char* f, bool graph) {
  FILE* h = popen((string("gzip -dc ") + f).c_str(), "r"); if (!h) die("cannot read the reads"); char* L = 0; size_t cap = 0; ssize_t m; bool head = true; string who; vector<Pair> P; unordered_map<string, int> at; map<int, int> n;
  auto flush = [&] { for (auto& p : P) if (p.best[0] < NONE || p.best[1] < NONE) n[fit(p)]++; close_person(n); P.clear(); at.clear(); };
  while ((m = getline(&L, &cap, h)) > 0) { if (head) { head = false; continue; }
    auto x = split(L, '\t'); if (x.size() != (graph ? 12 : 5)) die("a line of the reads has another number of columns");
    if (who != x[0]) { if (!who.empty()) flush(); who = x[0]; people.push_back(who); }
    auto z = at.emplace(x[1], P.size()); if (z.second) P.emplace_back(); Pair& p = P[z.first->second]; int mate = x[2] == "2"; i64 rl = stoll(x[3]);
    if (graph) graph_read(p, mate, x[6], rl, stoll(x[4]), stoll(x[5]), stoll(x[7]), stoll(x[8]), stoll(x[10]));
    else { vector<pair<int, i64>> r; for (auto& s : split(&x[4][0], ',')) r.push_back({stoi(s), stoll(s.substr(s.find(':') + 1))}); syng_read(p, mate, r, rl); } }
  if (!who.empty()) flush();
  if (pclose(h)) die("cannot unpack the reads");
}
static void virtual_reads(bool graph) {   // read pairs without errors, one every STEP bases of every candidate, also those with one mate outside. Pairs with the same nodes or syncmers at the same bases have the same fit
  unordered_map<string, int> seen;
  for (int c = 0; c < (int)names.size(); c++) { map<int, int> n; people.push_back(names[c]);
    for (i64 x = READ - INSERT; x + READ <= len[c]; x += STEP) { string key; struct { i64 a = 0, first = 0; string path; vector<pair<int, i64>> s; } R[2];
      for (int m = 0; m < 2; m++) { auto& r = R[m]; i64 a = r.a = m ? x + INSERT - READ : x, b = a + READ; if (a >= 0 && b <= len[c]) {
          if (graph) { auto& w = W[c]; size_t i = upper_bound(w.off.begin(), w.off.end(), a) - w.off.begin() - 1; r.first = a - w.off[i]; for (; i < w.n.size() && w.off[i] < b; i++) r.path += (w.n[i] > 0 ? '>' : '<') + to_string(abs(w.n[i])); if (!r.path.empty()) key += r.path + ":" + to_string(r.first); }
          else for (auto y = lower_bound(line[c].begin(), line[c].end(), make_pair(a, INT32_MIN)); y != line[c].end() && y->first + K <= b; y++) { r.s.push_back({y->second, y->first - a}); key += to_string(y->second) + ":" + to_string(y->first - a) + ","; } }
        key += '|'; }
      if (key == "||") continue;
      auto z = seen.find(key); if (z == seen.end()) { Pair p; for (int m = 0; m < 2; m++) { auto& r = R[m]; if (!r.path.empty()) graph_read(p, m, r.path, READ, 0, READ, r.first, r.first + READ, 0); if (!r.s.empty()) syng_read(p, m, r.s, READ); }
        for (auto& a : p.m[1]) a.fwd = !a.fwd;   // the second mate reads the other strand
        z = seen.emplace(key, fit(p)).first; }
      n[z->second] += STEP; }
    close_person(n); }
}
int main(int c, char** v) {
  if (c < 5 || (strcmp(v[1], "graph") && c != 6)) die("usage: fit graph GRAPH.gfa READS.tsv.gz|virtual OUT.bin, or fit syng WALKS.tsv READS.tsv.gz|virtual OUT.bin MASKED.txt");
  bool graph = !strcmp(v[1], "graph"); if (graph) read_graph(v[2]); else read_walks(v[2], v[5]);
  if (!strcmp(v[3], "virtual")) virtual_reads(graph); else real_reads(v[3], graph);
  FILE* o = fopen(v[4], "wb"); if (!o) die(string("cannot write ") + v[4]); i64 hd[4] = {(i64)names.size(), (i64)rows.size(), (i64)people.size(), (i64)ids.size()}; fwrite(hd, 8, 4, o); fwrite(len.data(), 8, len.size(), o);
  for (auto& r : rows) fwrite(r.data(), 1, r.size(), o);
  fwrite(ptr.data(), 8, ptr.size(), o); fwrite(ids.data(), 4, ids.size(), o); fwrite(counts.data(), 4, counts.size(), o); for (auto x : {&names, &people}) for (auto& n : *x) fprintf(o, "%s\n", n.c_str()); if (fclose(o)) die("cannot write the output");
  printf("%s candidates %zu people %zu pairs %lld distinct_fits %zu\n", v[4], names.size(), people.size(), (long long)pairs_seen, rows.size());
}
