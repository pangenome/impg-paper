// Build: g++ -O3 -march=haswell -std=c++17 -static -Wall -Wextra -Wno-misleading-indentation -o bin/words scripts/words.cpp -lz
// Copies of every read on every candidate, from words of W = 150 bases, and the number of words of each candidate by group (hidden node or not, share of G and C).
// A read keeps the graph places with its fewest edits, a mate with several aligned intervals gives one read per interval and its longest interval to the pair. The W bases of the panel at such a place are its word, and the copies of a candidate are the places where it holds that word (either strand). Shorter alignments take the places of their graph walk.
// words GRAPH.gfa HIDDEN_NODES.txt PEOPLE.txt OUT READS.tsv.gz...
// OUT: int32 candidates, groups, then double words[group][candidate], then twice (single reads, then pairs of mates): int32 classes, files, per class int32 edits, clip, group and uint16 copies per candidate, per file int32 n and n times int32 person, class, count, bases
// Pairs: copies = the smaller of the copies of the two mates, 65535 = the candidate holds only the first mate, 65534 = only the second
#include <zlib.h>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
typedef unsigned long long u64;
static const u64 MOD = (1ULL << 61) - 1, A = 1234567890123456789ULL % MOD; static const int W = 150;
static u64 mul(u64 a, u64 b) { __uint128_t x = (__uint128_t)a * b; u64 r = (u64)(x & MOD) + (u64)(x >> 61); return r >= MOD ? r - MOD : r; }
static u64 add(u64 a, u64 b) { u64 r = a + b; return r >= MOD ? r - MOD : r; }
static u64 sub(u64 a, u64 b) { return a >= b ? a - b : a + MOD - b; }
static u64 power(u64 a, u64 e) { u64 r = 1; for (; e; e >>= 1, a = mul(a, a)) if (e & 1) r = mul(r, a); return r; }
static void die(const string& m) { cerr << "words: " << m << endl; exit(1); }
static int code(char c) { switch (c) { case 'A': case 'a': return 1; case 'C': case 'c': return 2; case 'G': case 'g': return 3; case 'T': case 't': return 4; } return 5; }
static int comp(int c) { return c == 5 ? 5 : 5 - c; }
static char comp(char c) { switch (c) { case 'A': case 'a': return 'T'; case 'C': case 'c': return 'G'; case 'G': case 'g': return 'C'; case 'T': case 't': return 'A'; } return 'N'; }
static u64 TOP, INV;
static u64 word(const char* s) { u64 f = 0, r = 0, p = 1; for (int i = 0; i < W; i++) { int c = code(s[i]); f = add(mul(f, A), c); r = add(r, mul(comp(c), p)); p = mul(p, A); } return min(f, r); }
static int gcbin(int gc, int n) { double x = (double)gc / n; return x < .65 ? 0 : x < .75 ? 1 : 2; }
struct Out { unordered_map<string, int> cls; vector<string> list; vector<vector<int>> body; map<pair<int, int>, pair<int, int>> y;
  void put(int person, int e, int c, int g, const vector<uint16_t>& v, int n, int bases) {
    string k; k.push_back(e); k.push_back(c); k.push_back(g); k.append((const char*)v.data(), v.size() * 2); auto it = cls.find(k); int id; if (it == cls.end()) { id = list.size(); cls[k] = id; list.push_back(k); } else id = it->second; auto& t = y[{person, id}]; t.first += n; t.second += bases; }
  void close() { vector<int> r; for (auto& t : y) { r.push_back(t.first.first); r.push_back(t.first.second); r.push_back(t.second.first); r.push_back(t.second.second); } body.push_back(r); y.clear(); }
  void write(FILE* o, int H) { int head[2] = {(int)list.size(), (int)body.size()}; fwrite(head, 4, 2, o); for (auto& k : list) { int x[3] = {k[0], k[1], k[2]}; fwrite(x, 4, 3, o); fwrite(k.data() + 3, 2, H, o); } for (auto& r : body) { int n = r.size() / 4; fwrite(&n, 4, 1, o); fwrite(r.data(), 4, r.size(), o); } } };
int main(int argc, char** argv) {
  if (argc < 6) die("usage: words GRAPH HIDDEN PEOPLE OUT READS...");
  TOP = power(A, W - 1); INV = power(A, MOD - 2);
  map<string, vector<int>> paths; vector<string> seq; string line; ifstream g(argv[1]); if (!g) die("no graph");
  while (getline(g, line)) {
    if (line[0] == 'S') { stringstream s(line); string t, n, w; getline(s, t, '\t'); getline(s, n, '\t'); getline(s, w, '\t'); size_t i = atoi(n.c_str()); if (seq.size() <= i) seq.resize(i + 1); seq[i] = w; }
    if (line[0] == 'P') { stringstream s(line); string t, n, w, x; getline(s, t, '\t'); getline(s, n, '\t'); getline(s, w, '\t'); stringstream v(w); auto& p = paths[n]; while (getline(v, x, ',')) p.push_back(atoi(x.c_str()) * (x.back() == '+' ? 1 : -1)); }
  }
  vector<vector<int>> P; for (auto& p : paths) P.push_back(p.second);
  int H = P.size(), top = seq.size(); const int G = 6; vector<char> hid(top, 0); { ifstream f(argv[2]); int x; while (f >> x) hid[x] = 1; }
  auto spell = [&](int x) { string s = seq[abs(x)]; if (x < 0) { reverse(s.begin(), s.end()); for (char& c : s) c = comp(c); } return s; };
  // words of the candidates
  vector<double> T(G * H, 0); vector<pair<u64, int>> all;
  for (int h = 0; h < H; h++) {
    string s; vector<int> hc(1, 0); for (int x : P[h]) { string q = spell(x); s += q; for (size_t i = 0; i < q.size(); i++) hc.push_back(hc.back() + hid[abs(x)]); }
    int n = s.size(); if (n < W) continue;
    u64 f = 0, r = 0, p = 1; int gc = 0; for (int i = 0; i < W; i++) { int c = code(s[i]); f = add(mul(f, A), c); r = add(r, mul(comp(c), p)); p = mul(p, A); gc += c == 2 || c == 3; }
    for (int i = 0;; i++) {
      all.push_back({min(f, r), h}); T[((hc[i + W] > hc[i]) * 3 + gcbin(gc, W)) * H + h]++;
      if (i + W >= n) break;
      int a = code(s[i]), b = code(s[i + W]); f = add(mul(sub(f, mul(a, TOP)), A), b); r = add(mul(sub(r, comp(a)), INV), mul(comp(b), TOP)); gc += (b == 2 || b == 3) - (a == 2 || a == 3);
    }
  }
  sort(all.begin(), all.end()); vector<u64> key; vector<uint32_t> from; for (size_t i = 0; i < all.size(); i++) if (!i || all[i].first != all[i - 1].first) { key.push_back(all[i].first); from.push_back(i); } from.push_back(all.size());
  size_t size = 1; while (size < 2 * key.size() + 2) size *= 2; vector<uint32_t> slot(size, UINT32_MAX); auto mix = [&](u64 x) { return (x * 0x9E3779B97F4A7C15ULL >> 20) & (size - 1); };
  for (size_t i = 0; i < key.size(); i++) { size_t q = mix(key[i]); while (slot[q] != UINT32_MAX) q = (q + 1) & (size - 1); slot[q] = i; }
  auto find = [&](u64 x) -> long { size_t q = mix(x); while (slot[q] != UINT32_MAX) { if (key[slot[q]] == x) return slot[q]; q = (q + 1) & (size - 1); } return -1; };
  vector<vector<pair<int, int>>> at(top); for (int h = 0; h < H; h++) for (int i = 0; i < (int)P[h].size(); i++) at[abs(P[h][i])].push_back({h, i});
  struct Walk { vector<int> q; string s; vector<int> hc; vector<int> n; }; unordered_map<string, Walk> C;
  auto walk = [&](const char* s, size_t len) -> Walk& {
    string k(s, len); auto it = C.find(k); if (it != C.end()) return it->second;
    Walk w; w.hc.push_back(0); for (size_t i = 0; i < len;) { int sign = s[i] == '>' ? 1 : -1; char* e; long v = strtol(s + i + 1, &e, 10); w.q.push_back(sign * (int)v); i = e - s; }
    for (int x : w.q) { string t = spell(x); w.s += t; for (size_t i = 0; i < t.size(); i++) w.hc.push_back(w.hc.back() + hid[abs(x)]); }
    return C.emplace(k, w).first->second;
  };
  auto places = [&](Walk& w) { if (w.n.size()) return; w.n.assign(H, 0); int m = w.q.size(); for (auto& [h, i] : at[abs(w.q[0])]) { const auto& p = P[h]; bool ok = true;
      if (p[i] == w.q[0]) { ok = i + m <= (int)p.size(); for (int j = 1; j < m && ok; j++) ok = p[i + j] == w.q[j]; } else { ok = i - m + 1 >= 0; for (int j = 1; j < m && ok; j++) ok = p[i - j] == -w.q[j]; } w.n[h] += ok; } };
  Out one, two; long lines = 0, reads = 0, shortr = 0, none = 0, rec = 0, occ = 0, pairs = 0, several = 0;
  struct Read { int a, b, rl, e = 1 << 30, g = 0; long rec = 0; vector<long> v; vector<u64> seen; };   // one aligned interval of a mate
  struct Pair { vector<Read> m[2]; };
  for (int a = 5; a < argc; a++) {
    gzFile f = gzopen(argv[a], "rb"); if (!f) die(string("no ") + argv[a]);
    gzbuffer(f, 1 << 20); vector<char> b(1 << 20); map<string, int> who; { ifstream x(argv[3]); string s; int i = 0; while (x >> s) who[s] = i++; } string sample; int person = -1; unordered_map<string, int> at_name; vector<Pair> all_pairs; gzgets(f, b.data(), b.size());
    auto clip = [](const Read& r) { return r.b - r.a >= .95 * r.rl ? 0 : r.b - r.a >= .6 * r.rl ? 1 : 2; }; auto cls = [](int e) { return e <= 3 ? e : e <= 5 ? 4 : e <= 9 ? 5 : 6; };
    auto flush = [&]() {   // all reads of a person are complete
      for (Pair& x : all_pairs) {
        const Read* m[2] = {nullptr, nullptr};
        for (int i = 0; i < 2; i++) { several += x.m[i].size() > 1; for (Read& r : x.m[i]) { long s = 0; for (long y : r.v) s += y; reads++; rec += r.rec; occ += s; if (!s) { none++; continue; } vector<uint16_t> v(H); for (int h = 0; h < H; h++) v[h] = min(r.v[h], 65534L); one.put(person, cls(r.e), clip(r), r.g, v, 1, r.b - r.a); if (!m[i] || r.b - r.a > m[i]->b - m[i]->a) m[i] = &r; } }
        if (!m[0] && !m[1]) continue;
        pairs++; vector<uint16_t> v(H); const Read &p = m[0] ? *m[0] : *m[1], &q = m[1] ? *m[1] : p;
        if (m[0] && m[1]) { for (int h = 0; h < H; h++) { long y = min(p.v[h], q.v[h]); v[h] = y > 0 ? min(y, 65533L) : p.v[h] > 0 ? 65535 : q.v[h] > 0 ? 65534 : 0; } two.put(person, cls(max(p.e, q.e)), max(clip(p), clip(q)), max(p.g / 3, q.g / 3) * 3 + max(p.g % 3, q.g % 3), v, 1, p.b - p.a + q.b - q.a); }
        else { for (int h = 0; h < H; h++) v[h] = min(p.v[h], 65533L); two.put(person, cls(p.e), clip(p), p.g, v, 1, p.b - p.a); }
      }
      all_pairs.clear(); at_name.clear();
    };
    while (gzgets(f, b.data(), b.size())) {
      char* c[12]; int n = 0; c[n++] = b.data(); for (char* p = b.data(); *p; p++) if (*p == '\t') { *p = 0; if (n < 12) c[n++] = p + 1; } if (n != 12) die("line without 12 columns");
      lines++; if (sample != c[0]) { flush(); sample = c[0]; auto it = who.find(sample); if (it == who.end()) die("person " + sample + " is not in the list"); person = it->second; }
      auto it = at_name.emplace(c[1], all_pairs.size()); if (it.second) all_pairs.emplace_back(); auto& m = all_pairs[it.first->second].m[c[2][0] == '2']; int ra = atoi(c[4]), rb = atoi(c[5]), e = atoi(c[10]); size_t i = 0; while (i < m.size() && (m[i].a != ra || m[i].b != rb)) i++; if (i == m.size()) { m.emplace_back(); m[i].a = ra; m[i].b = rb; m[i].rl = atoi(c[3]); m[i].v.assign(H, 0); } Read& cur = m[i];
      if (e > cur.e) continue;
      if (e < cur.e) { cur.e = e; fill(cur.v.begin(), cur.v.end(), 0); cur.seen.clear(); cur.rec = 0; }
      cur.rec += atoi(c[11]); Walk& w = walk(c[6], strlen(c[6])); int st = atoi(c[7]), en = atoi(c[8]); long id = -1; bool full = !clip(cur); if (full) st = min(st, max(0, (int)w.s.size() - W));
      if (full && st + W <= (int)w.s.size()) { u64 x = word(w.s.data() + st); id = find(x); if (id >= 0 && std::find(cur.seen.begin(), cur.seen.end(), x) == cur.seen.end()) { cur.seen.push_back(x); for (uint32_t i = from[id]; i < from[id + 1]; i++) cur.v[all[i].second]++; } }
      if (id < 0) { shortr++; places(w); for (int i = 0; i < H; i++) cur.v[i] += w.n[i]; }
      en = min(en, (int)w.s.size()); int gc = 0; for (int i = st; i < en; i++) { int z = code(w.s[i]); gc += z == 2 || z == 3; } cur.g = (w.hc[en] > w.hc[st]) * 3 + gcbin(gc, max(en - st, 1));
    }
    flush(); gzclose(f); one.close(); two.close();
  }
  FILE* o = fopen(argv[4], "wb"); if (!o) die("no output"); int head[2] = {H, G}; fwrite(head, 4, 2, o); fwrite(T.data(), 8, T.size(), o); one.write(o, H); two.write(o, H); fclose(o);
  cout << H << "\t" << all.size() << "\t" << key.size() << "\t" << lines << "\t" << reads << "\t" << shortr << "\t" << none << "\t" << rec << "\t" << occ << "\t" << pairs << "\t" << several << "\t" << one.list.size() << "\t" << two.list.size() << endl;
}
