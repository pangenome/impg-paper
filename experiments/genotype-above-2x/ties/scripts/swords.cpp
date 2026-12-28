// Build: g++ -O3 -march=haswell -std=c++17 -static -Wall -Wextra -Wno-misleading-indentation -o bin/swords scripts/swords.cpp -lz
// SYNG: copies of every read on every candidate. A place of a read on a candidate = strand and shift at which syncmers of the read lie on the walk of the candidate. A read keeps the places with the most syncmers in the panel, the copies of a candidate are its places with that number.
// swords WALKS.tsv HIDDEN_SYNCMERS.txt PEOPLE.txt OUT READS.tsv.gz...
// OUT as words.cpp with 2 groups (hidden syncmer no or yes), after the words one more double: starts whose syncmers every candidate holds once. edits = syncmers of the read that do not fit, clip 0 = all fit, 1 = half or more, 2 = less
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
#include <unordered_set>
#include <vector>
using namespace std;
static const int L = 150, S = 63;   // read, syncmer
static void die(const string& m) { cerr << "swords: " << m << endl; exit(1); }
struct Out { unordered_map<string, int> cls; vector<string> list; vector<vector<int>> body; map<pair<int, int>, pair<int, int>> y;
  void put(int person, int e, int c, int g, const vector<uint16_t>& v, int bases) {
    string k; k.push_back(e); k.push_back(c); k.push_back(g); k.append((const char*)v.data(), v.size() * 2); auto it = cls.find(k); int id; if (it == cls.end()) { id = list.size(); cls[k] = id; list.push_back(k); } else id = it->second; auto& t = y[{person, id}]; t.first++; t.second += bases; }
  void close() { vector<int> r; for (auto& t : y) { r.push_back(t.first.first); r.push_back(t.first.second); r.push_back(t.second.first); r.push_back(t.second.second); } body.push_back(r); y.clear(); }
  void write(FILE* o, int H) { int head[2] = {(int)list.size(), (int)body.size()}; fwrite(head, 4, 2, o); for (auto& k : list) { int x[3] = {k[0], k[1], k[2]}; fwrite(x, 4, 3, o); fwrite(k.data() + 3, 2, H, o); } for (auto& r : body) { int n = r.size() / 4; fwrite(&n, 4, 1, o); fwrite(r.data(), 4, r.size(), o); } } };
typedef pair<long, long> Hit;   // signed syncmer, position
struct Fit { int e, c, g; vector<uint16_t> v; };
int main(int argc, char** argv) {
  if (argc < 6) die("usage: swords WALKS HIDDEN PEOPLE OUT READS...");
  vector<vector<Hit>> P; string line; { ifstream f(argv[1]); if (!f) die("no walks"); while (getline(f, line)) if (line[0] == 'W') { size_t t = line.rfind('\t'); vector<Hit> w; const char* p = line.c_str() + t + 1; while (*p) { char* e; long a = strtol(p, &e, 10); long b = strtol(e + 1, &e, 10); w.push_back({a, b}); p = *e ? e + 1 : e; } P.push_back(w); } }
  unordered_set<long> hid; { ifstream f(argv[2]); long x; while (f >> x) hid.insert(x); } int H = P.size(); const int G = 2;
  struct At { int h, s; long p; }; unordered_map<long, vector<At>> at; for (int h = 0; h < H; h++) for (auto& [a, p] : P[h]) at[labs(a)].push_back({h, a > 0 ? 1 : -1, p});
  unordered_map<string, Fit> C; struct Vote { int h, s; long o; }; vector<Vote> votes;
  auto fit = [&](const vector<Hit>& r) -> const Fit& {
    string k; for (auto& [a, p] : r) { long x[2] = {a, p - r[0].second}; k.append((const char*)x, 16); } auto it = C.find(k); if (it != C.end()) return it->second;
    votes.clear(); int hidden = 0; for (auto& [a, p] : r) { auto q = at.find(labs(a)); if (q == at.end()) continue; hidden |= hid.count(labs(a)); int s = a > 0 ? 1 : -1; for (auto& t : q->second) votes.push_back({t.h, s * t.s, s * t.s > 0 ? t.p - p : t.p + p}); }
    sort(votes.begin(), votes.end(), [](const Vote& x, const Vote& y) { return x.h != y.h ? x.h < y.h : x.s != y.s ? x.s < y.s : x.o < y.o; }); int m = 0; Fit f; vector<int> n(H, 0);
    for (size_t i = 0, j; i < votes.size(); i = j) { for (j = i; j < votes.size() && votes[j].h == votes[i].h && votes[j].s == votes[i].s && votes[j].o == votes[i].o; j++); int c = j - i; if (c > m) { m = c; fill(n.begin(), n.end(), 0); } if (c == m) n[votes[i].h]++; }
    int K = r.size(); f.e = min(K - m, 6); f.c = m == K ? 0 : 2 * m >= K ? 1 : 2; f.g = hidden; f.v.resize(H); for (int h = 0; h < H; h++) f.v[h] = min(n[h], 65533); return C.emplace(k, f).first->second;
  };
  // starts of reads on every candidate, by their set of syncmers
  vector<double> T(G * H, 0); double single = 0;
  for (int h = 0; h < H; h++) {
    const auto& w = P[h]; int n = w.size(); size_t a = 0, b = 0; if (!n) continue; vector<long> cut; for (auto& [x, p] : w) { cut.push_back(p - (L - S)); cut.push_back(p + 1); } sort(cut.begin(), cut.end());
    for (size_t i = 0; i + 1 < cut.size(); i++) { long s = cut[i], len = cut[i + 1] - s; if (!len) continue; while (b < w.size() && w[b].second - (L - S) <= s) b++; while (a < b && w[a].second < s) a++; if (a == b) continue; vector<Hit> r(w.begin() + a, w.begin() + b); bool g = false; for (auto& x : r) g |= hid.count(labs(x.first)); T[g * H + h] += len;
      if (h == 0) { const Fit& f = fit(r); bool one = true; for (int q : f.v) one &= q == 1; if (one) single += len; } }
  }
  Out one, two; long reads = 0, pairs = 0, all = 0, part = 0;
  for (int a = 5; a < argc; a++) {
    gzFile f = gzopen(argv[a], "rb"); if (!f) die(string("no ") + argv[a]);
    gzbuffer(f, 1 << 20); vector<char> b(1 << 20); map<string, int> who; { ifstream x(argv[3]); string s; int i = 0; while (x >> s) who[s] = i++; } string sample; int person = -1; struct Pair { const Fit* m[2] = {nullptr, nullptr}; int len[2] = {0, 0}; }; unordered_map<string, int> at_name; vector<Pair> P2; gzgets(f, b.data(), b.size());
    auto flush = [&]() { for (auto& [m, len] : P2) { pairs++; const Fit &p = m[0] ? *m[0] : *m[1], &q = m[1] ? *m[1] : p; if (m[0] && m[1]) { vector<uint16_t> v(H); for (int i = 0; i < H; i++) { int x = min(p.v[i], q.v[i]); v[i] = x > 0 ? x : p.v[i] > 0 ? 65535 : q.v[i] > 0 ? 65534 : 0; } two.put(person, max(p.e, q.e), max(p.c, q.c), max(p.g, q.g), v, len[0] + len[1]); } else two.put(person, p.e, p.c, p.g, p.v, len[0] + len[1]); } P2.clear(); at_name.clear(); };   // all reads of a person are complete
    while (gzgets(f, b.data(), b.size())) {
      char* c[5]; int n = 0; c[n++] = b.data(); for (char* p = b.data(); *p; p++) { if (*p == '\n') *p = 0; if (*p == '\t') { *p = 0; if (n < 5) c[n++] = p + 1; } } if (n != 5) die("line without 5 columns");
      if (sample != c[0]) { flush(); sample = c[0]; auto it = who.find(sample); if (it == who.end()) die("person " + sample + " is not in the list"); person = it->second; }
      auto it = at_name.emplace(c[1], P2.size()); if (it.second) P2.emplace_back(); Pair& x = P2[it.first->second];
      vector<Hit> r; for (char* p = c[4]; *p;) { char* e; long x = strtol(p, &e, 10); long y = strtol(e + 1, &e, 10); r.push_back({x, y}); p = *e ? e + 1 : e; }
      const Fit& t = fit(r); reads++; all += t.c == 0; part += t.c > 0; one.put(person, t.e, t.c, t.g, t.v, atoi(c[3])); int i = c[2][0] == '2'; if (x.m[i]) die(string("mate twice ") + c[1]); x.m[i] = &t; x.len[i] = atoi(c[3]);
    }
    flush(); gzclose(f); one.close(); two.close();
  }
  FILE* o = fopen(argv[4], "wb"); if (!o) die("no output"); int head[2] = {H, G}; fwrite(head, 4, 2, o); fwrite(T.data(), 8, T.size(), o); fwrite(&single, 8, 1, o); one.write(o, H); two.write(o, H); fclose(o);
  double s = 0; for (double x : T) s += x; cout << H << "\t" << (long)s << "\t" << (long)single << "\t" << reads << "\t" << all << "\t" << part << "\t" << pairs << "\t" << C.size() << "\t" << one.list.size() << "\t" << two.list.size() << endl;
}
