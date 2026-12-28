// Groups the reads of a region by the candidates that hold their best alignment. A read (one mate, one aligned interval) keeps the graph walks with its fewest edits, and we count how often every candidate path holds these walks.
// Reads with the same counts on all candidates, the same edits, aligned share and hidden nodes are one class.
// readclass GRAPH.gfa HIDDEN_NODES.txt PEOPLE.txt OUT READS.tsv.gz...
// OUT: int32 candidates, classes, files, then per class int32 edits, clip (0 = 95% or more aligned, 1 = 60%, 2 = less), hidden (0 = no hidden node, 1 = some, 2 = only hidden) and uint16 count per candidate, then per file int32 n and n times int32 person, class, reads, aligned bases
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
typedef vector<uint16_t> Vec;
static void die(const string& m) { cerr << "readclass: " << m << endl; exit(1); }
int main(int argc, char** argv) {
  if (argc < 6) die("usage: readclass GRAPH HIDDEN PEOPLE OUT READS...");
  map<string, vector<int>> paths; string line; ifstream g(argv[1]); if (!g) die("no graph");
  while (getline(g, line)) if (line[0] == 'P') {
    stringstream s(line); string t, n, w, x; getline(s, t, '\t'); getline(s, n, '\t'); getline(s, w, '\t'); stringstream v(w); auto& p = paths[n];
    while (getline(v, x, ',')) p.push_back(atoi(x.c_str()) * (x.back() == '+' ? 1 : -1));
  }
  vector<vector<int>> P; for (auto& p : paths) P.push_back(p.second);
  int H = P.size(), top = 0; for (auto& p : P) for (int x : p) top = max(top, abs(x));
  vector<vector<pair<int, int>>> at(top + 1); for (int h = 0; h < H; h++) for (int i = 0; i < (int)P[h].size(); i++) at[abs(P[h][i])].push_back({h, i});
  vector<char> hid(top + 1, 0); { ifstream f(argv[2]); int x; while (f >> x) hid[x] = 1; }
  unordered_map<string, int> who; { ifstream f(argv[3]); string s; while (f >> s) { int k = who.size(); who[s] = k; } }
  struct Walk { Vec n; int hidden; long sum; }; unordered_map<string, Walk> W;
  auto walk = [&](const char* s, size_t len) -> const Walk& {
    string k(s, len); auto it = W.find(k); if (it != W.end()) return it->second;
    vector<int> q; for (size_t i = 0; i < len;) { int sign = s[i] == '>' ? 1 : -1; char* e; long v = strtol(s + i + 1, &e, 10); q.push_back(sign * (int)v); i = e - s; }
    Walk w{Vec(H, 0), 0, 0}; int m = q.size(), nh = 0; for (int x : q) nh += hid[abs(x)]; w.hidden = nh == 0 ? 0 : nh == m ? 2 : 1; vector<long> c(H, 0); bool pal = m > 1; for (int i = 0; i < m && pal; i++) pal = q[i] == -q[m - 1 - i];
    for (auto& [h, i] : at[abs(q[0])]) {
      const auto& p = P[h]; bool ok = true;
      if (p[i] == q[0]) { ok = i + m <= (int)p.size(); for (int j = 1; j < m && ok; j++) ok = p[i + j] == q[j]; }
      else { ok = i - m + 1 >= 0; for (int j = 1; j < m && ok; j++) ok = p[i - j] == -q[j]; }
      c[h] += ok;
    }
    for (int h = 0; h < H; h++) { if (pal) c[h] /= 2; w.sum += c[h]; w.n[h] = min(c[h], 65535L); }
    return W.emplace(k, w).first->second;
  };
  struct Hash { size_t operator()(const string& s) const { return hash<string>()(s); } }; unordered_map<string, int, Hash> cls; vector<string> list; FILE* o = fopen(argv[4], "wb"); if (!o) die("no output");
  vector<vector<int>> body; long units = 0, lines = 0, rec = 0, occ = 0, none = 0;
  for (int a = 5; a < argc; a++) {
    gzFile f = gzopen(argv[a], "rb"); if (!f) die(string("no ") + argv[a]);
    gzbuffer(f, 1 << 20); vector<char> b(1 << 20); map<pair<int, int>, pair<int, int>> y; string key, sample; int person = -1, best = 0, len = 0, rl = 0, h = 0; vector<long> v(H); bool open = false; gzgets(f, b.data(), b.size());
    auto flush = [&]() {
      if (!open) return; units++; long s = 0; for (long x : v) s += x; if (!s) { none++; return; }
      int e = best <= 3 ? best : best <= 5 ? 4 : best <= 9 ? 5 : 6, c = len >= .95 * rl ? 0 : len >= .6 * rl ? 1 : 2; string k; k.push_back(e); k.push_back(c); k.push_back(h); for (long x : v) { uint16_t z = min(x, 65535L); k.append((char*)&z, 2); }
      auto it = cls.find(k); int id; if (it == cls.end()) { id = list.size(); cls[k] = id; list.push_back(k); } else id = it->second; auto& t = y[{person, id}]; t.first++; t.second += len;
    };
    while (gzgets(f, b.data(), b.size())) {
      char* c[12]; int n = 0; c[n++] = b.data(); for (char* p = b.data(); *p; p++) if (*p == '\t') { *p = 0; if (n < 12) c[n++] = p + 1; }
      if (n != 12) die("line without 12 columns");
      lines++; string k = string(c[0]) + "\t" + c[1] + "\t" + c[2] + "\t" + c[4] + "\t" + c[5]; int e = atoi(c[10]);
      if (k != key) { flush(); key = k; open = true; if (sample != c[0]) { sample = c[0]; auto it = who.find(sample); if (it == who.end()) die("person " + sample + " is not in the list"); person = it->second; } best = 1 << 30; len = atoi(c[5]) - atoi(c[4]); rl = atoi(c[3]); }
      const Walk& w = walk(c[6], strlen(c[6])); rec += atoi(c[11]); occ += w.sum; if (e > best) continue;
      if (e < best) { best = e; fill(v.begin(), v.end(), 0); h = -1; }
      for (int i = 0; i < H; i++) v[i] += w.n[i]; h = h == -1 ? w.hidden : h == w.hidden ? h : 1;
    }
    flush(); gzclose(f); vector<int> r; for (auto& t : y) { r.push_back(t.first.first); r.push_back(t.first.second); r.push_back(t.second.first); r.push_back(t.second.second); } body.push_back(r);
  }
  int head[3] = {H, (int)list.size(), (int)body.size()}; fwrite(head, 4, 3, o);
  for (auto& k : list) { int x[3] = {k[0], k[1], k[2]}; fwrite(x, 4, 3, o); fwrite(k.data() + 3, 2, H, o); }
  for (auto& r : body) { int n = r.size() / 4; fwrite(&n, 4, 1, o); fwrite(r.data(), 4, r.size(), o); }
  fclose(o); cout << H << "\t" << W.size() << "\t" << list.size() << "\t" << lines << "\t" << units << "\t" << none << "\t" << rec << "\t" << occ << endl;
}
