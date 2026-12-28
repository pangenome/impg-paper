// Steps 1 to 5 of rule/RULE.md, written again by the checker from the text: SCORE of every pair of candidates for every person.
//   steps graph G.gfa - OUT_PREFIX TEST=READS.gz=RATIO.tsv ...      steps syng WALKS.tsv MASK.txt OUT_PREFIX TEST=READS.gz=RATIO.tsv ...
// RATIO.tsv: person, depth / (2 x bases of the reads). OUT_PREFIX.names: candidates, length. OUT_PREFIX.TEST.bin: per person H x H doubles. OUT_PREFIX.TEST.n: person, read pairs, distinct fits, lambda
// Environment: BROKEN2=1 a missing mate counts e^-4 on top of the broken pair (else once), FIRST = first base of the virtual pairs, MERGE = bases between two lines of one read that are the same place, THREADS, CODED = the fits in steps of 5%, as fit.cpp stores them
#include <bits/stdc++.h>
using namespace std; typedef long long ll; typedef vector<string> vs;
struct Spot { ll a, z; bool with; double cost; };                 // whole read on bases a to z of a candidate, with or against it
typedef vector<vector<Spot>> Spots;                               // one list per candidate
static int H = 0; static vs name; static vector<ll> L; static int BROKEN2, FIRST, MERGE; static const double E4 = exp(-4.0);
static int env(const char* n) { const char* v = getenv(n); if (!v) { fprintf(stderr, "steps: %s is not set\n", n); exit(2); } return atoi(v); }
static vs cut(const string& s, char c) { vs o; stringstream t(s); string x; while (getline(t, x, c)) o.push_back(x); return o; }
struct Reads { FILE* f; char* b = 0; size_t n = 0; Reads(const string& p) { f = popen(("gzip -dc '" + p + "'").c_str(), "r"); } bool line(string& s) { ssize_t k = getline(&b, &n, f); if (k <= 0) return false; s.assign(b, b[k - 1] == '\n' ? k - 1 : k); return true; } ~Reads() { if (pclose(f)) { fprintf(stderr, "steps: gzip failed\n"); exit(2); } free(b); } };

// the graph
static unordered_map<int, int> nodeLen; static vector<vector<int>> walk; static vector<vector<ll>> pos; static unordered_map<int, vector<pair<int, int>>> visits;
static void loadGraph(const string& f) {
  ifstream in(f); string l; vector<pair<string, string>> P;
  while (getline(in, l)) { if (l[0] == 'S') { auto x = cut(l, '\t'); nodeLen[stoi(x[1])] = x[2].size(); } if (l[0] == 'P') { auto x = cut(l, '\t'); P.push_back({x[1], x[2]}); } }
  sort(P.begin(), P.end());
  for (auto& p : P) { vector<int> w; vector<ll> o{0}; for (auto& s : cut(p.second, ',')) { int n = stoi(s.substr(0, s.size() - 1)); w.push_back(s.back() == '-' ? -n : n); visits[n].push_back({H, (int)w.size() - 1}); o.push_back(o.back() + nodeLen.at(n)); } name.push_back(p.first); L.push_back(o.back()); walk.push_back(w); pos.push_back(o); H++; }
}
struct Hit { int k; ll edge; bool with; };                        // edge = base of the candidate where the path begins
static vector<Hit> findPath(const vector<int>& p) {
  vector<Hit> o; auto v = visits.find(abs(p[0])); if (v == visits.end()) return o;
  for (auto& q : v->second) { auto& w = walk[q.first]; int i = q.second, d = w[i] == p[0] ? 1 : -1; size_t t = 0; for (int j = i; t < p.size() && j >= 0 && j < (int)w.size() && w[j] == d * p[t]; j += d) t++; if (t == p.size()) o.push_back({q.first, d > 0 ? pos[q.first][i] : pos[q.first][i + 1], d > 0}); }
  return o;
}
static double clip(ll out, ll room) { ll n = min(out, room); return n > 0 ? 4 + 0.4 * n : 0; }   // the end counts only over the bases that the candidate still has
struct Line { int h; ll rl, rs, re, ps, pe, nm; };   // one alignment. rs, re are counted from the left of the candidate (scripts/clip.py)
struct Table { vector<int> at; vector<ll> used; };                 // first place that begins at a base, for the candidate at hand
static void addGraph(Spots& S, const vector<Line>& lines, const vector<vector<Hit>>& hits, Table& T) {
  static thread_local vector<tuple<int, int, Spot>> all; all.clear(); int q = 0;
  for (auto& l : lines) { ll gap = min(l.nm, llabs((l.pe - l.ps) - (l.re - l.rs))); double c = 2.0 * (l.nm - gap) + (gap ? 4 + 0.4 * gap : 0);
    for (auto& h : hits[l.h]) { ll a = h.with ? h.edge + l.ps : h.edge - l.pe, z = a + (l.pe - l.ps); all.emplace_back(h.k, q++, Spot{a - l.rs, z + (l.rl - l.re), h.with, c + clip(l.rs, a) + clip(l.rl - l.re, L[h.k] - z)}); } }
  if (lines.size() > 1) sort(all.begin(), all.end(), [](auto& x, auto& y) { return get<0>(x) != get<0>(y) ? get<0>(x) < get<0>(y) : get<1>(x) < get<1>(y); });
  for (size_t i = 0, j; i < all.size(); i = j) { int k = get<0>(all[i]); auto& O = S[k]; ll off = 100000; if ((ll)T.at.size() < 2 * (L[k] + 2 * off)) T.at.resize(2 * (L[k] + 2 * off), 0); T.used.clear();
    for (j = i; j < all.size() && get<0>(all[j]) == k; j++) { auto& s = get<2>(all[j]); int first = INT_MAX; for (ll d = -MERGE; d <= MERGE; d++) { int v = T.at[2 * (s.a + d + off) + s.with]; if (v) first = min(first, v); }
      if (first < INT_MAX) { auto& o = O[first - 1]; o.cost = min(o.cost, s.cost); continue; } O.push_back(s); ll u = 2 * (s.a + off) + s.with; T.at[u] = O.size(); T.used.push_back(u); }
    for (ll u : T.used) T.at[u] = 0; }
}
// the SYNG index
static unordered_map<int, vector<array<ll, 3>>> held; static vector<vector<array<ll, 2>>> along;   // syncmer -> candidate, position, strand
static void loadWalks(const string& f, const string& m) {
  unordered_set<int> mask; { ifstream in(m); int k; while (in >> k) mask.insert(k); }
  ifstream in(f); string l; while (getline(in, l)) if (l[0] == 'W') { auto x = cut(l, '\t'); ll a = stoll(x[2]); name.push_back(x[1] + ":" + x[2] + "-" + x[3] + "(" + x[4] + ")"); L.push_back(stoll(x[3]) - a); along.emplace_back();
    for (auto& s : cut(x[5], ',')) { int n = stoi(s); ll p = stoll(s.substr(s.find(':') + 1)) - a; if (!mask.count(abs(n))) { held[abs(n)].push_back({H, p, n > 0}); along[H].push_back({p, n}); } } sort(along[H].begin(), along[H].end()); H++; }
}
static void addSyng(Spots& S, const vector<array<ll, 2>>& r, ll rl) {   // r = syncmer, position in the read. A place holds the syncmers of one diagonal
  static thread_local vector<tuple<int, bool, ll, int>> D; D.clear(); int n = 0;
  for (auto& x : r) { auto h = held.find(abs((int)x[0])); if (h == held.end()) continue; n++; for (auto& c : h->second) { bool w = c[2] == (x[0] > 0); D.emplace_back((int)c[0], w, w ? c[1] - x[1] : c[1] + 63 + x[1] - rl, n); } }
  sort(D.begin(), D.end()); D.erase(unique(D.begin(), D.end()), D.end());
  for (size_t i = 0, j; i < D.size(); i = j) { auto& [k, w, a, q] = D[i]; for (j = i + 1; j < D.size() && get<0>(D[j]) == k && get<1>(D[j]) == w && get<2>(D[j]) == a; j++) {} S[k].push_back({a, a + rl, w, 3.0 * (n - (int)(j - i))}); }
}
// step 2: fit of a read pair to every candidate
static bool fit(const Spots m[2], vector<float>& out, double& C) {
  double lo[2] = {1e9, 1e9}; for (int i = 0; i < 2; i++) for (auto& v : m[i]) for (auto& s : v) lo[i] = min(lo[i], s.cost);
  bool a = lo[0] < 1e9, b = lo[1] < 1e9; if (!a && !b) return false; C = (a ? lo[0] : 0) + (b ? lo[1] : 0); vector<double> S(H, 0); double top = 0;
  for (int k = 0; k < H; k++) {
    if (a != b) { int i = a ? 0 : 1; for (auto& s : m[i][k]) { double f = exp(lo[i] - s.cost); S[k] += f; top = max(top, f); } S[k] = max(S[k], E4); continue; }
    double best[2] = {0, 0}; for (int i = 0; i < 2; i++) for (auto& s : m[i][k]) best[i] = max(best[i], exp(lo[i] - s.cost));
    vector<pair<ll, double>> to[2]; for (int i = 0; i < 2; i++) for (auto& s : m[i][k]) if (!s.with) to[i].push_back({s.z, exp(lo[i] - s.cost)});   // right ends of the mates that look left
    for (int i = 0; i < 2; i++) sort(to[i].begin(), to[i].end());
    for (int i = 0; i < 2; i++) for (auto& s : m[i][k]) if (s.with) for (auto t = lower_bound(to[1 - i].begin(), to[1 - i].end(), make_pair(s.a + 100, -1.0)); t != to[1 - i].end() && t->first <= s.a + 1000; ++t) { double f = exp(lo[i] - s.cost) * t->second; S[k] += f; top = max(top, f); }
    double x = E4 * max(best[0], E4) * max(best[1], E4); if (!BROKEN2 && (best[0] == 0 || best[1] == 0)) x = max(best[0], E4) * max(best[1], E4);   // broken pair
    S[k] = max(S[k], x); top = max(top, x);
  }
  out.resize(H); static const bool coded = getenv("CODED"); for (int k = 0; k < H; k++) { double x = S[k] / top; if (coded) { double c = max(0., min(255., round((log(x) + 9) / 0.05))); x = c ? exp(c * 0.05 - 9) : 0; } out[k] = x; } return true;   // CODED = the fits in steps of 5%, as fit.cpp stores them
}
static string group(const vector<float>& s) { string g(H, '0'); for (int k = 0; k < H; k++) if (s[k] >= 0.3 - 1e-6) g[k] = '1'; return g; }
int main(int argc, char** argv) {
  bool graph = string(argv[1]) == "graph"; BROKEN2 = env("BROKEN2"); FIRST = env("FIRST"); MERGE = env("MERGE"); if (graph) loadGraph(argv[2]); else loadWalks(argv[2], argv[3]); string P = argv[4];
  { ofstream o(P + ".names"); for (int k = 0; k < H; k++) o << name[k] << '\t' << L[k] << '\n'; }
  // step 3: virtual pairs, bases of every candidate where a pair of a group can start
  int threads = env("THREADS"); struct V { vector<int> path[2]; ll in[2] = {0, 0}; vector<array<ll, 2>> syn[2]; string g; }; vector<V> uniq; vector<vector<pair<int, ll>>> count(H); unordered_map<string, vector<double>> E;
  { unordered_map<string, int> memo;
    for (int k = 0; k < H; k++) { map<int, ll> n; for (ll x = FIRST; x + 150 <= L[k]; x += 30) { string key; V v;
        for (int i = 0; i < 2; i++) { ll a = x + 300 * i; key += '|'; if (a < 0 || a + 150 > L[k]) continue;
          if (graph) { size_t j = upper_bound(pos[k].begin(), pos[k].end(), a) - pos[k].begin() - 1; v.in[i] = a - pos[k][j]; for (; j < walk[k].size() && pos[k][j] < a + 150; j++) { v.path[i].push_back(walk[k][j]); key += to_string(walk[k][j]) + ","; } key += to_string(v.in[i]); }
          else for (auto y = lower_bound(along[k].begin(), along[k].end(), array<ll, 2>{a, LLONG_MIN}); y != along[k].end() && (*y)[0] + 63 <= a + 150; ++y) { v.syn[i].push_back({(*y)[1], (*y)[0] - a}); key += to_string((*y)[1]) + ":" + to_string((*y)[0] - a) + ","; } }
        auto z = memo.emplace(key, uniq.size()); if (z.second) uniq.push_back(v); n[z.first->second] += 30; }
      count[k].assign(n.begin(), n.end()); } }
  #pragma omp parallel num_threads(threads)
  { Table T; vector<float> s; double C;
    #pragma omp for schedule(dynamic, 16)
    for (size_t u = 0; u < uniq.size(); u++) { auto& v = uniq[u]; Spots m[2]; for (int i = 0; i < 2; i++) { m[i].resize(H); if (!v.path[i].empty()) addGraph(m[i], {Line{0, 150, 0, 150, v.in[i], v.in[i] + 150, 0}}, {findPath(v.path[i])}, T); if (!v.syn[i].empty()) addSyng(m[i], v.syn[i], 150); }
      for (auto& w : m[1]) for (auto& q : w) q.with = !q.with; if (fit(m, s, C)) v.g = group(s); } }
  for (int k = 0; k < H; k++) for (auto& c : count[k]) if (!uniq[c.first].g.empty()) { auto& e = E[uniq[c.first].g]; if (e.empty()) e.assign(H, 0); e[k] += c.second; }
  if (graph) { vector<double> r(H); for (int k = 0; k < H; k++) r[k] = L[k]; for (auto& e : E) for (int k = 0; k < H; k++) r[k] -= e.second[k]; double lo = *min_element(r.begin(), r.end()); for (auto& x : r) x -= lo; E["rest"] = r; }
  // steps 4 and 5
  for (int t = 5; t < argc; t++) { auto T = cut(argv[t], '='); map<string, double> ratio; { ifstream in(T[2]); string p; double r; while (in >> p >> r) ratio[p] = r; }
    ofstream o(P + "." + T[0] + ".bin", ios::binary), on(P + "." + T[0] + ".n"); Reads in(T[1]); string l, who; in.line(l); unordered_map<string, int> at; struct P2 { vector<Line> l[2]; vector<array<ll, 2>> r[2]; ll rl[2] = {0, 0}; }; vector<P2> R; unordered_map<string, int> paths; vector<vector<int>> path;
    auto person = [&] { struct U { vector<float> s; int c; double n; }; unordered_map<string, U> rows; unordered_map<string, double> n; double N = 0;
      vector<vector<float>> fits(R.size()); vector<double> cost(R.size()); vector<vector<Hit>> hits(path.size());
      #pragma omp parallel for num_threads(threads) schedule(dynamic, 16)
      for (size_t i = 0; i < path.size(); i++) hits[i] = findPath(path[i]);
      #pragma omp parallel num_threads(threads)
      { Table T;
        #pragma omp for schedule(dynamic, 16)
        for (size_t q = 0; q < R.size(); q++) { Spots m[2]; for (int i = 0; i < 2; i++) { m[i].resize(H); if (!R[q].l[i].empty()) addGraph(m[i], R[q].l[i], hits, T); if (!R[q].r[i].empty()) addSyng(m[i], R[q].r[i], R[q].rl[i]); } fit(m, fits[q], cost[q]); } }
      for (size_t q = 0; q < R.size(); q++) { auto& s = fits[q]; double C = cost[q]; if (s.empty()) continue; N++; int c = min(25, (int)floor(C + 1e-6)); string key((char*)s.data(), 4 * H); key += (char)c; auto& u = rows[key]; if (!u.n) { u.s = s; u.c = c; } u.n++; n[group(s)]++; }
      double lam = N * ratio.at(who); vector<double> A((size_t)H * H, 0), len(H, 0);
      for (auto& e : E) { auto q = n.find(e.first); double f = 1 / (1 + 0.2 * (q == n.end() ? 0 : q->second)); for (int k = 0; k < H; k++) len[k] += f * 0.5 * lam * e.second[k]; }
      for (auto& x : rows) { auto& u = x.second; double w = u.n / (1 + 0.2 * n[group(u.s)]), bg = 0.01 * exp(0.15 * u.c); vector<float> v = u.s; sort(v.begin(), v.end()); v.erase(unique(v.begin(), v.end()), v.end()); int D = v.size(); vector<int> id(H); for (int k = 0; k < H; k++) id[k] = lower_bound(v.begin(), v.end(), u.s[k]) - v.begin();
        vector<double> ln(D * D); for (int i = 0; i < D; i++) for (int j = 0; j < D; j++) ln[i * D + j] = w * log(bg + v[i] + v[j]);
        for (int i = 0; i < H; i++) { double* a = &A[(size_t)i * H]; const double* y = &ln[id[i] * D]; for (int j = i; j < H; j++) a[j] += y[id[j]]; } }
      for (int i = 0; i < H; i++) for (int j = i; j < H; j++) A[(size_t)i * H + j] = A[(size_t)j * H + i] = A[(size_t)i * H + j] - len[i] - len[j];
      o.write((char*)A.data(), 8 * A.size()); on << who << '\t' << (ll)N << '\t' << rows.size() << '\t' << lam << '\n'; R.clear(); at.clear(); paths.clear(); path.clear(); };
    while (in.line(l)) { auto x = cut(l, '\t'); if (x[0] != who) { if (!who.empty()) person(); who = x[0]; } auto z = at.emplace(x[1], R.size()); if (z.second) R.emplace_back(); auto& S = R[z.first->second]; int mate = x[2] == "2";
      if (graph) { auto h = paths.find(x[6]); if (h == paths.end()) { vector<int> p; for (size_t i = 0; i < x[6].size();) { size_t j = x[6].find_first_of("<>", i + 1); if (j == string::npos) j = x[6].size(); int n = stoi(x[6].substr(i + 1, j - i - 1)); p.push_back(x[6][i] == '>' ? n : -n); i = j; } h = paths.emplace(x[6], path.size()).first; path.push_back(p); }
        S.l[mate].push_back({h->second, stoll(x[3]), stoll(x[4]), stoll(x[5]), stoll(x[7]), stoll(x[8]), stoll(x[10])}); }
      else { vector<array<ll, 2>> r; for (auto& s : cut(x[4], ',')) r.push_back({stoll(s), stoll(s.substr(s.find(':') + 1))}); S.r[mate] = r; S.rl[mate] = stoll(x[3]); } }
    if (!who.empty()) person();
  }
}
