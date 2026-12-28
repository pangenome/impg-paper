// Counts of one person on the graph of a region, as impg makes them, and every read alignment in a compact form.
// gfainject --gfa G.gfa --sam A.sam --alt-hits 10000 | gaf2feat G.gfa A.sam SAMPLE OUT.feat.tsv > READS.tsv
// OUT.feat.tsv: N node records weighted_bp   as impg project --weight-queries (projection/converter.rs), same order of the additions
//               E edge records weight        as read_gaf_edges (commands/genotype.rs): each pair of neighbours in a record's path counts 1 / records with the same read, start and end
//               S name value                 counts for the log
// stdout, one line per read and distinct alignment on the graph: sample read mate read_length read_start read_end path path_start path_end mapq edits records
//   mapq = of the SAM record, edits = NM of the SAM record or of its XA entry (the GAF has no edits), records = panel sequences that give this alignment
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fcntl.h>
#include <string>
#include <string_view>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unordered_map>
#include <vector>
using namespace std; using sv = string_view; using i64 = int64_t; using u32 = uint32_t; using Edge = pair<i64, i64>;
static void die(const string& m) { fprintf(stderr, "gaf2feat: %s\n", m.c_str()); exit(1); }
static sv slurp(const char* p) {
  int f = open(p, O_RDONLY); struct stat s; if (f < 0 || fstat(f, &s)) die(string("cannot open ") + p);
  if (!s.st_size) return sv();
  void* m = mmap(0, s.st_size, PROT_READ, MAP_PRIVATE, f, 0); if (m == MAP_FAILED) die("mmap failed"); return sv((char*)m, s.st_size);
}
static bool next(sv& t, sv& piece, char c) {   // cuts the text before the next c
  if (t.empty()) return false;
  size_t e = t.find(c); piece = t.substr(0, e); t.remove_prefix(e == sv::npos ? t.size() : e + 1); return true;
}
static size_t split(sv l, char c, sv* f, size_t n) {   // the last field takes the rest of the line
  size_t k = 0; while (k < n) { size_t e = k + 1 == n ? sv::npos : l.find(c); f[k++] = l.substr(0, e); if (e == sv::npos) break; l.remove_prefix(e + 1); } return k;
}
static u32 num(sv s) { u32 v = 0; if (s.empty()) die("empty number"); for (char c : s) { if (c < '0' || c > '9') die("not a number: " + string(s)); v = v * 10 + c - '0'; } return v; }

struct Aln { sv cigar; u32 edits; };
struct Sam {   // the alignments that gfainject takes from each SAM record, in its order: the record, then the XA entries with at most as many edits, by edits
  sv text; vector<Aln> a; size_t i = 0, records = 0; string name; int mate = 0; u32 mapq = 0;
  bool read() {
    sv l, f[12], x, h[5], xa;
    while (::next(text, l, '\n')) {
      size_t n = l.empty() || l[0] == '@' ? 0 : split(l, '\t', f, 12); if (n < 11) continue;
      u32 flag = num(f[1]); if (flag & 0x104 || f[2] == "*" || f[5] == "*") continue;
      mate = !(flag & 1) ? 0 : flag & 0x40 ? 1 : flag & 0x80 ? 2 : 0; name = f[0]; if (mate) name += mate == 1 ? "/1" : "/2";
      mapq = num(f[4]); a.clear(); i = 0; records++; xa = sv(); i64 nm = -1; sv tags = n == 12 ? f[11] : sv();
      while (::next(tags, x, '\t')) if (x.substr(0, 5) == "XA:Z:") xa = x.substr(5); else if (x.substr(0, 5) == "NM:i:") nm = num(x.substr(5));
      if (nm < 0) die("SAM record without NM: " + name);
      a.push_back({f[5], (u32)nm});
      while (::next(xa, x, ';')) if (!x.empty() && split(x, ',', h, 5) == 4 && num(h[3]) <= nm) a.push_back({h[2], num(h[3])});
      stable_sort(a.begin() + 1, a.end(), [](const Aln& p, const Aln& q) { return p.edits < q.edits; });
      if (a.size() > 10001) a.resize(10001);
      return true;
    }
    return false;
  }
};
struct Path { string text; vector<u32> node, edge; };        // a distinct path, with the indices of its nodes and edges
struct Rec { u32 key, path, ps, pe, n; };                    // n consecutive equal GAF records
struct Line { u32 qs, qe, path, ps, pe, edits, n; };         // a line of the reads file
struct Hash { size_t operator()(const Edge& k) const { return hash<i64>()(k.first * 1000003 ^ k.second); } };

int main(int c, char** v) {
  if (c != 5) die("usage: gaf2feat GRAPH.gfa ALIGNMENTS.sam SAMPLE OUT.feat.tsv < GAF > READS.tsv");
  vector<u32> len; sv gfa = slurp(v[1]), l, f[13];
  while (next(gfa, l, '\n')) if (l.substr(0, 2) == "S\t") { if (split(l, '\t', f, 4) < 3) die("short S line"); u32 id = num(f[1]); if (id >= len.size()) len.resize(id + 1, 0); len[id] = f[2].size(); }
  Sam sam; sam.text = slurp(v[2]);
  vector<Path> P; unordered_map<string, u32> path_id, key_id; vector<u32> key_n; vector<Rec> R; vector<Edge> E; unordered_map<Edge, u32, Hash> edge_id; vector<Line> out;
  size_t records = 0, lines = 0, cap = 0; ssize_t m; char* L = 0; string key, last_key; u32 k = 0, p = 0, ql = 0;
  auto flush = [&] {
    for (auto& x : out) printf("%s\t%.*s\t%d\t%u\t%u\t%u\t%s\t%u\t%u\t%u\t%u\t%u\n", v[3], (int)(sam.name.size() - (sam.mate ? 2 : 0)), sam.name.c_str(), sam.mate, ql, x.qs, x.qe, P[x.path].text.c_str(), x.ps, x.pe, sam.mapq, x.edits, x.n);
    lines += out.size(); out.clear();
  };
  while ((m = getline(&L, &cap, stdin)) > 0) {
    if (L[m - 1] == '\n') m--;
    if (split(sv(L, m), '\t', f, 13) != 13) die("GAF record without 13 columns");
    if (sam.i == sam.a.size()) { flush(); if (!sam.read()) die("more GAF records than SAM alignments"); ql = num(f[1]); }
    const Aln& a = sam.a[sam.i++]; records++;
    if (f[0] != sam.name || f[12].substr(5) != a.cigar) die("GAF record of " + string(f[0]) + " is not the SAM alignment of " + sam.name);
    key.assign(f[0]); key += '\t'; key += f[2]; key += '\t'; key += f[3];
    if (key != last_key) { auto r = key_id.emplace(key, key_n.size()); if (r.second) key_n.push_back(0); k = r.first->second; last_key = key; }
    key_n[k]++;
    if (P.empty() || P[p].text != f[5]) {
      auto r = path_id.emplace(string(f[5]), P.size()); p = r.first->second;
      if (r.second) {   // a new path: its nodes and edges
        Path q; q.text = f[5]; vector<i64> s; sv w = f[5];
        for (size_t i = 0, j; i < w.size(); i = j) {
          if (w[i] != '>' && w[i] != '<') die("the path is not a walk");
          j = min(w.find_first_of("<>", i + 1), w.size());
          u32 id = num(w.substr(i + 1, j - i - 1)); if (id >= len.size() || !len[id]) die("node that is not in the graph"); q.node.push_back(id); s.push_back(w[i] == '>' ? i64(id) : -i64(id)); }
        for (size_t i = 0; i + 1 < s.size(); i++) { Edge e = min(Edge(s[i], s[i + 1]), Edge(-s[i + 1], -s[i])); auto z = edge_id.emplace(e, E.size()); if (z.second) E.push_back(e); q.edge.push_back(z.first->second); }
        P.push_back(q); } }
    u32 ps = num(f[7]), pe = num(f[8]), qs = num(f[2]), qe = num(f[3]); if (pe <= ps) die("empty path interval");
    if (!R.empty() && R.back().key == k && R.back().path == p && R.back().ps == ps && R.back().pe == pe) R.back().n++; else R.push_back({k, p, ps, pe, 1});
    size_t i = 0; while (i < out.size() && !(out[i].path == p && out[i].ps == ps && out[i].pe == pe && out[i].edits == a.edits && out[i].qs == qs && out[i].qe == qe)) i++;
    if (i < out.size()) out[i].n++; else out.push_back({qs, qe, p, ps, pe, a.edits, 1});
  }
  if (sam.i != sam.a.size()) die("fewer GAF records than SAM alignments");
  flush(); if (sam.read()) die("SAM records after the end of the GAF");
  if (fflush(stdout) || ferror(stdout)) die("cannot write the reads");
  // second pass in the order of the GAF, so that the sums round as in impg
  vector<double> nw(len.size(), 0), ew(E.size(), 0); vector<uint64_t> nc(len.size(), 0), ec(E.size(), 0); size_t nodes = 0;
  for (auto& r : R) for (u32 i = 0; i < r.n; i++) {
    double all = key_n[r.key]; i64 at = 0;
    for (u32 x : P[r.path].node) { i64 s = max<i64>(at, r.ps), e = min<i64>(at + len[x], r.pe); at += len[x]; if (e > s) { nc[x]++; nw[x] += double(e - s) / all; } }
    if (r.pe > at) die("the alignment ends after its path");
    for (u32 x : P[r.path].edge) { ec[x]++; ew[x] += 1.0 / all; }
  }
  FILE* o = fopen(v[4], "w"); if (!o) die(string("cannot write ") + v[4]);
  auto step = [](i64 s) { return (s < 0 ? "<" : ">") + to_string(abs(s)); };
  for (size_t i = 0; i < nc.size(); i++) if (nc[i]) { fprintf(o, "N\t%zu\t%lu\t%.17g\n", i, nc[i], nw[i]); nodes++; }
  for (size_t i = 0; i < E.size(); i++) fprintf(o, "E\t%s%s\t%lu\t%.17g\n", step(-E[i].second).c_str(), step(-E[i].first).c_str(), ec[i], ew[i]);
  fprintf(o, "S\tgaf_records\t%zu\nS\tsam_records\t%zu\nS\tread_keys\t%zu\nS\tread_lines\t%zu\nS\tnodes\t%zu\nS\tedges\t%zu\n", records, sam.records, key_n.size(), lines, nodes, E.size());
  if (fclose(o)) die(string("cannot write ") + v[4]);
}
