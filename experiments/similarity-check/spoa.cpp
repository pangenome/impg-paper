// The common alignment of impg made outside impg: SPOA with the calls of impg (end to end, scores 2,4,6,2,24,1, every base with weight 1) on the
// sequences of an impg MAF, in the order of the MAF (longest first). stdin: MAF of impg query -o maf. stdout: the same MAF with the new alignment.
// stderr, one row per added sequence: number, length, best score that SPOA computes, score of the alignment that SPOA returns.
// With a file of pairs "i j" as argument: each pair alone. stdout: i, j, their lengths, best score, score returned, matches, mismatches, gaps,
// matches in exact runs of 20 bases or more, matches in stretches of 64 columns with at least 45 matches (as in pairs.cpp).
#include <algorithm>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include "spoa/spoa.hpp"
using namespace std;
static long returned(const spoa::Alignment &a, const spoa::Graph &g, const string &s) {
  long score = 0, n = 0, next = 0; int last = -1; const spoa::Graph::Node *node = nullptr; auto close = [&] { if (n) score -= min(4 + 2 * n, 23 + n); n = 0; };
  for (const auto &p : a) {
    int state = p.first < 0 ? 1 : p.second < 0 ? 2 : 0; if (state != last) close();
    if (p.first >= 0) {
      const auto *k = g.nodes()[p.first].get();
      if (node ? none_of(node->outedges.begin(), node->outedges.end(), [&](const spoa::Graph::Edge *e) { return e->head == k; }) : !k->inedges.empty()) { cerr << "error: not a path of the graph" << endl; exit(1); }
      node = k;
    }
    if (p.second >= 0 && p.second != next++) { cerr << "error: a base is skipped" << endl; exit(1); }
    if (state) n++; else score += g.decoder(node->code) == s[p.second] ? 2 : -4;
    last = state;
  }
  close(); if (next != long(s.size()) || !node->outedges.empty()) { cerr << "error: not end to end" << endl; exit(1); }
  return score;
}
static void alone(const vector<string> &seq, spoa::AlignmentEngine &engine, const char *list) {
  ifstream f(list); if (!f) { cerr << "error: no " << list << endl; exit(1); }
  for (size_t i, j; f >> i >> j;) {
    spoa::Graph g; g.AddAlignment({}, seq.at(i)); int32_t best = 0; auto a = engine.Align(seq.at(j), g, &best); long r = returned(a, g, seq[j]), n[3] = {}, run = 0, runs = 0; g.AddAlignment(a, seq[j]);
    auto m = g.GenerateMultipleSequenceAlignment(); int last = 0; vector<int> p{0}; auto end = [&] { if (run >= 20) runs += run; run = 0; };
    for (size_t k = 0; k < m[0].size(); k++) { int s = m[0][k] == '-' ? 1 : m[1][k] == '-' ? 2 : 0; if (!s) n[m[0][k] != m[1][k]]++; else if (s != last) n[2]++; if (!s && m[0][k] == m[1][k]) run++; else end(); last = s; p.push_back(p.back() + (!s && m[0][k] == m[1][k])); }
    long good = 0; for (size_t k = 0, last = 0; k + 64 < p.size(); k++) if (p[k + 64] - p[k] >= 45) { good += p[k + 64] - p[max(k, last)]; last = k + 64; }
    end(); cout << i << '\t' << j << '\t' << seq[i].size() << '\t' << seq[j].size() << '\t' << best << '\t' << r << '\t' << n[0] << '\t' << n[1] << '\t' << n[2] << '\t' << runs << '\t' << good << '\n';
  }
}
int main(int argc, char **argv) {
  vector<string> lines, seq; string l;
  while (getline(cin, l)) { if (l[0] == 's') { size_t t = l.rfind(' ') + 1; seq.push_back(l.substr(t)); seq.back().erase(remove(seq.back().begin(), seq.back().end(), '-'), seq.back().end()); l.resize(t); } lines.push_back(l); }
  auto engine = spoa::AlignmentEngine::Create(spoa::AlignmentType::kNW, 2, -4, -6, -2, -24, -1); spoa::Graph graph;
  if (argc > 1) { alone(seq, *engine, argv[1]); return 0; }
  for (size_t i = 0; i < seq.size(); i++) {
    int32_t best = 0; auto a = engine->Align(seq[i], graph, &best);
    if (i) cerr << i << '\t' << seq[i].size() << '\t' << best << '\t' << returned(a, graph, seq[i]) << '\n';
    graph.AddAlignment(a, seq[i]);
  }
  auto msa = graph.GenerateMultipleSequenceAlignment(); size_t i = 0;
  for (const auto &x : lines) cout << x << (x[0] == 's' ? msa[i++] : "") << '\n';
}
