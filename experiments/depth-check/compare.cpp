// impg depth rows against independent sample sets per base.
// Usage: compare FASTA.fai DEPTH_DIR MASK_DIR PLACES.bed GROUPS.tsv OUT_DIR MINIMAP2_SETTING...
// Sets of samples at a base, its own sample always included: paper and nomerge (the impg row that reports it), ext and col (FastGA alignments of the paper: extents, aligned columns),
// raw.ext and raw (the same for FastGA before the filter), only1to1 and onlyscaffold (aligned columns with only one step of the filter), and S.ext and S for each minimap2 setting S.
// MASK_DIR/copies.1 to .3 and copies.same (mask.cpp): haplotypes with at least 1, 2 and 3 alignments to the base, for the copies column of pairs.tsv (0 to 3, 3 is 3 or more),
// and samples with an alignment to the chromosome of the same name.
// Views: anchor (every anchor base once), S288C (the anchor bases on S288C), weighted (anchor bases, each with the bases of all samples of its row),
// every (every reported base, seen from its own sequence), cerevisiae (as every, only the S. cerevisiae bases and samples), AIS (as every, only the bases of the sample with two haplotypes),
// near (as every, only the bases and samples of the 45 samples other than S. eubayanus and S. kudriavzevii).
// Classes: all samples, more than half, more than a tenth, the rest.
// classes.tsv: from the rows of the paper and from ext, which is region mode, to each set. cause = the last step whose class differs from the class in the set:
// merge, rows (the other rules of the rows), gap (extents to aligned columns), filter, aligner. For S.ext every step is by extents.
// rules.tsv: bases of the cause rows against ext, by the rule that gives the class of the alignments back: each_base_once (samples that align to the anchor interval),
// count_of_the_anchor (samples that do not), either or both of them. Twice: a sample aligns to the anchor if it does at one base of it, or at every base.
// filter.tsv: each base once, pairs of FastGA before the filter (aligned columns), kept or not in the extents of the filtered file, and those that each minimap2 setting has too (aligned columns).
#include "rows.h"
#define N(x) __builtin_popcountll(x)
static int index(std::vector<std::string> &v, const std::string &x) {
    const auto i = std::find(v.begin(), v.end(), x);
    if (i == v.end()) v.push_back(x);
    return std::find(v.begin(), v.end(), x) - v.begin();
}

int main(int argc, char **argv) {
    if (argc < 7) die("usage: compare FAI DEPTH_DIR MASK_DIR PLACES GROUPS OUT MASK...");
    Seqs S(argv[1]);
    const std::string depth = argv[2], masks = argv[3], out = argv[6];
    const auto paper = read_rows(depth + "/paper", S), rows = read_rows(depth + "/nomerge", S);
    enum { PAPER, NOMERGE, EXT, COL, RAWE, RAW, O1, OS, F };   // F: first minimap2 set, extents and aligned columns in turn
    std::vector<std::string> set = {"paper", "nomerge", "ext", "col", "raw.ext", "raw", "only1to1", "onlyscaffold"}, place = {"other"}, group = {"cerevisiae", "AIS"};
    for (int i = 7; i < argc; i++) { set.push_back(std::string(argv[i]) + ".ext"); set.push_back(argv[i]); }
    const char *left_name[6] = {"earlier", "linear", "gap", "later", "second_report", "none"};
    const int M = set.size(), P = 8, G = 5, V = 7, A = 3, K = 8;    // A: paper, nomerge and ext are compared with every set
    std::vector<u64 *> m(M + 8, nullptr);                    // sample sets, the four masks of claims.cpp, the four of the copies
    for (int k = 2; k < M; k++) m[k] = map_masks((masks + "/" + set[k] + ".mask").c_str(), S.total, false);
    for (int k = 0; k < 4; k++) m[M + k] = map_masks((masks + "/claims." + left_name[k]).c_str(), S.total, false);
    for (int k = 0; k < 4; k++) m[M + 4 + k] = map_masks((masks + "/copies." + (k < 3 ? std::to_string(k + 1) : "same")).c_str(), S.total, false);
    std::map<int, u64> sample_of_hap;
    for (size_t i = 0; i < S.name.size(); i++) sample_of_hap[S.hap[i]] = S.bit(i);
    auto to_samples = [&](u64 h) { u64 r = 0; for (; h; h &= h - 1) r |= sample_of_hap[__builtin_ctzll(h)]; return r; };
    std::vector<uint8_t> loc(S.total, 0), seen(S.total, 0);  // place of each base (later lines win), base already reported by an earlier row
    std::string n, x; i64 a0, b0;
    for (std::ifstream f(argv[4]); f >> n >> a0 >> b0 >> x;) std::fill(loc.begin() + S.off[S.at(n)] + a0, loc.begin() + S.off[S.at(n)] + b0, index(place, x));
    std::map<std::string, int> hap;
    for (std::ifstream f(argv[5]); f >> n >> x >> x;) hap[n] = index(group, x);
    if ((int)place.size() > P || (int)group.size() != G) die("too many places, or not 5 groups");
    std::vector<int> sp(S.name.size()); std::vector<u64> of(G, 0);
    for (size_t i = 0; i < sp.size(); i++) { const auto &q = S.name[i]; sp[i] = hap.at(q.substr(0, q.find('#', q.find('#') + 1))); of[sp[i]] |= S.bit(i); }
    const u64 all = (1ULL << S.samples.size()) - 1, far = of[index(group, "eubayanus")] | of[index(group, "kudriavzevii")], keep[V] = {all, all, all, all, of[0] | of[1], all, all & ~far};
    if (N(far) != 2) die("not two far outgroup samples");
    auto cls = [&](int c, int v) { const int z = N(keep[v]); return c == z ? 0 : 2 * c > z ? 1 : 10 * c > z ? 2 : 3; };

    const int R = 13, Q = 6;                                 // reasons of the pairs, see pair_name, and causes of classes.tsv
    std::vector<double> num(V * M * 48), mat(V * A * M * 48 * 48), eq(V * A * M * 7);
    std::vector<i64> left(2 * G * 6 * 3), change(2 * M * G * P * 4 * 4 * Q * 4), pairs(M * G * P * G * R * K), rule(2 * 2 * G * 4 * 4 * 4 * 4);
    struct Chain { std::vector<int> set, cause; };           // steps from the rows of the paper to a set, and the cause that each step stands for
    std::map<int, Chain> chain = {{EXT, {{PAPER, NOMERGE, EXT}, {1, 2}}}};
    for (int k = F; k < M; k += 2) { chain[k] = {{PAPER, NOMERGE, EXT, RAWE, k}, {1, 2, 4, 5}}; chain[k + 1] = {{PAPER, NOMERGE, EXT, COL, RAW, k + 1}, {1, 2, 3, 4, 5}}; }
    i64 beyond = 0; size_t parent = 0;
    std::vector<u64> s(M); std::vector<int> c(M);
    std::vector<u64> any_paper(paper.size()), any_row(rows.size());   // samples with an alignment anywhere in the anchor interval
    for (auto &r : rows) {
        while (parent < paper.size() && !(paper[parent].seq == r.seq && paper[parent].s <= r.s && r.e <= paper[parent].e)) parent++;
        if (parent == paper.size() || (r.set & ~paper[parent].set)) die("a nomerge row is not inside a paper row");
        s[0] = paper[parent].set; s[1] = r.set;
        u64 any = 0, every = all;                            // samples with an alignment to one base and to every base of the anchor interval
        for (i64 b = S.off[r.seq] + r.s; b < S.off[r.seq] + r.e; b++) { any |= m[EXT][b] | S.bit(r.seq); every &= m[EXT][b] | S.bit(r.seq); }
        for (auto &cell : r.cells) {
            const bool anchor = cell.seq == r.seq && cell.s == r.s && cell.e == r.e;
            const u64 own = S.bit(cell.seq); const int g = sp[cell.seq];
            const i64 end = S.off[cell.seq] + cell.e;
            for (i64 b = S.off[cell.seq] + cell.s, e; b < end; b = e) {
                auto same = [&](i64 q) { if (loc[q] != loc[b] || seen[q] != seen[b]) return false; for (int k = 2; k < M + 8; k++) if (m[k][q] != m[k][b]) return false; return true; };
                for (e = b + 1; e < end && same(e); e++);     // bases with the same sets are counted together
                const i64 bp = e - b;
                for (int k = 2; k < M; k++) s[k] = m[k][b] | own;
                for (int k = 0; k < M; k++) c[k] = cls(N(s[k]), 0);
                const double w[V] = {double(anchor * bp), double(anchor && S.samples[S.sample[cell.seq]] == "S288C" ? bp : 0), anchor * (double)bp * r.bases / (r.e - r.s), (double)bp, double(g < 2 ? bp : 0), double(g == 1 ? bp : 0), double(own & far ? 0 : bp)};
                for (int v = 0; v < V; v++) if (w[v] > 0) for (int k = 0; k < M; k++) {
                    const u64 t = s[k] & keep[v];
                    num[(v * M + k) * 48 + N(t)] += w[v];
                    for (int a = 0; a < A; a++) {
                        const u64 u = s[a] & keep[v]; const int i = (v * A + a) * M + k;
                        mat[(i * 48 + N(u)) * 48 + N(t)] += w[v];
                        const int z[7] = {1, N(u) == N(t), u == t, cls(N(u), v) == cls(N(t), v), N(u & t), N(u & ~t), N(t & ~u)};
                        for (int j = 0; j < 7; j++) eq[i * 7 + j] += w[v] * z[j];
                    }
                }
                if (anchor) { any_paper[parent] |= s[EXT]; any_row[&r - &rows[0]] |= s[EXT]; beyond += bp * N(s[1] & ~s[EXT]); }   // beyond: samples of the row without an alignment
                const u64 lost = s[EXT] & ~s[1];             // samples with an alignment that the row leaves out
                if (lost) for (int t = 0; t < G; t++) {
                    u64 rest = lost & of[t];
                    auto put = [&](int k, u64 x) { i64 *z = &left[((anchor * G + t) * 6 + k) * 3]; z[0] += bp * N(x & ~any); z[1] += bp * N(x & any & ~every); z[2] += bp * N(x & every); };
                    if (seen[b]) { put(4, rest); continue; }
                    for (int k : {3, 1, 2, 0}) { put(k, rest & m[M + k][b]); rest &= ~m[M + k][b]; }
                    put(5, rest);
                }
                if (c[0] != c[EXT] && c[1] != c[EXT]) {      // which rule of the rows changes the class
                    auto which = [&](u64 on) { if (c[1] < c[EXT]) return 1; const bool x = cls(N(s[1] | (lost & on)), 0) <= c[EXT], y = cls(N(s[1] | (lost & ~on)), 0) <= c[EXT]; return x ? y ? 2 : 0 : y ? 1 : 3; };
                    rule[(((((c[0] < c[EXT]) * 2 + anchor) * G + g) * 4 + c[0]) * 4 + c[EXT]) * 16 + which(any) * 4 + which(every)] += bp;
                }
                const u64 n1 = to_samples(m[M + 4][b]), n2 = to_samples(m[M + 5][b]), n3 = to_samples(m[M + 6][b]), eq = m[M + 7][b], copies[K] = {~n1 & ~eq, n1 & ~n2 & ~eq, n2 & ~n3 & ~eq, n3 & ~eq, ~n1 & eq, n1 & ~n2 & eq, n2 & ~n3 & eq, n3 & eq};
                for (int from : {PAPER, EXT}) for (auto &[k, z] : chain) {
                    int step = -1; for (size_t i = from == EXT ? 2 : 0; i < z.cause.size(); i++) if (c[z.set[i]] != c[k]) step = i;   // last step whose class differs from the class in set k
                    const u64 moved = step < 0 ? 0 : s[z.set[step]] ^ s[z.set[step + 1]];   // samples that this step adds or removes
                    const int who = ((moved & keep[4]) != 0) + 2 * ((moved & ~keep[4]) != 0);
                    change[(((((((from == EXT ? M : 0) + k) * G + g) * P + loc[b]) * 4 + c[from]) * 4 + c[k]) * Q + (step < 0 ? 0 : z.cause[step])) * 4 + who] += bp;
                    if (from == EXT || k == EXT || (k - F) % 2 == 0) continue;   // pairs: the rows of the paper, aligned columns only
                    const u64 add = s[k] & ~s[0], mis = s[0] & ~s[k], cut = add & ~s[EXT] & s[RAW], no = add & ~s[EXT] & ~s[RAW];
                    const u64 why[R] = {add & s[COL], add & ~s[COL] & s[EXT], cut & ~s[O1] & s[OS], cut & s[O1] & ~s[OS], cut & ~s[O1] & ~s[OS], cut & s[O1] & s[OS], no & s[RAWE], no & ~s[RAWE],
                                        mis & ~s[1], mis & s[1] & s[COL], mis & s[1] & ~s[COL] & s[EXT], mis & s[1] & ~s[EXT], s[0] & s[k] & ~own};
                    for (int j = 0; j < R; j++) if (why[j]) for (int t = 0; t < G; t++) for (int q = 0; q < K; q++) pairs[((((k * G + g) * P + loc[b]) * G + t) * R + j) * K + q] += bp * N(why[j] & of[t] & copies[q]);
                }
            }
            std::fill(seen.begin() + S.off[cell.seq] + cell.s, seen.begin() + end, 1);
        }
    }
    const int T = 5, L = 1 + (M - F) / 2;                    // steps of the filter (step_name), and one count for all pairs and for those of each minimap2 setting
    std::vector<i64> filter(P * G * G * T * K * L);
    for (size_t q = 0; q < S.name.size(); q++) for (i64 b = S.off[q], end = b + S.len[q], e; b < end; b = e) {
        auto same = [&](i64 x) { if (loc[x] != loc[b]) return false; for (int k = 2; k < M + 8; k++) if (m[k][x] != m[k][b]) return false; return true; };
        for (e = b + 1; e < end && same(e); e++);
        const u64 on = m[RAW][b] & ~S.bit(q), cut = on & ~m[EXT][b], o1 = m[O1][b], os = m[OS][b], step[T] = {on & m[EXT][b], cut & ~o1 & os, cut & o1 & ~os, cut & ~o1 & ~os, cut & o1 & os};
        const u64 n1 = to_samples(m[M + 4][b]), n2 = to_samples(m[M + 5][b]), n3 = to_samples(m[M + 6][b]), eq = m[M + 7][b], copies[K] = {~n1 & ~eq, n1 & ~n2 & ~eq, n2 & ~n3 & ~eq, n3 & ~eq, ~n1 & eq, n1 & ~n2 & eq, n2 & ~n3 & eq, n3 & eq};
        if (on) for (int t = 0; t < G; t++) for (int j = 0; j < T; j++) for (int k = 0; k < K; k++) if (const u64 x = step[j] & of[t] & copies[k])
            for (int l = 0; l < L; l++) filter[((((loc[b] * G + sp[q]) * G + t) * T + j) * K + k) * L + l] += (e - b) * N(l ? x & m[F + 2 * l - 1][b] : x);
    }

    place.resize(P);
    const char *view[V] = {"anchor", "S288C", "weighted", "every", "cerevisiae", "AIS", "near"}, *cw[4] = {"47", "24-46", "5-23", "1-4"}, *cause[Q] = {"same", "merge", "rows", "gap", "filter", "aligner"}, *who[4] = {"none", "cerevisiae", "outgroup", "both"};
    const char *pair_name[R] = {"other_row", "gap", "filter_1to1", "filter_scaffold", "filter_each_step", "filter_both_steps", "gap_before_the_filter", "not_in_FastGA", "merge", "FastGA_only", "gap", "through_anchor", "both"};
    const char *rule_name[4] = {"each_base_once", "count_of_the_anchor", "either", "both"}, *on_name[3] = {"no_base", "some_bases", "every_base"}, *step_name[T] = {"kept", "filter_1to1", "filter_scaffold", "filter_each_step", "filter_both_steps"};
    std::ofstream f;
    auto table = [&](const char *t, const char *head) { if (f.is_open()) f.close(); f.open(out + "/" + t); if (!f) die(std::string("cannot write ") + t); f << std::fixed; f.precision(0); f << head << '\n'; };
    table("numbers.tsv", "view\tset\tsamples\tbp");
    for (int v = 0; v < V; v++) for (int k = 0; k < M; k++) for (int i = 1; i <= N(keep[v]); i++) f << view[v] << '\t' << set[k] << '\t' << i << '\t' << num[(v * M + k) * 48 + i] << '\n';
    table("matrix.tsv", "view\trows\tset\tsamples_row\tsamples_set\tbp");
    for (int a = 0; a < A; a++) for (auto &[k, _] : chain) for (int i = 1; i < 48; i++) for (int j = 1; j < 48; j++)
        if (const double z = mat[(((3 * A + a) * M + k) * 48 + i) * 48 + j]) f << view[3] << '\t' << set[a] << '\t' << set[k] << '\t' << i << '\t' << j << '\t' << z << '\n';
    table("equal.tsv", "view\trows\tset\tbp\tsame_number_bp\tsame_samples_bp\tsame_class_bp\tpairs_both\tpairs_only_row\tpairs_only_set");
    for (int v = 0; v < V; v++) for (int a = 0; a < A; a++) for (int k = 0; k < M; k++) {
        f << view[v] << '\t' << set[a] << '\t' << set[k];
        for (int j = 0; j < 7; j++) f << '\t' << eq[((v * A + a) * M + k) * 7 + j];
        f << '\n';
    }
    table("intervals.tsv", "rows\tintervals\tsame_number_intervals\tsame_samples_intervals\tbp\tsame_number_bp\tsame_samples_bp");
    for (int a = 0; a < 2; a++) {
        i64 z[6] = {0};
        for (size_t i = 0; i < (a ? rows : paper).size(); i++) {
            const Row &r = (a ? rows : paper)[i]; const u64 u = (a ? any_row : any_paper)[i]; const i64 l = r.e - r.s; const bool q = N(u) == N(r.set), t = u == r.set;
            z[0]++; z[1] += q; z[2] += t; z[3] += l; z[4] += q * l; z[5] += t * l;
        }
        f << set[a]; for (i64 v : z) f << '\t' << v; f << '\n';
    }
    table("left_out.tsv", "base\tgroup_of_the_sample\twhy\tthe_sample_aligns_to_the_anchor_interval_at\tpairs");
    for (int a = 0; a < 2; a++) for (int t = 0; t < G; t++) for (int k = 0; k < 6; k++) for (int o = 0; o < 3; o++) f << (a ? "anchor" : "homolog") << '\t' << group[t] << '\t' << left_name[k] << '\t' << on_name[o] << '\t' << left[((a * G + t) * 6 + k) * 3 + o] << '\n';
    table("rules.tsv", "the_row_has\tbase\tgroup\tclass_paper\tclass_set\trule\trule_if_every_base_must_align\tbp");
    for (int d = 0; d < 2; d++) for (int a = 0; a < 2; a++) for (int g = 0; g < G; g++) for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) for (int x = 0; x < 4; x++) for (int y = 0; y < 4; y++)
        if (const i64 z = rule[((((d * 2 + a) * G + g) * 4 + i) * 4 + j) * 16 + x * 4 + y]) f << (d ? "more" : "fewer") << '\t' << (a ? "anchor" : "homolog") << '\t' << group[g] << '\t' << cw[i] << '\t' << cw[j] << '\t' << rule_name[x] << '\t' << rule_name[y] << '\t' << z << '\n';
    table("classes.tsv", "rows\tset\tgroup\tplace\tclass_rows\tclass_set\tcause\tsamples_that_the_step_changes\tbp");
    for (int from : {PAPER, EXT}) for (auto &[k, _] : chain) if (from != k) for (int g = 0; g < G; g++) for (int p = 0; p < P; p++) for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) for (int q = 0; q < Q; q++) for (int o = 0; o < 4; o++)
        if (const i64 z = change[(((((((from == EXT ? M : 0) + k) * G + g) * P + p) * 4 + i) * 4 + j) * Q + q) * 4 + o]) f << set[from] << '\t' << set[k] << '\t' << group[g] << '\t' << place[p] << '\t' << cw[i] << '\t' << cw[j] << '\t' << cause[q] << '\t' << who[o] << '\t' << z << '\n';
    table("pairs.tsv", "set\tgroup\tplace\tgroup_of_the_sample\tdirection\twhy\tcopies\tsame_chromosome\tpairs");
    for (int k = F; k < M; k++) for (int g = 0; g < G; g++) for (int p = 0; p < P; p++) for (int t = 0; t < G; t++) for (int j = 0; j < R; j++) for (int q = 0; q < K; q++)
        if (const i64 z = pairs[((((k * G + g) * P + p) * G + t) * R + j) * K + q]) f << set[k] << '\t' << group[g] << '\t' << place[p] << '\t' << group[t] << '\t' << (j < 8 ? "only_minimap2" : j < 12 ? "only_impg" : "both") << '\t' << pair_name[j] << '\t' << q % 4 << '\t' << q / 4 << '\t' << z << '\n';
    table("filter.tsv", "place\tgroup\tgroup_of_the_sample\tstep\tcopies\tsame_chromosome\tpairs");
    f.seekp(-1, std::ios::cur); for (int l = 1; l < L; l++) f << "\tin_" << set[F + 2 * l - 1]; f << '\n';
    for (int p = 0; p < P; p++) for (int g = 0; g < G; g++) for (int t = 0; t < G; t++) for (int j = 0; j < T; j++) for (int k = 0; k < K; k++) if (const i64 *z = &filter[((((p * G + g) * G + t) * T + j) * K + k) * L]; z[0]) {
        f << place[p] << '\t' << group[g] << '\t' << group[t] << '\t' << step_name[j] << '\t' << k % 4 << '\t' << k / 4; for (int l = 0; l < L; l++) f << '\t' << z[l]; f << '\n'; }
    fprintf(stderr, "compare: %zu rows, %zu nomerge rows, %lld (anchor base, sample) pairs of a row without an alignment\n", paper.size(), rows.size(), beyond);
    return 0;
}
