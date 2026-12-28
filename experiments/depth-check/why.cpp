// Which other sets have the aligned bases of one PAF set: every = or X column (b, h) of the PAF is seen from both sequences, and counted by
//   first: the first of the masks that has the sample of h at b, none if no mask has it. pair: species of b and of h.
//   copies: alignments of b to the haplotype of h when minimap2 keeps all chains (0 to 3, 3 is 3 or more).
//   identity: matches in the block of 100 alignment columns around the column, a gap counts as one column.
// Usage: why FASTA.fai COPIES_PREFIX SPECIES.tsv MASK... < PAF > table
#include "common.h"

int main(int argc, char **argv) {
    if (argc < 5) die("usage: why FAI COPIES_PREFIX SPECIES MASK... < PAF");
    Seqs S(argv[1]);
    const int O = argc - 4; std::vector<const u64 *> other; const u64 *c[3];
    for (int k = 0; k < O; k++) other.push_back(map_masks(argv[4 + k], S.total, false));
    for (int k = 0; k < 3; k++) c[k] = map_masks((std::string(argv[2]) + "." + std::to_string(k + 1)).c_str(), S.total, false);
    std::vector<std::string> species; std::map<std::string, int> of; std::string h, x;
    for (std::ifstream f(argv[3]); f >> h >> x >> x;) {
        auto i = std::find(species.begin(), species.end(), x);
        of[h] = i - species.begin();
        if (i == species.end()) species.push_back(x);
    }
    std::vector<int> sp;
    for (auto &n : S.name) sp.push_back(of.at(n.substr(0, n.find('#', n.find('#') + 1))));
    const int G = species.size(), I = 6;                    // identity classes
    std::vector<i64> n((O + 1) * G * G * 4 * I);
    const char *iname[I] = {"95-100", "90-95", "85-90", "80-85", "70-80", "0-70"};
    std::string line;
    while (std::getline(std::cin, line)) {
        Paf p(line, S);
        if (S.sample[p.q] == S.sample[p.t]) continue;
        const u64 qb = S.bit(p.q), tb = S.bit(p.t), qh = S.hbit(p.q), th = S.hbit(p.t);
        std::vector<std::pair<i64, i64>> block; int match = 0, cols = 0;
        auto flush = [&]() {
            const int i = match >= 0.95 * cols ? 0 : match >= 0.9 * cols ? 1 : match >= 0.85 * cols ? 2 : match >= 0.8 * cols ? 3 : match >= 0.7 * cols ? 4 : 5;
            for (auto &z : block) for (int side = 0; side < 2; side++) {
                const i64 b = side ? z.second : z.first; const u64 s = side ? qb : tb, hb = side ? qh : th;
                const int k = (c[0][b] & hb) ? (c[1][b] & hb) ? (c[2][b] & hb) ? 3 : 2 : 1 : 0;
                int o = 0; while (o < O && !(other[o][b] & s)) o++;
                n[((o * G + sp[side ? p.t : p.q]) * G + sp[side ? p.q : p.t]) * 4 * I + k * I + i]++;
            }
            block.clear(); match = cols = 0;
        };
        p.walk([&](char op, i64 len, i64 q, i64 t) {
            if (op != '=' && op != 'X') { if (++cols == 100) flush(); return; }
            for (i64 i = 0; i < len; i++) {
                block.push_back({S.off[p.q] + (p.rev ? q + len - 1 - i : q + i), S.off[p.t] + t + i});
                match += op == '=';
                if (++cols == 100) flush();
            }
        });
        if (cols) flush();
    }
    auto name = [&](int o) { const std::string x = o < O ? argv[4 + o] : "none"; const size_t k = x.rfind('/') + 1; return x.substr(k, x.rfind(".mask") - k); };
    for (int a = 0; a <= O; a++) for (int g = 0; g < G; g++) for (int o = 0; o < G; o++) for (int k = 0; k < 4; k++) for (int i = 0; i < I; i++)
        if (const i64 z = n[((a * G + g) * G + o) * 4 * I + k * I + i]) printf("%s\t%s\t%s\t%d\t%s\t%lld\n", name(a).c_str(), species[g].c_str(), species[o].c_str(), k, iname[i], z);
    return 0;
}
