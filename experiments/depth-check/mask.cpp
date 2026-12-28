// For every base of every sequence, the set of samples with an alignment on it (one bit per sample, samples sorted by name).
// PAF records of stdin are ORed into the mask file, which several running copies can share.
// Usage: mask FASTA.fai FASTA OUT.mask ext|hap|col|copies < PAF
//   ext: from the start to the end of each record. hap: as ext, but one bit per haplotype. col: only = and X columns, each checked against the bases of the FASTA.
//   copies: OUT.mask.1, .2 and .3 hold one bit per target haplotype for the query bases that have at least 1, 2 and 3 alignments to it (columns as in col),
//           OUT.mask.same one bit per target sample for those with an alignment to the chromosome of the same name (chrIV_chrXV holds both, chrIV_2 is a piece of chrIV).
#include "common.h"

int main(int argc, char **argv) {
    if (argc != 5) die("usage: mask FAI FASTA OUT ext|hap|col|copies < PAF");
    Seqs S(argv[1]);
    const bool hap = std::string(argv[4]) == "hap", copies = std::string(argv[4]) == "copies", col = copies || std::string(argv[4]) == "col";
    std::vector<char> fa;
    if (col) fa = S.bases(argv[2]);
    u64 *m = map_masks((argv[3] + std::string(copies ? ".same" : "")).c_str(), S.total, true), *c[3];
    std::vector<std::set<std::string>> chrom;
    for (auto &n : S.name) {
        std::istringstream f(n.substr(n.rfind('#') + 1)); std::set<std::string> r;
        for (std::string x; std::getline(f, x, '_');) if (x.find_first_not_of("0123456789") != std::string::npos) r.insert(x);
        chrom.push_back(r);
    }
    for (int k = 0; copies && k < 3; k++) c[k] = map_masks((std::string(argv[3]) + "." + std::to_string(k + 1)).c_str(), S.total, true);
    auto put = [&](i64 from, i64 to, u64 bit) {
        for (i64 i = from; i < to; i++) if (!(m[i] & bit)) __atomic_fetch_or(&m[i], bit, __ATOMIC_RELAXED);
    };
    i64 records = 0, columns[2] = {0, 0}, wrong = 0;
    std::string line;
    while (std::getline(std::cin, line)) {
        Paf p(line, S);
        records++;
        const u64 qb = hap ? S.hbit(p.q) : S.bit(p.q), tb = hap ? S.hbit(p.t) : S.bit(p.t);
        const bool same = std::any_of(chrom[p.q].begin(), chrom[p.q].end(), [&](const std::string &x) { return chrom[p.t].count(x) > 0; });
        if (!col) { put(S.off[p.q] + p.qs, S.off[p.q] + p.qe, tb); put(S.off[p.t] + p.ts, S.off[p.t] + p.te, qb); continue; }
        p.walk([&](char op, i64 n, i64 q, i64 t) {   // q, t: first base of the run on the forward strand of each sequence
            if (op != '=' && op != 'X') { if (op == 'M') die("M in the CIGAR: use --eqx"); return; }
            const i64 a = S.off[p.q] + q, b = S.off[p.t] + t;
            for (i64 i = 0; i < n; i++) wrong += (p.rev ? comp(fa[a + n - 1 - i]) == fa[b + i] : fa[a + i] == fa[b + i]) != (op == '=');
            columns[op == 'X'] += n;
            if (!copies) { put(a, a + n, tb); put(b, b + n, qb); return; }
            if (same) put(a, a + n, tb);
            const u64 h = S.hbit(p.t);
            for (i64 i = a; i < a + n; i++) for (int k = 0; k < 3 && (__atomic_fetch_or(&c[k][i], h, __ATOMIC_RELAXED) & h); k++);
        });
    }
    fprintf(stderr, "mask %s: %lld records, %lld = columns, %lld X columns, %lld columns that disagree with the bases\n", argv[3], records, columns[0], columns[1], wrong);
    return wrong != 0;
}
