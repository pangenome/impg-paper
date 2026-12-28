// Why impg depth leaves a sample out of a row although an alignment joins a base of the row to that sample: for each base b (first row that reports it: r)
// and each sample outside r with a homolog h of b, one bit in one of four mask files:
//   earlier: h (from the CIGAR) is in a row before r. linear: h is not, but the position that impg interpolates linearly is.
//   gap: b faces a gap of the alignment, and the interpolated position is in a row before r. later: neither position is in a row before r.
// Usage: claims FASTA.fai ROWS_PREFIX OUT_PREFIX < PAF
#include "rows.h"

int main(int argc, char **argv) {
    if (argc != 4) die("usage: claims FAI ROWS_PREFIX OUT_PREFIX < PAF");
    Seqs S(argv[1]);
    const auto rows = read_rows(argv[2], S);
    std::vector<uint32_t> first(S.total, 0);
    for (size_t r = 0; r < rows.size(); r++) for (auto &c : rows[r].cells) for (i64 b = S.off[c.seq] + c.s; b < S.off[c.seq] + c.e; b++) if (!first[b]) first[b] = r + 1;
    if (std::count(first.begin(), first.end(), 0u)) die("bases in no row");
    u64 *m[4]; const char *names[4] = {"earlier", "linear", "gap", "later"};
    for (int k = 0; k < 4; k++) m[k] = map_masks((std::string(argv[3]) + "." + names[k]).c_str(), S.total, true);
    std::string line;
    while (std::getline(std::cin, line)) {
        Paf p(line, S);
        const i64 Q = S.off[p.q], T = S.off[p.t], ql = p.qe - p.qs, tl = p.te - p.ts;
        const u64 qb = S.bit(p.q), tb = S.bit(p.t);
        if (qb == tb) continue;
        auto see = [&](i64 b, u64 other, i64 h, i64 lin) {
            const uint32_t r = first[b];
            if (rows[r - 1].set & other) return;
            const int k = h >= 0 && first[h] < r ? 0 : first[lin] < r ? (h >= 0 ? 1 : 2) : 3;
            if (!(m[k][b] & other)) __atomic_fetch_or(&m[k][b], other, __ATOMIC_RELAXED);
        };
        auto lin_q = [&](i64 t) { const i64 o = std::min(ql - 1, (i64)((double)(t - p.ts) * ql / tl)); return Q + (p.rev ? p.qe - 1 - o : p.qs + o); };
        auto lin_t = [&](i64 q) { const i64 o = std::min(tl - 1, (i64)((double)((p.rev ? p.qe - 1 - q : q - p.qs)) * tl / ql)); return T + p.ts + o; };
        p.walk([&](char op, i64 n, i64 q, i64 t) {
            const bool both = op == '=' || op == 'X';
            for (i64 i = 0; i < n; i++) {
                const i64 a = p.rev ? q + n - 1 - i : q + i, b = t + i;
                if (both || op == 'D') see(T + b, qb, both ? Q + a : -1, lin_q(b));
                if (both || op == 'I') see(Q + a, tb, both ? T + b : -1, lin_t(a));
            }
        });
    }
    return 0;
}
