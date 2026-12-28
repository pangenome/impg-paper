// Samples that share an exact k-mer (either strand, anywhere) that covers the base: homologs that exist without any aligner, a lower bound of the number of samples.
// The k-mer is a 61-bit polynomial hash (modulus 2^61 - 1), k-mers with a letter other than A, C, G, T are left out.
// Usage: kmers FASTA.fai FASTA K OUT.mask
#include "common.h"
#include <functional>
static const u64 P = (1ULL << 61) - 1;
static u64 mul(u64 a, u64 b) { const unsigned __int128 z = (unsigned __int128)a * b; const u64 r = (u64)(z & P) + (u64)(z >> 61); return r >= P ? r - P : r; }
static u64 add(u64 a, u64 b) { const u64 r = a + b; return r >= P ? r - P : r; }
static u64 power(u64 a, u64 e) { u64 r = 1; for (; e; e >>= 1, a = mul(a, a)) if (e & 1) r = mul(r, a); return r; }

int main(int argc, char **argv) {
    if (argc != 5) die("usage: kmers FAI FASTA K OUT.mask");
    Seqs S(argv[1]); const std::vector<char> fa = S.bases(argv[2]); const i64 k = atoll(argv[3]);
    u64 *out = map_masks(argv[4], S.total, true);
    const u64 B = 1000003ULL * 1000033ULL, top = power(B, k - 1), inv = power(B, P - 2), size = 1ULL << 28;
    std::vector<u64> pw; for (i64 i = 0; i < k; i++) pw.push_back(power(B, i));
    std::vector<u64> key(size, 0), val(size, 0);
    auto code = [](char c) -> u64 { switch (c) { case 'A': return 1; case 'C': return 2; case 'G': return 3; case 'T': return 4; default: return 0; } };   // 5 - code: the other strand
    auto slot = [&](u64 h) { u64 i = (h * 0x9E3779B97F4A7C15ULL) >> 36; while (key[i] && key[i] != h) i = (i + 1) & (size - 1); return i; };
    i64 used = 0, kmers = 0;
    auto each = [&](int s, std::function<void(i64, u64)> f) {   // first base and canonical hash of every k-mer of sequence s
        const char *x = &fa[S.off[s]]; const i64 n = S.len[s]; u64 a = 0, b = 0; i64 good = 0;
        for (i64 i = 0; i < n; i++) {
            const u64 c = code(x[i]);
            if (!c) { good = 0; a = b = 0; continue; }
            if (good == k) { const u64 o = code(x[i - k]); a = add(a, P - mul(o, top)); b = mul(add(b, P - (5 - o)), inv); good--; }
            a = add(mul(a, B), c); b = add(b, mul(5 - c, pw[good])); good++;
            if (good == k) f(S.off[s] + i - k + 1, std::min(a, b) + 1);
        }
    };
    for (size_t s = 0; s < S.name.size(); s++) each(s, [&](i64, u64 h) { const u64 i = slot(h); if (!key[i]) { key[i] = h; if (++used > (i64)size * 3 / 4) die("k-mer table too small"); } val[i] |= S.bit(s); kmers++; });
    for (size_t s = 0; s < S.name.size(); s++) each(s, [&](i64 p, u64 h) { const u64 v = val[slot(h)]; for (i64 j = p; j < p + k; j++) out[j] |= v; });
    fprintf(stderr, "kmers k=%lld: %lld k-mers, %lld different ones\n", k, kmers, used);
    return 0;
}
