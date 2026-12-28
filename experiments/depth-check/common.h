// Sequences of a FASTA index with their sample bits, PAF records with a CIGAR walk, and mask files.
#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <unordered_map>
#include <vector>
typedef uint64_t u64;
typedef long long i64;

[[noreturn]] inline void die(const std::string &m) { fprintf(stderr, "error: %s\n", m.c_str()); exit(1); }
inline char comp(char c) { switch (c) { case 'A': return 'T'; case 'C': return 'G'; case 'G': return 'C'; case 'T': return 'A'; default: return c; } }

struct Seqs {
    std::vector<std::string> name, samples;
    std::vector<i64> len, off;               // off: first base of the sequence in a mask file
    std::vector<int> sample, hap;            // hap: number of the haplotype (SAMPLE#HAPLOTYPE), in the order of the file
    std::unordered_map<std::string, int> id;
    std::vector<std::array<i64, 3>> fa;      // offset, bases per line, bytes per line
    i64 total = 0;
    explicit Seqs(const char *fai) {
        std::ifstream f(fai);
        std::string n; i64 l, o, b, w;
        std::set<std::string> s;
        while (f >> n >> l >> o >> b >> w) {
            id[n] = name.size(); name.push_back(n); len.push_back(l); off.push_back(total); fa.push_back({{o, b, w}});
            total += l; s.insert(n.substr(0, n.find('#')));
        }
        samples.assign(s.begin(), s.end());
        if (name.empty() || samples.size() > 64) die("no sequence, or more than 64 samples");
        std::map<std::string, int> h;
        for (auto &x : name) {
            sample.push_back(std::lower_bound(samples.begin(), samples.end(), x.substr(0, x.find('#'))) - samples.begin());
            hap.push_back(h.emplace(x.substr(0, x.find('#', x.find('#') + 1)), h.size()).first->second);
        }
        if (h.size() > 64) die("more than 64 haplotypes");
    }
    int at(const std::string &n) const { auto i = id.find(n); if (i == id.end()) die("sequence not in the FASTA index: " + n); return i->second; }
    u64 bit(int seq) const { return 1ULL << sample[seq]; }
    u64 hbit(int seq) const { return 1ULL << hap[seq]; }
    std::vector<char> bases(const char *path) const {
        std::vector<char> v(total);
        std::ifstream f(path, std::ios::binary);
        std::string buf;
        for (size_t i = 0; i < name.size(); i++) {
            const i64 bytes = len[i] + (len[i] + fa[i][1] - 1) / fa[i][1] * (fa[i][2] - fa[i][1]);
            buf.resize(bytes); f.seekg(fa[i][0]); f.read(&buf[0], bytes); f.clear();
            i64 k = 0;
            for (char c : buf) if (c != '\n' && k < len[i]) v[off[i] + k++] = toupper(c);
            if (k != len[i]) die("short sequence " + name[i]);
        }
        return v;
    }
};

struct Paf {
    int q, t; bool rev; i64 qs, qe, ts, te; const char *cigar = nullptr;
    Paf(const std::string &line, const Seqs &S) {
        std::istringstream f(line.substr(0, 1000));
        std::string qn, tn, strand; i64 ql, tl;
        if (!(f >> qn >> ql >> qs >> qe >> strand >> tn >> tl >> ts >> te)) die("bad PAF line: " + line.substr(0, 200));
        q = S.at(qn); t = S.at(tn); rev = strand == "-";
        if (ql != S.len[q] || tl != S.len[t]) die("sequence length differs from the FASTA index: " + qn + " " + tn);
        const size_t c = line.find("\tcg:Z:");
        if (c != std::string::npos) cigar = line.c_str() + c + 6;
    }
    template <class F> void walk(F f) const {
        if (!cigar) die("PAF record without a CIGAR");
        i64 qp = rev ? qe : qs, tp = ts;
        for (const char *c = cigar; *c && *c != '\t';) {
            char *e; const i64 n = strtoll(c, &e, 10); const char op = *e; c = e + 1;
            const bool onq = strchr("=XMI", op), ont = strchr("=XMDN", op);
            if (!onq && !ont) die(std::string("unknown CIGAR operation ") + op);
            if (rev && onq) qp -= n;
            f(op, n, qp, tp);
            if (!rev && onq) qp += n;
            if (ont) tp += n;
        }
        if (qp != (rev ? qs : qe) || tp != te) die("CIGAR and coordinates of a PAF record disagree");
    }
};

inline u64 *map_masks(const char *path, i64 n, bool write) {
    const int fd = open(path, write ? O_RDWR | O_CREAT : O_RDONLY, 0644);
    if (fd < 0 || (write && ftruncate(fd, n * 8))) die(std::string("cannot open ") + path);
    struct stat st;
    if (fstat(fd, &st) || st.st_size != n * 8) die(std::string("wrong size of ") + path);
    void *m = mmap(nullptr, n * 8, write ? PROT_READ | PROT_WRITE : PROT_READ, MAP_SHARED, fd, 0);
    if (m == MAP_FAILED) die(std::string("cannot map ") + path);
    close(fd);
    return (u64 *)m;
}
