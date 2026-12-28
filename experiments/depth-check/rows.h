// Rows of impg depth: the rows file gives the range of every sample, the BED files of a --stats run with the same options give the anchor of each row.
#pragma once
#include "common.h"
struct Cell { int seq; i64 s, e; };
struct Row { int seq; i64 s, e, bases; u64 set; std::vector<Cell> cells; };   // cells hold the anchor too, bases is the sum of their lengths

inline std::vector<Row> read_rows(const std::string &prefix, const Seqs &S) {
    std::vector<std::ifstream> bed(S.samples.size() + 1);
    std::ifstream f(prefix + ".depth.tsv");
    std::string line, id, x, n;
    std::vector<Row> rows;
    if (!std::getline(f, line)) die("cannot read the rows of " + prefix);
    std::istringstream head(line);
    head >> id >> x >> x;
    for (auto &s : S.samples) if (!(head >> x) || x != s) die("samples of the rows and of the FASTA index differ: " + x);
    while (std::getline(f, line)) {
        std::istringstream l(line);
        i64 length; size_t depth;
        l >> id >> length >> depth;
        if (!bed.at(depth).is_open()) bed[depth].open(prefix + ".depth" + std::to_string(depth) + ".bed");
        Row r; r.set = 0; r.bases = 0;
        if (!(bed[depth] >> n >> r.s >> r.e) || r.e - r.s != length) die("row " + id + " differs from its BED line");
        r.seq = S.at(n);
        bool anchor = false;
        for (size_t k = 0; k < S.samples.size(); k++) {
            l >> x;
            if (x == "NA") continue;
            const size_t c = x.rfind(':'), d = x.rfind('-');
            Cell cell{S.at(x.substr(0, c)), std::stoll(x.substr(c + 1, d - c - 1)), std::stoll(x.substr(d + 1))};
            if ((size_t)S.sample[cell.seq] != k) die("wrong sample in row " + id);
            anchor |= cell.seq == r.seq && cell.s == r.s && cell.e == r.e;
            r.set |= 1ULL << k; r.bases += cell.e - cell.s; r.cells.push_back(cell);
        }
        if (!anchor || (size_t)__builtin_popcountll(r.set) != depth) die("row " + id + ": the anchor or the depth does not match");
        rows.push_back(r);
    }
    for (size_t d = 1; d < bed.size(); d++) if (bed[d].is_open() && bed[d] >> n) die("more BED lines than rows");
    return rows;
}
