/* Print the closed syncmers that impg's syng index uses, with the vendored syng seqhash.c.
 * Usage: syncmers SMER_LEN SYNCMER_LEN SEED < in.fa > out.tsv
 * Same call as impg (src/syng_parallel.rs): seqhashCreate(s, L - s + 1, seed) on 0-3 coded bases,
 * syncmers whose window holds a non-ACGT base are skipped.
 * Output: sequence name, 0-based start, orientation (+ if the forward string is canonical), 64-bit hash of the canonical string. */
#include "seqhash.h"
#include <string.h>

static U64 mix(U64 x) { x += 0x9e3779b97f4a7c15ULL; x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL; x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL; return x ^ (x >> 31); }

static void emit(Seqhash *sh, const char *name, char *raw, char *code, long n, int L, long *nOut, long *nSkip)
{
  long i, lastBad = -1; long *bad = malloc((n + 1) * sizeof(long)); /* bad[i] = last non-ACGT index <= i, or -1 */
  for (i = 0; i < n; ++i) {
    char c = raw[i]; int v = -1;
    if (c == 'A' || c == 'a') v = 0; else if (c == 'C' || c == 'c') v = 1; else if (c == 'G' || c == 'g') v = 2; else if (c == 'T' || c == 't') v = 3;
    if (v < 0) { v = 0; lastBad = i; }
    code[i] = v; bad[i] = lastBad;
  }
  if (n < L) { free(bad); return; }
  SeqhashIterator *si = syncmerIterator(sh, code, (int)n);
  int pos;
  while (syncmerNext(si, 0, &pos, 0)) {
    if (pos < 0 || pos + L > n) die("syncmer position %d out of range for %s length %ld", pos, name, n);
    if (bad[pos + L - 1] >= pos) { ++*nSkip; continue; }
    int fwd = 1, j;
    for (j = 0; j < L; ++j) { int a = code[pos + j], b = 3 - code[pos + L - 1 - j]; if (a != b) { fwd = a < b; break; } }
    U64 h = 0x1234567ULL;
    for (j = 0; j < L; ++j) { int b = fwd ? code[pos + j] : 3 - code[pos + L - 1 - j]; h = mix(h ^ (U64)b) + j; }
    printf("%s\t%d\t%c\t%016llx\n", name, pos, fwd ? '+' : '-', (unsigned long long)h);
    ++*nOut;
  }
  seqhashIteratorDestroy(si); free(bad);
}

int main(int argc, char **argv)
{
  if (argc != 4) die("usage: syncmers SMER_LEN SYNCMER_LEN SEED < in.fa");
  int s = atoi(argv[1]), L = atoi(argv[2]), seed = atoi(argv[3]);
  if (s < 1 || L <= s || L % 2 == 0) die("need 1 <= s < L and L odd, got s %d L %d", s, L);
  Seqhash *sh = seqhashCreate(s, L - s + 1, seed);
  size_t cap = 1 << 20; long n = 0; char *raw = malloc(cap), *code = 0, name[4096] = "", line[1 << 16];
  long nSeq = 0, nOut = 0, nSkip = 0;
  while (1) {
    char *r = fgets(line, sizeof line, stdin);
    if (!r || line[0] == '>') {
      if (name[0]) { code = realloc(code, n + 1); emit(sh, name, raw, code, n, L, &nOut, &nSkip); ++nSeq; }
      if (!r) break;
      sscanf(line + 1, "%4095s", name); n = 0; continue;
    }
    size_t m = strcspn(line, "\r\n");
    if (n + m + 1 > cap) { while (n + m + 1 > cap) cap *= 2; raw = realloc(raw, cap); }
    memcpy(raw + n, line, m); n += m;
  }
  fprintf(stderr, "syncmers s=%d L=%d seed=%d: %ld sequences, %ld syncmers written, %ld skipped for non-ACGT\n", s, L, seed, nSeq, nOut, nSkip);
  return 0;
}
