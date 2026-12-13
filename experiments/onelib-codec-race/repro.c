// Reproducer of ONEcode PR #7 body: N threads write STRING lists to one ONE file while the shared list codec trains.
// Same code as the PR body; NTHREADS and NLINES can be changed with -D (defaults 8 and 50000, as in the PR).
#include <stdio.h>
#include <stdlib.h>
#include <pthread.h>
#include "ONElib.h"

#ifndef NTHREADS
#define NTHREADS 8
#endif
#ifndef NLINES
#define NLINES   50000
#endif

static OneFile *VF;

static void *writer (void *arg)
{ int   i = (int) (long) arg;
  char  buf[64];
  unsigned x = 12345u + i;
  for (int n = 0; n < NLINES; n++)
    { int len = 20 + n % 40;
      for (int k = 0; k < len; k++)
        { x = x * 1103515245u + 12345u; buf[k] = "ACGTNacgtn"[(x >> 16) % 10]; }
      oneWriteLine (VF + i, 'L', len, buf);
    }
  return NULL;
}

int main (int argc, char **argv)
{ OneSchema *schema = oneSchemaCreateFromText ("P 3 tst\nD L 1 6 STRING\n");
  pthread_t  tid[NTHREADS];
  if (argc != 2) { fprintf (stderr, "usage: repro out.1tst\n"); return 2; }
  VF = oneFileOpenWriteNew (argv[1], schema, "tst", true, NTHREADS);
  if (VF == NULL) { fprintf (stderr, "cannot open %s\n", argv[1]); return 1; }
  for (long i = 0; i < NTHREADS; i++)
    pthread_create (tid + i, NULL, writer, (void *) i);
  for (int i = 0; i < NTHREADS; i++)
    pthread_join (tid[i], NULL);
  oneFileClose (VF);
  oneSchemaDestroy (schema);
  return 0;
}
