/* This file is part of crest.
 * SPDX-Identifier: LGPL-3.0-or-later
 *
 * A pool of plain threads for work that mostly waits for the GPU. Many more of them
 * than CPU cores are useful, because simultaneous requests form one GPU batch. OpenMP
 * threads are not suited: their stacks (OMP_STACKSIZE, often several GB) would exceed
 * the memory limit of the machine, and they spin while they wait.
 *
 * Only ncpu threads of the pool compute at the same time: a thread gives its place
 * away while it waits for the GPU (crest_pool_wait_begin, crest_pool_wait_end). */
#include <pthread.h>
#include <stddef.h>
#include <stdlib.h>

typedef struct { void (*fn)(int); int id; } Job;
static pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t place = PTHREAD_COND_INITIALIZER;
static int nfree;                                              /* places on the CPU */
static __thread int member;                                    /* 1 in threads of the pool */

static void enter(void) { pthread_mutex_lock(&lock); while (nfree < 1) pthread_cond_wait(&place, &lock); nfree--; pthread_mutex_unlock(&lock); }
static void leave(void) { pthread_mutex_lock(&lock); nfree++; pthread_cond_signal(&place); pthread_mutex_unlock(&lock); }
void crest_pool_wait_begin(void) { if (member) leave(); }
void crest_pool_wait_end(void) { if (member) enter(); }

static void *start(void *p) { Job *j = p; member = 1; enter(); j->fn(j->id); leave(); return 0; }

/* run fn(1) ... fn(n); returns the number of threads that could be started */
int crest_pool_run(int n, int ncpu, size_t stack, void (*fn)(int)) {
  pthread_t *t = malloc((size_t)n*sizeof *t); Job *j = malloc((size_t)n*sizeof *j); pthread_attr_t a; int m = 0;
  if (t && j && !pthread_attr_init(&a)) {
    nfree = ncpu > 0 ? ncpu : 1; pthread_attr_setstacksize(&a, stack);
    for (; m < n; m++) { j[m].fn = fn; j[m].id = m+1; if (pthread_create(&t[m], &a, start, &j[m])) break; }
    for (int i = 0; i < m; i++) pthread_join(t[i], 0);
    pthread_attr_destroy(&a);
  }
  free(t); free(j); return m;
}
