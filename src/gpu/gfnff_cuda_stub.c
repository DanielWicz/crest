/* This file is part of crest.
 * SPDX-Identifier: LGPL-3.0-or-later
 *
 * Stand-in for the GFN-FF CUDA engine, used if crest is configured without it.
 * It reports "no GPU", so that all callers use the CPU code. The engine itself is
 * not part of this repository (see src/gpu/README.md).
 */
#include <stdio.h>
int gffcu_available(void) { return 0; }
void gffcu_message(char *buf, int len) { snprintf(buf, len, "built without the CUDA kernels"); }
int gffcu_register(const void *in) { (void)in; return 0; }
int gffcu_engrad(int id, int nconf, const double *xyz, double *e, double *g, double *q, int *stat) {
  (void)id; (void)nconf; (void)xyz; (void)e; (void)g; (void)q; (void)stat; return 1; }
int gffcu_engrad1(int id, const double *xyz, double *e, double *g, double *q) {
  (void)id; (void)xyz; (void)e; (void)g; (void)q; return 1; }
void gffcu_client(int id, int delta) { (void)id; (void)delta; }
int gffcu_optimize(int id, int nconf, double *xyz, double *e, double *gnorm, int *iter, int *state,
                   double ethr, double gthr, double maxdispl, int maxcycle,
                   int nrest, const int *restat, const double *restr0, const double *restk) {
  (void)id; (void)nconf; (void)xyz; (void)e; (void)gnorm; (void)iter; (void)state;
  (void)ethr; (void)gthr; (void)maxdispl; (void)maxcycle; (void)nrest; (void)restat; (void)restr0; (void)restk; return 1; }
