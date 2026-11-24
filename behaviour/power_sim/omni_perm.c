/* Omnibus permutation kernel for the power simulation */
#include <R.h>
#include <Rmath.h>
#include <stdlib.h>

static void stats(int n, int m, int g, const int *grp, const int *x, const int *ng,
                  const int *colsum, double *s_sum, double *s_max)
{
  double sum = 0.0, mx = 0.0;
  int *cnt = (int *) R_alloc(g, sizeof(int));
  for (int j = 0; j < m; j++) {
    const int *xj = x + (size_t) j * n;
    for (int a = 0; a < g; a++) cnt[a] = 0;
    for (int i = 0; i < n; i++) cnt[grp[i]] += xj[i];
    double p = (double) colsum[j] / n, chi = 0.0;
    if (p > 0.0 && p < 1.0) {
      for (int a = 0; a < g; a++) {
        double e1 = ng[a] * p, e0 = ng[a] * (1.0 - p);
        double d1 = cnt[a] - e1, d0 = (ng[a] - cnt[a]) - e0;
        chi += d1 * d1 / e1 + d0 * d0 / e0;
      }
    }
    sum += chi; if (chi > mx) mx = chi;
  }
  *s_sum = sum; *s_max = mx;
}

void omni_perm(int *n_, int *m_, int *g_, int *grp, int *x, int *B_, double *out)
{
  int n = *n_, m = *m_, g = *g_, B = *B_;
  int *ng = (int *) R_alloc(g, sizeof(int)); for (int a = 0; a < g; a++) ng[a] = 0;
  for (int i = 0; i < n; i++) ng[grp[i]]++;
  int *colsum = (int *) R_alloc(m, sizeof(int));
  for (int j = 0; j < m; j++) { int s = 0; for (int i = 0; i < n; i++) s += x[(size_t) j * n + i]; colsum[j] = s; }
  double os, om; stats(n, m, g, grp, x, ng, colsum, &os, &om);
  int *perm = (int *) R_alloc(n, sizeof(int)); for (int i = 0; i < n; i++) perm[i] = grp[i];
  int ge_sum = 0, ge_max = 0; double ms = 0.0, mm = 0.0;
  GetRNGstate();
  for (int b = 0; b < B; b++) {
    for (int i = n - 1; i > 0; i--) {                 
      int k = (int) (unif_rand() * (i + 1)); int t = perm[i]; perm[i] = perm[k]; perm[k] = t; }
    double s, mx; stats(n, m, g, perm, x, ng, colsum, &s, &mx);
    if (s >= os) ge_sum++; if (mx >= om) ge_max++; ms += s; mm += mx;
  }
  PutRNGstate();
  out[0] = os; out[1] = om;
  out[2] = (ge_sum + 1.0) / (B + 1.0); out[3] = (ge_max + 1.0) / (B + 1.0);
  out[4] = ms / B; out[5] = mm / B;
}
