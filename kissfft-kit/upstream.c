/* wrapper around the unmodified upstream kiss_fft.c, included here with its
   global functions renamed so that several variants can be linked together.
   compile with -I<upstream dir>; with -fopenmp the upstream OpenMP code in
   kf_work() is active */

#define CAT2(a, b) a##b
#define CAT(a, b) CAT2(a, b)
#define kiss_fft_alloc CAT(VNAME, _ka)
#define kiss_fft CAT(VNAME, _k)
#define kiss_fft_stride CAT(VNAME, _ks)
#define kiss_fft_cleanup CAT(VNAME, _kc)
#define kiss_fft_next_fast_size CAT(VNAME, _kn)

#include "kiss_fft.c"

void *CAT(VNAME, _plan)(int n, int inverse)
{
  return (void *) kiss_fft_alloc(n, inverse, NULL, NULL);
}

void CAT(VNAME, _exec)(void *plan, void *data, int total)
{
  kiss_fft_cfg cfg = (kiss_fft_cfg) plan;
  kiss_fft_cpx *d = (kiss_fft_cpx *) data;
  int n = cfg->nfft;
  for (int offset = 0; offset < total; offset += n) kiss_fft(cfg, &d[offset], &d[offset]);
}

void CAT(VNAME, _free)(void *plan)
{
  kiss_fft_free(plan);
}
