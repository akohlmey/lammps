// one benchmark variant: compiled with -DVNAME=<name> and either
// -DOLD_API (develop kissfft.h) or the new kissfft.h with its options.

#ifdef FFT_SINGLE
using kiss_fft_scalar = float;
#else
using kiss_fft_scalar = double;
#endif
typedef struct {
  kiss_fft_scalar re;
  kiss_fft_scalar im;
} FFT_DATA;
struct kiss_fft_state;
typedef struct kiss_fft_state *kiss_fft_cfg;

#include KISS_HEADER

#define CAT2(a, b) a##b
#define CAT(a, b) CAT2(a, b)

extern "C" void *CAT(VNAME, _plan)(int n, int inverse)
{
  return (void *) kiss_fft_alloc(n, inverse, nullptr, nullptr);
}

extern "C" void CAT(VNAME, _exec)(void *plan, void *data, int total)
{
  auto cfg = (kiss_fft_cfg) plan;
  auto d = (FFT_DATA *) data;
#ifdef OLD_API
  const int n = cfg->nfft;
  for (int offset = 0; offset < total; offset += n) kiss_fft(cfg, &d[offset], &d[offset]);
#else
  kiss_fft_many(cfg, d, total);
#endif
}

extern "C" void CAT(VNAME, _free)(void *plan)
{
  free(plan);
}
