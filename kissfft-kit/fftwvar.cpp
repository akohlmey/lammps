// FFTW3 reference variant with the same plan settings as LAMMPS (FFTW_ESTIMATE, in place)
#include <fftw3.h>
#ifdef FFT_SINGLE
#define FFTW(x) fftwf_##x
#else
#define FFTW(x) fftw_##x
#endif
struct fplan {
  int n;
  int sign;
  int total;
  void *data;
  FFTW(plan) p;
};
extern "C" void *fftw_plan_(int n, int inverse)
{
  auto *p = new fplan;
  p->n = n;
  p->sign = inverse ? FFTW_BACKWARD : FFTW_FORWARD;
  p->total = 0;
  p->data = nullptr;
  p->p = nullptr;
  return p;
}
extern "C" void fftw_exec_(void *plan, void *data, int total)
{
  auto *p = (fplan *) plan;
  // like LAMMPS, the plan is made once for a given layout; re-plan only if it changes
  if (!p->p || (total != p->total) || (data != p->data)) {
    if (p->p) FFTW(destroy_plan)(p->p);
    int n = p->n;
    auto *d = (FFTW(complex) *) data;
    p->p = FFTW(plan_many_dft)(1, &n, total / n, d, &n, 1, n, d, &n, 1, n, p->sign, FFTW_ESTIMATE);
    p->total = total;
    p->data = data;
  }
  FFTW(execute_dft)(p->p, (FFTW(complex) *) data, (FFTW(complex) *) data);
}
extern "C" void fftw_free_(void *plan)
{
  auto *p = (fplan *) plan;
  if (p->p) FFTW(destroy_plan)(p->p);
  delete p;
}
