// driver for KISS FFT variants: correctness check against FFTW3 and timing
// usage: kissbench check
//        kissbench bench <nffts-rule> <mintime> <reps> n1 n2 ...
//   nffts-rule: "sq" = n*n 1d FFTs per call (one 3d FFT stage on 1 MPI rank),
//               "sqN" = n*n/N 1d FFTs (one stage on N MPI ranks), or a number

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <vector>

#ifndef NO_FFTW
#include <fftw3.h>
#endif
#ifdef _OPENMP
#include <omp.h>
#endif

#ifdef FFT_SINGLE
using real = float;
#define FFTW(x) fftwf_##x
#else
using real = double;
#define FFTW(x) fftw_##x
#endif
#include <complex>

struct Variant {
  const char *name;
  void *(*plan)(int, int);
  void (*exec)(void *, void *, int);
  void (*free)(void *);
};

#include "registry.h"    // defines: static Variant variants[]; static int nvariants;

static double now()
{
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch())
      .count();
}

static void fill(std::vector<real> &v, unsigned seed)
{
  std::mt19937 gen(seed);
  std::uniform_real_distribution<double> dist(-1.0, 1.0);
  for (auto &x : v) x = dist(gen);
}

// reference for nffts contiguous transforms of length n: FFTW3 or a direct DFT
static void reference(int n, int nffts, int sign, const std::vector<real> &in, std::vector<real> &out)
{
  out = in;
#ifndef NO_FFTW
  auto *d = (FFTW(complex) *) out.data();
  FFTW(plan) p = FFTW(plan_many_dft)(1, &n, nffts, d, &n, 1, n, d, &n, 1, n, sign, FFTW_ESTIMATE);
  FFTW(execute)(p);
  FFTW(destroy_plan)(p);
#else
  const double twopi = 2.0 * std::acos(-1.0);
  for (int f = 0; f < nffts; ++f) {
    const real *x = in.data() + 2L * f * n;
    real *y = out.data() + 2L * f * n;
    for (int k = 0; k < n; ++k) {
      std::complex<double> sum(0.0, 0.0);
      for (int j = 0; j < n; ++j)
        sum += std::complex<double>(x[2 * j], x[2 * j + 1]) *
            std::polar(1.0, sign * twopi * (double) (((long) j * k) % n) / n);
      y[2 * k] = sum.real();
      y[2 * k + 1] = sum.imag();
    }
  }
#endif
}

static int check()
{
  // sizes: powers of 2, 2/3/5-smooth sizes, and sizes with radix > 5
  const int sizes[] = {1,  2,  3,  4,  5,  6,  7,  8,  10, 12, 14, 15, 16, 20,  25,  27,  32,  45,
                       48, 49, 60, 64, 77, 81, 96, 98, 100, 120, 121, 125, 128, 143, 169, 180, 243,
                       256, 300, 360, 512};
  int nfail = 0;
  double worst = 0.0;
  for (int n : sizes) {
    for (int nffts : {1, 3, 13, 64}) {
      const int total = n * nffts;
      std::vector<real> in(2 * total), ref, work;
      fill(in, 1234 + n + nffts);
      for (int sign : {-1, 1}) {
        reference(n, nffts, sign, in, ref);
        double refmax = 0.0;
        for (auto x : ref) refmax = std::max(refmax, (double) std::fabs(x));
        for (int v = 0; v < nvariants; ++v) {
          work = in;
          void *p = variants[v].plan(n, sign > 0 ? 1 : 0);
          variants[v].exec(p, work.data(), total);
          variants[v].free(p);
          double err = 0.0;
          for (int i = 0; i < 2 * total; ++i)
            err = std::max(err, (double) std::fabs(work[i] - ref[i]));
          err /= refmax;
          worst = std::max(worst, err);
#ifdef FFT_SINGLE
          const double tol = 1.0e-5;
#else
          const double tol = 1.0e-13;
#endif
          if (!(err < tol)) {
            printf("FAIL %-16s n=%4d nffts=%3d sign=%+d rel.err=%g\n", variants[v].name, n,
                   nffts, sign, err);
            ++nfail;
          }
        }
      }
    }
  }
  printf("check: %d variants, %d failures, worst relative error %g\n", nvariants, nfail, worst);
  return nfail ? 1 : 0;
}

static int bench(const char *rule, double mintime, int reps, const std::vector<int> &sizes)
{
  int nthreads = 1;
#ifdef _OPENMP
  nthreads = omp_get_max_threads();
#endif
  printf("# threads=%d rule=%s mintime=%g reps=%d precision=%s\n", nthreads, rule, mintime, reps,
         sizeof(real) == 8 ? "double" : "single");
  printf("# time per 1d FFT (forward or backward) in ns, median over reps; speedup vs. first variant\n");
  printf("%5s %6s", "n", "nffts");
  for (int v = 0; v < nvariants; ++v) printf(" %14s", variants[v].name);
  printf("\n");

  for (int n : sizes) {
    int nffts;
    if (strcmp(rule, "sq") == 0)
      nffts = n * n;
    else if (strncmp(rule, "sq", 2) == 0)
      nffts = std::max(1, n * n / atoi(rule + 2));
    else
      nffts = atoi(rule);
    const int total = n * nffts;
    std::vector<real> master(2 * total), work(2 * total);
    fill(master, 42 + n);

    // reinitialize before the magnitude can overflow: each forward+backward pair scales by n
    int pairs_per_init = std::max(1, (int) (40.0 / std::log2((double) std::max(n, 2))));

    std::vector<void *> fwd(nvariants), bwd(nvariants);
    for (int v = 0; v < nvariants; ++v) {
      fwd[v] = variants[v].plan(n, 0);
      bwd[v] = variants[v].plan(n, 1);
    }
    std::vector<std::vector<double>> times(nvariants);

    for (int r = 0; r < reps; ++r) {
      for (int v = 0; v < nvariants; ++v) {
        // warm up
        work = master;
        variants[v].exec(fwd[v], work.data(), total);
        variants[v].exec(bwd[v], work.data(), total);
        double elapsed = 0.0;
        long count = 0;
        while (elapsed < mintime) {
          work = master;
          double t0 = now();
          for (int k = 0; k < pairs_per_init; ++k) {
            variants[v].exec(fwd[v], work.data(), total);
            variants[v].exec(bwd[v], work.data(), total);
          }
          elapsed += now() - t0;
          count += 2L * pairs_per_init * nffts;
        }
        times[v].push_back(1.0e9 * elapsed / count);
      }
    }
    printf("%5d %6d", n, nffts);
    double base = 0.0;
    for (int v = 0; v < nvariants; ++v) {
      std::sort(times[v].begin(), times[v].end());
      double med = times[v][reps / 2];
      if (v == 0) base = med;
      printf(" %8.1f(%4.2f)", med, base / med);
    }
    printf("\n");
    fflush(stdout);
    for (int v = 0; v < nvariants; ++v) {
      variants[v].free(fwd[v]);
      variants[v].free(bwd[v]);
    }
  }
  return 0;
}

int main(int argc, char **argv)
{
#if defined(_OPENMP) && !defined(NO_FFTW)
  FFTW(init_threads)();
  FFTW(plan_with_nthreads)(omp_get_max_threads());
#endif
  if (argc > 1 && strcmp(argv[1], "check") == 0) return check();
  if (argc > 5 && strcmp(argv[1], "bench") == 0) {
    std::vector<int> sizes;
    for (int i = 5; i < argc; ++i) sizes.push_back(atoi(argv[i]));
    return bench(argv[2], atof(argv[3]), atoi(argv[4]), sizes);
  }
  fprintf(stderr, "usage: %s check | bench <rule> <mintime> <reps> n1 n2 ...\n", argv[0]);
  return 2;
}
