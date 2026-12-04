# KISS FFT benchmarks on remote machines (instructions)

Purpose: confirm on server CPUs what the local pilot (Ryzen 7 7840HS laptop) showed for
the updated KISS FFT in LAMMPS: the new scalar code, OpenMP threads across the 1d FFTs
(FFT_KISS_THREADS), and SIMD across 1d FFTs (FFT_KISS_SIMD: 2 lanes SSE2, 4 lanes AVX2,
8 lanes AVX-512).  Machines (2026-12-04): rstudio (2x Xeon Gold 6248, AVX-512),
ws01 (Threadripper PRO 7985WX, AVX-512), gpu (2x Xeon E5-2620 v4, AVX2; CPUs only).
The machine must otherwise be idle while timing.

The kit is the folder `kissfft-kit/` on the temporary branch `kissfft-bench-tmp` of
https://github.com/akohlmey/lammps (one commit on top of develop 298d74992c; the same
files as `~/compile/lammps/plans/kissfft-update/kit/` on Axel's desktop).  It contains the
microbenchmark harness (part 1), the scripts for part 2, and in `e2e/` the patch with the
uncommitted change against develop 298d74992c.  Nothing in it pushes, installs, or
changes the LAMMPS checkout except two detached worktrees that part 2 adds (and removes
in the cleanup).

Requirements: g++ (GCC 12 or later preferred), lscpu, taskset; FFTW3 development files
(fftw3.h, libfftw3_omp) are optional.  Part 2 also needs CMake >= 3.20, MPI, and a LAMMPS
git checkout (R below).  Do not switch branches in R or build in it.

## Settings per machine

    machine  R (git checkout)                              W (new work folder)
    rstudio  ~/compile/lammps                              ~/kissfft-bench
    gpu      ~/compile/lammps                              ~/kissfft-bench
    ws01     /home/akohlmey/compile/lammps-analyze/lammps  /home/akohlmey/compile/lammps-analyze/kissfft-bench

MPI for part 2 (MPIRUN and BIND are environment variables of run-e2e.sh; @NT@ is replaced
by the number of OpenMP threads per rank):

- rstudio: MPICH from the modules, in every shell that builds or runs part 2:
  `source /etc/profile.d/modules.sh; module load mpi/mpich-x86_64`, then
  `MPIRUN=mpirun BIND="-bind-to core:@NT@"`
- gpu: system Open MPI 5: `MPIRUN=mpirun BIND="--map-by slot:PE=@NT@ --bind-to core"`.
  Check first: `mpirun -np 2 --map-by slot:PE=4 --bind-to core --report-bindings true`
- ws01: MPICH 4.2.2, whose binding aborts LAMMPS; each rank pins itself instead:
  `MPIRUN=mpirun BIND="-bind-to none W/kissfft-kit/e2e/pin-rank.sh"`.  Check first:
  `OMP_NUM_THREADS=4 mpirun -np 2 -bind-to none W/kissfft-kit/e2e/pin-rank.sh bash -c 'echo $PMI_RANK $(taskset -cp $$)'`
  (expected: rank 0 on CPUs 0-3, rank 1 on CPUs 4-7)

Time windows: ws01 switches its tuned profile at 08:00 from bench-night (boost off) to
quiet-day (boost on): no part may run across a switch; note `tuned-adm active` at the start
and end of each part.  gpu: finish before 23:30 (nightly gpu.sh at 00:05) and take no
timings during the Sunday ZFS scrub (from 10:00 for about 12 hours).  rstudio: nightly
jobs at 23:03 and 01:18.

## Step 0: get the kit (a few seconds)

    mkdir -p W
    git -C R fetch https://github.com/akohlmey/lammps.git kissfft-bench-tmp
    git -C R rev-parse FETCH_HEAD          # must print the commit given in the message
    git -C R archive FETCH_HEAD kissfft-kit | tar -x -C W

The fetch only adds objects and FETCH_HEAD; it also brings develop 298d74992c.

## Part 1: microbenchmark kit (about 25 minutes, all timing)

    cd W/kissfft-kit && ./run-kit.sh

Expected output: first the machine summary, then six lines like
`check A with 1 threads: check: 7 variants, 0 failures, worst relative error 8.5e-16`.
Any line with failures other than 0 means a bug: stop and report it.  Then the
benchmark tables follow: one row per FFT length n, columns are the variants, each
"ns per 1d FFT (speedup vs. the first column)".  The first column `old` is the code in
develop.  Variants: `new` = updated scalar code, `newthr` = with threads,
`s16`/`s32`/`s64` = SIMD with 16/32/64-byte vectors, `...thr` = SIMD with threads,
`upomp` = upstream KISS FFT with its own OpenMP code, `fftw` = FFTW3 (as LAMMPS uses it).
Set A = default compiler flags (-O2), B = -march=native, C = single precision.  Threads
are placed one per physical core, filling one NUMA node after the other.

Results: `W/kissfft-kit/results-<hostname>/` (machine.txt, check.txt, bench-*.txt).

## Part 2: LAMMPS end-to-end runs (about 10 minutes build, 30-90 minutes runs)

Do not build while part 1 is timing (on ws01 the build can run before 08:00, before
part 1).

    W/kissfft-kit/e2e/build-lammps.sh R W/work

Expected: four lines ending in `FFT library = KISS` (b-dev, b-dev-opt) and
`FFT library = KISS with threads and SIMD` (b-new-st, b-new-st-opt).  Then, with MPIRUN
and BIND as above:

    MPIRUN=... BIND="..." W/kissfft-kit/e2e/run-e2e.sh W/work 3

Output columns: build, layout (MPI ranks x OpenMP threads), input (rhodo with PPPM
accuracy 1e-4 or 1e-6), repetition, loop time, Kspace time, 3d FFT time from
`kspace_modify fftbench yes`, and the 1d FFT rate in Gflop/s.  The builds alternate
within each repetition.  Results: `W/work/e2e-runs/results-<hostname>.txt`.

## Part 3: large system, MPI x OpenMP layouts, single precision, KOKKOS (after part 2)

Rhodopsin replicated 2x2x2 (256000 atoms), PPPM accuracy 1e-5, `kspace_modify fftbench
yes`, on half and on all physical cores, with every layout of MPI ranks x OpenMP threads
(1, 2, 4, 8, 16 threads per rank where they divide the number of cores).  Ten builds of
the PR branch update-kissfft (commit 837f26671b, which includes the KOKKOS KISS FFT
fix), all with the gcc-opt preset: KISS FFT plain, SIMD, threads, SIMD + threads, each
in double (d-...) and single (s-...) precision, and KOKKOS with the OpenMP back end and
KISS FFT in double and single precision (d-kk, s-kk).  The kit must be the updated one
(commit given in the message; it has the folder `kissfft-kit/large/`).

    git -C R fetch https://github.com/akohlmey/lammps.git update-kissfft
    git -C R rev-parse FETCH_HEAD          # must print 837f26671bfa5704b328bc6533afe99e0d557b50
    W/kissfft-kit/large/build-large.sh R W/work

Expected: ten lines like `d-st: FFT precision = double;FFT library = KISS with threads
and SIMD` and `s-kk: FFT precision = single;FFT library = KISS;KOKKOS FFT library = KISS`.
Then, with MPIRUN and BIND as for part 2 (they give every rank its own cores, so the
script also binds the OpenMP threads; with a launcher that does not, set THREADBIND=none):

    MPIRUN=... BIND="..." W/kissfft-kit/large/run-large.sh W/work 3

Output columns: build, cores, layout, repetition, loop time, Pair, Kspace, Comm (average
over ranks), 3d FFT time (with communication), 3d and 1d FFT rate in Gflop/s.
Results: `W/work/large-runs/results-<hostname>.txt`.  Cleanup adds
`git -C R worktree remove --force W/work/src-large`.

## Part 4: threaded packing/unpacking between the 1d FFTs (after part 3)

PR commit 8990e1e133 adds OpenMP threads to the packing and unpacking of the data
between the 1d FFTs (remap.cpp), which ran on one thread per MPI rank.  Part 4 builds
d-stp and s-stp (= d-st and s-st of that commit) and runs them next to the part 3
builds d-plain, d-st, s-plain, s-st, d-kk, now also with one rank per node or socket
using all cores as threads.  The kit must be the updated one (commit given in the
message; build-large.sh then knows BASE, SRC and the -stp builds, run-large.sh RUNDIR).

    git -C R fetch https://github.com/akohlmey/lammps.git update-kissfft
    git -C R rev-parse FETCH_HEAD          # must print 8990e1e13377b224b14a8a33a3f94dd9efda8ffe
    BASE=8990e1e13377b224b14a8a33a3f94dd9efda8ffe SRC=src-pack BUILDS="d-stp s-stp" \
      W/kissfft-kit/large/build-large.sh R W/work

Expected: `d-stp: FFT precision = double;FFT library = KISS with threads and SIMD` and
the same with single for s-stp.  Then, with MPIRUN and BIND as for part 3:

    RUNDIR=pack-runs BUILDS="d-plain d-st d-stp s-plain s-st s-stp d-kk" \
      TLIST="1 2 4 8 16 20 32 40 64" MPIRUN=... BIND="..." \
      W/kissfft-kit/large/run-large.sh W/work 3

Results: `W/work/pack-runs/results-<hostname>.txt`.  Cleanup adds
`git -C R worktree remove --force W/work/src-pack`.

## Return the results

Send the text of all result files to the session "lammps-claude" (SendMessage), split
into several messages if needed:

    tail -n +1 W/kissfft-kit/results-$(hostname -s)/*.txt W/work/e2e-runs/results-$(hostname -s).txt

plus the four "FFT library" lines of part 2 and any notes (load, clock profile, errors).

## Cleanup (only after lammps-claude confirmed the results)

    git -C R worktree remove --force W/work/src-dev
    git -C R worktree remove --force W/work/src-new
    git -C R worktree remove --force W/work/src-large
    git -C R worktree remove --force W/work/src-pack
    rm -rf W
