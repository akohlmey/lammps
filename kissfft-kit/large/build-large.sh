#!/bin/bash
# build-large.sh <lammps-git-checkout> <work-folder>
# creates a detached worktree of the update-kissfft commit below (fetch it first with
#   git -C <checkout> fetch https://github.com/akohlmey/lammps.git update-kissfft)
# and builds LAMMPS in <work-folder>, all with the gcc-opt.cmake preset
# (-O3 -march=x86-64-v3, i.e. AVX2) and the basic preset plus OPENMP:
#   d-plain d-simd d-thr d-st  KISS FFT in double precision: without options,
#                              FFT_KISS_SIMD, FFT_KISS_THREADS, both
#   s-plain s-simd s-thr s-st  the same with single precision FFTs (FFT_SINGLE)
#   d-kk s-kk                  KOKKOS with the OpenMP back end and KISS FFT,
#                              double and single precision FFTs
#   d-stp s-stp                like d-st and s-st (meant for a newer commit, e.g.
#                              with threaded packing of the data between the 1d FFTs)
#   d-stx s-stx                like d-st and s-st (meant for the TEST-ONLY remap
#                              variant of the kit commit, see remap/run-remap.sh)
# BUILDS="..." selects a subset; BASE=<commit> and SRC=<folder name> build another
# commit in another worktree (default: the commit below in src-large).
set -e
repo=$(cd "$1" && pwd)
mkdir -p "$2"
work=$(cd "$2" && pwd)
base=${BASE:-837f26671bfa5704b328bc6533afe99e0d557b50}
builds=${BUILDS:-"d-plain d-simd d-thr d-st s-plain s-simd s-thr s-st d-kk s-kk"}
ncores=$(lscpu -p=core,socket | grep -v '^#' | sort -u | wc -l)

git -C "$repo" cat-file -e "$base^{commit}" || { echo "commit $base missing: fetch update-kissfft first"; exit 1; }
src=$work/${SRC:-src-large}
[ -d "$src" ] || git -C "$repo" worktree add --detach "$src" $base

common="-C $src/cmake/presets/basic.cmake -C $src/cmake/presets/gcc-opt.cmake -D PKG_GRAPHICS=off -D FFT=KISS -D BUILD_MPI=on -D BUILD_SHARED_LIBS=on -D DOWNLOAD_POTENTIALS=off"
for b in $builds; do
  case $b in
    s-*) opts="-D FFT_SINGLE=on" ;;
    *) opts="-D FFT_SINGLE=off" ;;
  esac
  case $b in
    *-plain) opts="$opts -D PKG_OPENMP=on" ;;
    *-simd) opts="$opts -D PKG_OPENMP=on -D FFT_KISS_SIMD=on" ;;
    *-thr) opts="$opts -D PKG_OPENMP=on -D FFT_KISS_THREADS=on" ;;
    *-st | *-stp | *-stx) opts="$opts -D PKG_OPENMP=on -D FFT_KISS_SIMD=on -D FFT_KISS_THREADS=on" ;;
    *-kk) opts="$opts -C $src/cmake/presets/kokkos-openmp.cmake -D FFT_KOKKOS=KISS" ;;
    *) echo "unknown build $b"; exit 1 ;;
  esac
  cmake -S "$src/cmake" -B "$work/$b" $common $opts > "$work/$b.cmake.log" 2>&1
  cmake --build "$work/$b" -j "$ncores" > "$work/$b.build.log" 2>&1
  echo "$b: $("$work/$b/lmp" -h | grep -E '^(KOKKOS )?FFT (precision|library)' | tr -s ' ' | paste -sd ';' -)"
done
