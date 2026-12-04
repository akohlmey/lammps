#!/bin/bash
# build-lammps.sh <lammps-git-checkout> <work-folder>
# creates two detached worktrees of develop commit 298d74992c (with and without
# kissfft-update.patch) and four LAMMPS builds in <work-folder>:
#   b-dev        develop, default flags (-O2)
#   b-dev-opt    develop, gcc-opt.cmake preset (-O3 -march=x86-64-v3, i.e. AVX2)
#   b-new-st     patch + FFT_KISS_SIMD + FFT_KISS_THREADS, default flags
#   b-new-st-opt patch + FFT_KISS_SIMD + FFT_KISS_THREADS, gcc-opt.cmake preset
# (do not set CMAKE_CXX_FLAGS instead of a preset: then LAMMPS selects no build
#  type and compiles without optimization)
set -e
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$1" && pwd)
work=$2
mkdir -p "$work"
work=$(cd "$work" && pwd)
base=298d74992c38296279a7d13cf96c0a706dd4eca6
patch=$here/../../kissfft-update.patch
[ -f "$patch" ] || patch=$here/kissfft-update.patch
ncores=$(lscpu -p=core,socket | grep -v '^#' | sort -u | wc -l)

git -C "$repo" cat-file -e "$base^{commit}" || { echo "commit $base missing: fetch develop first"; exit 1; }
[ -d "$work/src-dev" ] || git -C "$repo" worktree add --detach "$work/src-dev" $base
if [ ! -d "$work/src-new" ]; then
  git -C "$repo" worktree add --detach "$work/src-new" $base
  git -C "$work/src-new" apply "$patch"
fi

common="-C $work/src-dev/cmake/presets/basic.cmake -D PKG_GRAPHICS=off -D PKG_OPENMP=on -D FFT=KISS -D BUILD_MPI=on -D BUILD_SHARED_LIBS=on -D DOWNLOAD_POTENTIALS=off"
opt="-C $work/src-dev/cmake/presets/gcc-opt.cmake"
cmake -S "$work/src-dev/cmake" -B "$work/b-dev" $common > "$work/b-dev.cmake.log"
cmake -S "$work/src-dev/cmake" -B "$work/b-dev-opt" $opt $common > "$work/b-dev-opt.cmake.log"
cmake -S "$work/src-new/cmake" -B "$work/b-new-st" $common -D FFT_KISS_SIMD=on -D FFT_KISS_THREADS=on > "$work/b-new-st.cmake.log"
cmake -S "$work/src-new/cmake" -B "$work/b-new-st-opt" $opt $common -D FFT_KISS_SIMD=on -D FFT_KISS_THREADS=on > "$work/b-new-st-opt.cmake.log"
for b in b-dev b-dev-opt b-new-st b-new-st-opt; do
  cmake --build "$work/$b" -j "$ncores" > "$work/$b.build.log" 2>&1
  echo "$b: $("$work/$b/lmp" -h | grep 'FFT library')"
done
