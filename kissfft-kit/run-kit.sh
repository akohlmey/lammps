#!/bin/bash
# KISS FFT benchmark kit: builds all variants and runs the benchmark matrix.
# usage: ./run-kit.sh [result-folder]     (default: results-<hostname>)
# environment: CXX/CC (default g++/gcc), NO_FFTW=1 if fftw3.h is missing,
#              QUICK=1 for a short trial run
set -e
here=$(cd "$(dirname "$0")" && pwd)
out=${1:-$here/results-$(hostname -s)}
mkdir -p "$out"
out=$(cd "$out" && pwd)
export CXX=${CXX:-g++}
export CC=${CC:-gcc}

if [ -z "$NO_FFTW" ] && ! echo '#include <fftw3.h>' | $CXX -E -x c++ - > /dev/null 2>&1; then
  echo "fftw3.h not found: running without the FFTW3 reference"
  export NO_FFTW=1
fi

ncores=$(lscpu -p=core,socket | grep -v '^#' | sort -u | wc -l)
# OpenMP places: one CPU per physical core, ordered by socket, NUMA node, and core,
# so that the first threads share a NUMA node also when the CPU numbers alternate
# between NUMA nodes or sockets
places=$(lscpu -p=cpu,core,socket,node | grep -v '^#' | sort -t, -k3,3n -k4,4n -k2,2n -k1,1n \
  | awk -F, '!seen[$2]++ {printf "%s{%s}", sep, $1; sep=","}')
avx512=$(grep -c -w avx512f /proc/cpuinfo || true)
{
  echo "host: $(hostname -s)"
  lscpu | grep -E 'Model name|Socket|Core|Thread|L2|L3|NUMA node\(s\)'
  echo "physical cores: $ncores, avx512f: $([ "$avx512" -gt 0 ] && echo yes || echo no)"
  $CXX --version | head -1
  echo "load: $(uptime)"
} > "$out/machine.txt"
cat "$out/machine.txt"

sizes="16 24 32 40 48 60 64 72 80 96 100 128"
mintime=0.2
reps=5
if [ -n "$QUICK" ]; then sizes="16 32 64 100"; mintime=0.05; reps=3; fi

# variant sets: (A) default compiler flags of LAMMPS (no -march),
# (B) -march=native, (C) single precision with -march=native
setA="old:old new:new newthr:new:FFT_KISS_THREADS s16:new:FFT_KISS_SIMD s16thr:new:FFT_KISS_SIMD,FFT_KISS_THREADS upomp:upomp fftw:fftw"
setB="old:old new:new newthr:new:FFT_KISS_THREADS s16:new:FFT_KISS_SIMD,KISS_FFT_VEC_BYTES=16 s32:new:FFT_KISS_SIMD,KISS_FFT_VEC_BYTES=32 s32thr:new:FFT_KISS_SIMD,KISS_FFT_VEC_BYTES=32,FFT_KISS_THREADS"
if [ "$avx512" -gt 0 ]; then
  setB="$setB s64:new:FFT_KISS_SIMD,KISS_FFT_VEC_BYTES=64 s64thr:new:FFT_KISS_SIMD,KISS_FFT_VEC_BYTES=64,FFT_KISS_THREADS"
fi
setB="$setB fftw:fftw"
setC="old:old new:new s16:new:FFT_KISS_SIMD,KISS_FFT_VEC_BYTES=16 s32:new:FFT_KISS_SIMD,KISS_FFT_VEC_BYTES=32 s32thr:new:FFT_KISS_SIMD,KISS_FFT_VEC_BYTES=32,FFT_KISS_THREADS fftw:fftw"

"$here/build.sh" "$out/A" "-O2 -g" $setA > "$out/build-A.log" 2>&1
"$here/build.sh" "$out/B" "-O2 -g -march=native" $setB > "$out/build-B.log" 2>&1
"$here/build.sh" "$out/C" "-O2 -g -march=native -DFFT_SINGLE" $setC > "$out/build-C.log" 2>&1

for s in A B C; do
  for t in 1 4; do
    echo "check $s with $t threads: $(OMP_NUM_THREADS=$t "$out/$s/kissbench" check | tail -1)" | tee -a "$out/check.txt"
  done
done

run() {   # run <set> <threads> <rule>
  local name=$out/bench-$1-t$2-$3.txt
  echo "== set $1, $2 thread(s), rule $3 -> $(basename "$name")"
  if [ "$2" = 1 ]; then
    OMP_NUM_THREADS=1 taskset -c 1 "$out/$1/kissbench" bench "$3" $mintime $reps $sizes > "$name"
  else
    OMP_NUM_THREADS=$2 OMP_PROC_BIND=close OMP_PLACES="$places" "$out/$1/kissbench" bench "$3" $mintime $reps $sizes > "$name"
  fi
  cat "$name"
}

run A 1 sq
run B 1 sq
run C 1 sq
run B 1 64
for t in $(printf "%s\n" 2 4 8 "$ncores" | sort -nu); do
  if [ "$t" -le "$ncores" ]; then run B "$t" sq; fi
done
run A 4 sq
echo "load at end: $(uptime)" >> "$out/machine.txt"
echo "results are in $out"
