#!/bin/bash
# build.sh <outdir> <cflags> <variant-spec>...
# variant-spec: name:kind[:defines]   kind = old|new|up|upomp|fftw
# defines separated by commas, e.g. simd32:new:FFT_KISS_SIMD,KISS_FFT_VEC_BYTES=32
# set CXX/CC to change the compilers (default g++/gcc)
set -e
CXX=${CXX:-g++}
CC=${CC:-gcc}
here=$(cd "$(dirname "$0")" && pwd)
# unmodified upstream KISS FFT 131.2.0 sources (kiss_fft.c and its headers)
if [ -d "$here/upstream" ]; then up=$here/upstream; else up=$(cd "$here/../kissfft-src/kissfft-131.2.0" && pwd); fi
out=$1; shift
flags="$1"; shift
scalar=double
fftwlib="-lfftw3_omp -lfftw3"
case "$flags" in *FFT_SINGLE*) scalar=float; fftwlib="-lfftw3f_omp -lfftw3f";; esac
# set NO_FFTW=1 when the FFTW3 development files are not available
# (variants of kind fftw are then skipped and the check uses a direct DFT)
mainflags=""
if [ -n "$NO_FFTW" ]; then fftwlib=""; mainflags="-DNO_FFTW"; fi
mkdir -p "$out"
reg=$out/registry.h
: > "$reg"
objs=""
names=""
for spec in "$@"; do
  name=${spec%%:*}
  rest=${spec#*:}
  kind=${rest%%:*}
  defs=""
  [ "$kind" != "$rest" ] && defs=${rest#*:}
  dflags=""
  IFS=',' read -ra dl <<< "$defs"
  for d in "${dl[@]}"; do [ -n "$d" ] && dflags="$dflags -D$d"; done
  if [ "$kind" = fftw ] && [ -n "$NO_FFTW" ]; then continue; fi
  case $kind in
    old) $CXX -std=c++17 $flags -fopenmp -DVNAME=$name -DOLD_API -DKISS_HEADER='"kissfft_old.h"' -I"$here" $dflags -c "$here/variant.cpp" -o "$out/$name.o" ;;
    new) $CXX -std=c++17 $flags -fopenmp -DVNAME=$name -DKISS_HEADER='"kissfft_new.h"' -I"$here" $dflags -c "$here/variant.cpp" -o "$out/$name.o" ;;
    up) $CC -std=gnu99 $flags -Dkiss_fft_scalar=$scalar -DVNAME=$name -I"$up" $dflags -c "$here/upstream.c" -o "$out/$name.o" ;;
    upomp) $CC -std=gnu99 $flags -fopenmp -Dkiss_fft_scalar=$scalar -DVNAME=$name -I"$up" $dflags -c "$here/upstream.c" -o "$out/$name.o" ;;
    fftw) $CXX -std=c++17 $flags -c "$here/fftwvar.cpp" -o "$out/$name.o" ;;
    *) echo "unknown kind $kind"; exit 1 ;;
  esac
  objs="$objs $out/$name.o"
  if [ "$kind" = fftw ]; then
    echo 'extern "C" void *fftw_plan_(int, int); extern "C" void fftw_exec_(void *, void *, int); extern "C" void fftw_free_(void *);' >> "$reg"
    names="$names {\"$name\", fftw_plan_, fftw_exec_, fftw_free_},"
  else
    echo "extern \"C\" void *${name}_plan(int, int); extern \"C\" void ${name}_exec(void *, void *, int); extern \"C\" void ${name}_free(void *);" >> "$reg"
    names="$names {\"$name\", ${name}_plan, ${name}_exec, ${name}_free},"
  fi
done
echo "static Variant variants[] = {$names};" >> "$reg"
echo "static int nvariants = sizeof(variants) / sizeof(Variant);" >> "$reg"
$CXX -std=c++17 $flags $mainflags -fopenmp -I"$out" -c "$here/main.cpp" -o "$out/main.o"
$CXX -fopenmp -o "$out/kissbench" "$out/main.o" $objs $fftwlib -lm
echo "built $out/kissbench"
