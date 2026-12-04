#!/bin/bash
# run-remap.sh <work-folder> [reps]
# diagnosis of the threaded packing/unpacking ("remap") between the 1d FFTs.
# Runs the TEST-ONLY build d-stx (remap.cpp and fft3d.cpp of the kit commit, which read
# the environment variables below and time the stages of each 3d FFT) on
# bench/in.rhodo.scaled replicated 2x2x2 (256000 atoms), PPPM 1e-5, STEPS MD steps and
# kspace_modify fftbench yes, for several layouts of MPI ranks x OpenMP threads and
# several variants.  The variants alternate within each repetition:
#   m<N>   LMP_REMAP_MODE=N: bitmask of the copies that use threads: 1 = packing of the
#          messages to send, 2 = unpacking of the received messages, 4 = packing and
#          unpacking of the data that stays on the rank (m0 = no threads, like d-st;
#          m7 = all, like d-stp)
#   ...w   additionally OMP_WAIT_POLICY=active
#   ...nb  additionally kspace_modify nonblocking yes (MPI_Isend instead of MPI_Send)
# environment: MPIRUN, BIND (as for run-large.sh, @NT@ = threads per rank), THREADBIND
#   (default close), LAYOUTS (default below), VARIANTS (default below), BUILD (default
#   d-stx), STEPS (default 20), RUNDIR (default remap-runs)
# output columns: build cores layout variant rep fft3d gflops3d gflops1d loop thermo
#   (thermo = checksum of the thermo output without the CPU times; it must be the same
#   for all variants of a layout), then the averages over ranks of the time per 3d FFT
#   in microseconds of its stages: pre fft1 mid1 fft2 mid2 fft3 post (remaps and 1d FFTs
#   in the order of fft_3d), and of the parts of the remaps: pack send self wait unpack
work=$(cd "$1" && pwd)
reps=${2:-3}
MPIRUN=${MPIRUN:-mpirun}
layouts=${LAYOUTS:-"64:4x16 64:8x8 64:2x32 64:16x4 64:32x2 64:1x64 32:16x2 32:4x8"}
variants=${VARIANTS:-"m0 m7 m1 m2 m4 m0w m7w m0nb m7nb"}
build=${BUILD:-d-stx}
steps=${STEPS:-20}
threadbind=${THREADBIND:-close}
run=$work/${RUNDIR:-remap-runs}
mkdir -p "$run/logs"
cd "$run" || exit 1
ln -sf "$work/src-remap/bench/data.rhodo" .
sed -e "s/^kspace_style.*/kspace_style    pppm 1e-5\nkspace_modify   fftbench yes/" \
  -e "s/^run[[:space:]].*/run             $steps/" \
  "$work/src-remap/bench/in.rhodo.scaled" > in.remap
sed -e "s/^kspace_modify.*/kspace_modify   fftbench yes nonblocking yes/" in.remap > in.remap.nb
out=$run/results-$(hostname -s).txt
echo "# $(hostname -s) $(date) $(uptime)" >> "$out"
echo "# build $build, PPPM 1e-5, steps $steps, layouts: $layouts, variants: $variants, threadbind: $threadbind" >> "$out"

for rep in $(seq 1 "$reps"); do
  for cl in $layouts; do
    c=${cl%%:*}; layout=${cl#*:}
    np=${layout%x*}; nt=${layout#*x}
    for v in $variants; do
      mode=${v#m}; mode=${mode%%[a-z]*}
      wait=""; inp=in.remap
      case $v in *w) wait="OMP_WAIT_POLICY=active" ;; esac
      case $v in *nb) inp=in.remap.nb ;; esac
      sf=""; [ "$nt" -gt 1 ] && sf="-sf omp -pk omp $nt"
      bind=""
      [ "$nt" -gt 1 ] && [ "$threadbind" != none ] && bind="OMP_PROC_BIND=$threadbind OMP_PLACES=cores"
      log=$run/logs/$build.c$c.$layout.$v.$rep.log
      err=$run/logs/$build.c$c.$layout.$v.$rep.err
      env $bind $wait LMP_REMAP_MODE="$mode" LMP_REMAP_TIMING=1 OMP_NUM_THREADS="$nt" \
        $MPIRUN -np "$np" ${BIND//@NT@/$nt} "$work/$build/lmp" -in $inp \
        -var x 2 -var y 2 -var z 2 -log "$log" -echo none -screen none $sf 2> "$err"
      thermo=$(sed -n '/^-* Step/,/^Loop time/p' "$log" | grep -v '^Loop time' \
                 | sed 's/CPU = .*(sec)//' | md5sum | cut -c1-8)
      stages=$(awk '/^FFTTIME/ {line[$3] = $0}
        END {
          n = 0
          for (r in line) {
            split(line[r], f, " "); nfft = f[5]; n++
            k = 0
            for (i = 7; i <= 19; i += 2) s[k++] += 1.0e6 * f[i] / nfft
            for (i = 24; i <= 32; i += 2) s[k++] += 1.0e6 * f[i] / nfft
          }
          if (n == 0) { print "no-timing"; exit }
          for (k = 0; k < 12; k++) printf " %7.1f", s[k] / n
          printf "\n"
        }' "$err")
      printf "%-6s %3d %-5s %-5s %d %9s %10s %10s %9s %s%s\n" "$build" "$c" "$layout" "$v" "$rep" \
        "$(awk '/^FFT time/ {print $7}' "$log")" "$(awk '/^FFT Gflps/ {print $7}' "$log")" \
        "$(awk '/^FFT Gflps/ {print $8}' "$log")" "$(awk '/^Loop time/ {print $4}' "$log")" \
        "$thermo" "$stages" | tee -a "$out"
    done
  done
done
echo "# done $(date) $(uptime)" >> "$out"
echo "results in $out"
