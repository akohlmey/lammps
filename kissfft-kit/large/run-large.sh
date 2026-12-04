#!/bin/bash
# run-large.sh <work-folder> [reps]
# runs bench/in.rhodo.scaled replicated SCALE times (default 2x2x2 = 256000 atoms)
# with PPPM accuracy ACC (default 1e-5) and kspace_modify fftbench yes for the builds
# of build-large.sh.  For each number of cores in CORES (default: half and all
# physical cores) every layout of MPI ranks x OpenMP threads with T threads per rank
# (T from TLIST, default "1 2 4 8 16", if T divides the number of cores) is run.
# builds without KOKKOS: -sf omp -pk omp T for T > 1; the -thr and -st builds run
# only for T > 1 (with T = 1 they are the same as -plain and -simd).
# KOKKOS builds: -k on t T -sf kk -pk kokkos newton on neigh half.
# The builds alternate within each repetition.
# With more than one thread per rank, the threads are bound with OMP_PROC_BIND=THREADBIND
# (default close) and OMP_PLACES=cores, for the OPENMP and KOKKOS packages alike.  This
# requires that BIND gives every rank its own cores: with THREADBIND=none the variables
# are not set (otherwise all ranks would bind their threads to the same cores).
# environment: MPIRUN (default "mpirun"), BIND (launcher options, @NT@ = threads per
# rank, as for run-e2e.sh), THREADBIND, CORES, TLIST, BUILDS, SCALE, ACC, RUNDIR
# (folder for logs and results in <work-folder>, default large-runs)
# output columns: build cores layout rep looptime pair kspace comm fft3dtime
#                 gflops3d gflops1d
work=$(cd "$1" && pwd)
reps=${2:-3}
MPIRUN=${MPIRUN:-mpirun}
ncores=$(lscpu -p=core,socket | grep -v '^#' | sort -u | wc -l)
cores=${CORES:-"$((ncores / 2)) $ncores"}
tlist=${TLIST:-"1 2 4 8 16"}
builds=${BUILDS:-"d-plain d-simd d-thr d-st s-plain s-simd s-thr s-st d-kk s-kk"}
read -r sx sy sz <<< "${SCALE:-2 2 2}"
acc=${ACC:-1e-5}
threadbind=${THREADBIND:-close}
run=$work/${RUNDIR:-large-runs}
mkdir -p "$run/logs"
cd "$run" || exit 1
ln -sf "$work/src-large/bench/data.rhodo" .
sed "s/^kspace_style.*/kspace_style    pppm $acc\nkspace_modify   fftbench yes/" \
  "$work/src-large/bench/in.rhodo.scaled" > in.rhodo.large
out=$run/results-$(hostname -s).txt
echo "# $(hostname -s) $(date) $(uptime)" >> "$out"
echo "# scale $sx $sy $sz, PPPM $acc, cores: $cores, threads: $tlist, threadbind: $threadbind" >> "$out"

for rep in $(seq 1 "$reps"); do
  for c in $cores; do
    for nt in $tlist; do
      [ $((c % nt)) -eq 0 ] && [ "$nt" -le "$c" ] || continue
      np=$((c / nt))
      for b in $builds; do
        case $b in *-thr | *-st | *-stp) [ "$nt" -gt 1 ] || continue ;; esac
        case $b in
          *-kk) sf="-k on t $nt -sf kk -pk kokkos newton on neigh half" ;;
          *) sf=""; [ "$nt" -gt 1 ] && sf="-sf omp -pk omp $nt" ;;
        esac
        log=$run/logs/$b.c$c.${np}x$nt.$rep.log
        bind=""
        [ "$nt" -gt 1 ] && [ "$threadbind" != none ] && bind="OMP_PROC_BIND=$threadbind OMP_PLACES=cores"
        env $bind OMP_NUM_THREADS=$nt $MPIRUN -np "$np" ${BIND//@NT@/$nt} "$work/$b/lmp" -in in.rhodo.large \
          -var x "$sx" -var y "$sy" -var z "$sz" -log "$log" -echo none -screen none $sf
        printf "%-8s %3d %-6s %d %9s %9s %9s %9s %10s %10s %10s\n" "$b" "$c" "${np}x$nt" "$rep" \
          "$(awk '/^Loop time/ {print $4}' "$log")" "$(awk '/^Pair / {print $5}' "$log")" \
          "$(awk '/^Kspace / {print $5}' "$log")" "$(awk '/^Comm / {print $5}' "$log")" \
          "$(awk '/^FFT time/ {print $7}' "$log")" "$(awk '/^FFT Gflps/ {print $7}' "$log")" \
          "$(awk '/^FFT Gflps/ {print $8}' "$log")" | tee -a "$out"
      done
    done
  done
done
for p in d s; do
  f=$(ls "$run"/logs/$p-*.log 2>/dev/null | head -1)
  [ -n "$f" ] && echo "# PPPM $p: $(grep -m 1 -E 'grid = ' "$f")" >> "$out"
done
echo "# done $(date) $(uptime)" >> "$out"
echo "results in $out"
