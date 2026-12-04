#!/bin/bash
# run-e2e.sh <work-folder> [reps]
# runs bench/in.rhodo with PPPM accuracy 1e-4 and 1e-6 (kspace_modify fftbench yes)
# for the four builds of build-lammps.sh in several MPI x OpenMP layouts.
# environment: MPIRUN (default "mpirun"), BIND (extra launcher options, may use
# @NT@ for the number of threads, e.g. "-bind-to core:@NT@" for MPICH or
# "--map-by slot:PE=@NT@ --bind-to core" for Open MPI)
# output columns: build layout input rep looptime kspacetime fft3dtime gflops1d
work=$(cd "$1" && pwd)
reps=${2:-3}
MPIRUN=${MPIRUN:-mpirun}
ncores=$(lscpu -p=core,socket | grep -v '^#' | sort -u | wc -l)
run=$work/e2e-runs
mkdir -p "$run/logs"
cd "$run" || exit 1
ln -sf "$work/src-dev/bench/data.rhodo" .
sed 's/^kspace_style    pppm 1e-4/kspace_style    pppm 1e-4\nkspace_modify   fftbench yes/' "$work/src-dev/bench/in.rhodo" > in.rhodo.e4
sed 's/^kspace_style    pppm 1e-4/kspace_style    pppm 1e-6\nkspace_modify   fftbench yes/' "$work/src-dev/bench/in.rhodo" > in.rhodo.e6
out=$run/results-$(hostname -s).txt
echo "# $(hostname -s) $(date) $(uptime)" >> "$out"

one() {   # one <layout> <input> <builds...>
  local layout=$1 input=$2; shift 2
  local np=${layout%x*} nt=${layout#*x}
  for rep in $(seq 1 "$reps"); do
    for b in "$@"; do
      local sf="" log=$run/logs/$b.$layout.$input.$rep.log
      [ "$nt" -gt 1 ] && sf="-sf omp -pk omp $nt"
      OMP_NUM_THREADS=$nt $MPIRUN -np "$np" ${BIND//@NT@/$nt} "$work/$b/lmp" -in "$input" -log "$log" -echo none -screen none $sf
      printf "%-14s %-6s %-12s %d %9s %9s %10s %10s\n" "$b" "$layout" "$input" "$rep" \
        "$(awk '/^Loop time/ {print $4}' "$log")" "$(awk '/^Kspace / {print $5}' "$log")" \
        "$(awk '/^FFT time/ {print $7}' "$log")" "$(awk '/^FFT Gflps/ {print $8}' "$log")" | tee -a "$out"
    done
  done
}

all="b-dev b-new-st b-dev-opt b-new-st-opt"
one 1x1 in.rhodo.e4 $all
one 1x1 in.rhodo.e6 $all
one 1x8 in.rhodo.e6 $all
one "1x$ncores" in.rhodo.e6 $all
one "$((ncores / 4))x4" in.rhodo.e6 $all
one "${ncores}x1" in.rhodo.e6 $all
echo "# done $(date) $(uptime)" >> "$out"
echo "results in $out"
