#!/bin/bash
# pin-rank.sh <command> [args...]
# pins one MPI rank to OMP_NUM_THREADS physical cores (rank r gets cores
# r*nt .. r*nt+nt-1, ordered by socket, NUMA node, and core) and runs the command.
# for MPI launchers whose own binding cannot be used, e.g. with MPICH:
#   BIND="-bind-to none /path/to/pin-rank.sh"
rank=${PMI_RANK:-${OMPI_COMM_WORLD_RANK:-${MPI_LOCALRANKID:-0}}}
nt=${OMP_NUM_THREADS:-1}
cpus=$(lscpu -p=cpu,core,socket,node | grep -v '^#' | sort -t, -k3,3n -k4,4n -k2,2n -k1,1n \
  | awk -F, -v first=$((rank * nt)) -v n="$nt" \
    '!seen[$2]++ {if (k >= first && k < first + n) {printf "%s%s", sep, $1; sep=","}; k++}')
if [ -z "$cpus" ]; then
  echo "pin-rank.sh: not enough cores for rank $rank with $nt threads" >&2
  exit 1
fi
exec taskset -c "$cpus" "$@"
