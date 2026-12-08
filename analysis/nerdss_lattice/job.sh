#!/bin/bash
# One assembly run on a NERDSS lattice per job:
#   sbatch --job-name=nl_<run> job.sh <run>
#
# The dynamics driver has no restart and `shared` gives 36 h, so a slow growth of a 3761-mer does
# not finish in one job: the run is stopped RUN_HOURS in (default 35.5) and what it has written by
# then (frames, inputassembly.csv, inputproteins.csv; all appended as the run goes) is the result.
# A fast growth of the whole lattice, which the lattice sweep used to time a step before the run,
# is not possible here: at gagK* >= 1000 it diverges once 70 to 85 % of the sphere is in. The
# heartbeat below records (epoch seconds, iteration, monomers) every five minutes instead, which
# gives the step cost against the lattice size afterwards.
#SBATCH --account=mjohn218
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=36:00:00
#SBATCH --output=slurm-%x-%j.out
export LD_LIBRARY_PATH=/data/apps/extern/easybuild/GCCcore/12.3.0/lib64:$LD_LIBRARY_PATH
R=${SLIMED_NERDSS_ROOT:-/scratch4/mjohn218/yying7/slimed_nerdss_lattice}
BIN=$R/bin/slimed_nerdss_lattice
RUN_HOURS=${RUN_HOURS:-35.5}
THREADS=${SLURM_CPUS_PER_TASK:-4}
export OMP_NUM_THREADS=$THREADS OMP_PROC_BIND=true OMP_PLACES=cores
cd $R/runs/$1 || exit 1
echo "$1 start $(date) on $(hostname), $THREADS threads, load $(cut -d' ' -f1 /proc/loadavg)"

rm -f timing.txt
( while sleep 300; do l=$(tail -1 inputassembly.csv 2>/dev/null | cut -d, -f1,2); echo "$(date +%s) ${l:-0,0}" >> timing.txt; done ) &
HB=$!
start=$(date +%s)
seconds=$(python3 -c "print(int($RUN_HOURS*3600))")
timeout -s TERM $seconds $BIN 2>&1 | grep --line-buffered -v '=====ITERATION' > run.log
rc=${PIPESTATUS[0]}
kill $HB 2>/dev/null
echo "$(date +%s) $(tail -1 inputassembly.csv | cut -d, -f1,2)" >> timing.txt
note=""; [ "$rc" = 124 ] && note=" (stopped at the $RUN_HOURS h mark, not finished)"
echo "$1 exit $rc$note after $(( $(date +%s) - start )) s, $(date)" | tee time.txt
