#!/bin/bash
# One production run per job:
#   sbatch --job-name=imp_<run> --time=36:00:00 job.sh <run>
# Pre-flight: a 400-step copy of the run with the lattice grown in its first 109 steps times the
# step; if the projected wall time exceeds $FIT_HOURS the run's maxIterations is cut to fit, so the
# run ends inside its limit and EnergyForce.csv is written (cut.txt records the cut). A heartbeat
# (epoch seconds, iteration reached) goes to timing.txt every five minutes for the throughput.
#SBATCH --account=mjohn218
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --exclude=sr06,sr07
#SBATCH --output=slurm-%x-%j.out
export LD_LIBRARY_PATH=/data/apps/extern/easybuild/GCCcore/12.3.0/lib64:$LD_LIBRARY_PATH
R=/scratch4/mjohn218/yying7/slimed_implicit
BIN=$R/bin/slimed_implicit_asm
FIT_HOURS=${FIT_HOURS:-33}
THREADS=${THREADS:-2}
cd $R/runs/$1 || exit 1
echo "$1 start $(date) on $(hostname), load $(cut -d' ' -f1 /proc/loadavg)"

# ---- pre-flight -------------------------------------------------------------------------------
rm -rf preflight && mkdir preflight && cd preflight
sed -e 's/^maxIterations = .*/maxIterations = 400/' \
    -e 's/^proteinAssemblyAddInterval = .*/proteinAssemblyAddInterval = 1/' \
    -e 's/^proteinAssemblyStartIteration = .*/proteinAssemblyStartIteration = 1/' \
    -e 's/^meshpointOutputInterval = .*/meshpointOutputInterval = 400/' \
    -e 's/^localOutput = .*/localOutput = false/' ../input.params > input.params
t0=$(date +%s.%N)
OMP_NUM_THREADS=$THREADS $BIN 2>&1 | grep -v '=====ITERATION' > run.log
t1=$(date +%s.%N)
grep -q "ITERATION:399\|109 of 109" run.log || { echo "pre-flight failed"; tail -20 run.log; exit 2; }
cd ..
step_ms=$(python3 -c "print(1000*($t1-$t0)/400)")
steps=$(grep '^maxIterations' input.params | awk '{print $3}')
hours=$(python3 -c "print($steps*$step_ms/1000/3600)")
echo "pre-flight: $step_ms ms/step (400 steps, lattice complete after 109), $steps steps project to $hours h"
fit=$(python3 -c "import math; print(int(min($steps, math.floor($FIT_HOURS*3600*1000/$step_ms/1000)*1000)))")
if [ "$fit" -lt "$steps" ]; then
  frame=$(grep '^meshpointOutputInterval' input.params | awk '{print $3}')
  fit=$(( fit / frame * frame ))
  echo "cut: maxIterations $steps -> $fit to fit $FIT_HOURS h at $step_ms ms/step" | tee cut.txt
  sed -i "s/^maxIterations = .*/maxIterations = $fit/" input.params
fi

# ---- the run ----------------------------------------------------------------------------------
rm -f timing.txt
( while sleep 300; do it=$(tail -1 inputassembly.csv 2>/dev/null | cut -d, -f1); echo "$(date +%s) ${it:-0}" >> timing.txt; done ) &
HB=$!
start=$(date +%s)
OMP_NUM_THREADS=$THREADS $BIN 2>&1 | grep --line-buffered -v '=====ITERATION' > run.log
rc=${PIPESTATUS[0]}
kill $HB 2>/dev/null
echo "$(date +%s) $(tail -1 inputassembly.csv | cut -d, -f1)" >> timing.txt
echo "$1 exit $rc after $(( $(date +%s) - start )) s, $(date)" | tee time.txt
