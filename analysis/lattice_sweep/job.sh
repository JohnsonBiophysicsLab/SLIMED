#!/bin/bash
# One run of the lattice sweep per job:
#   sbatch --job-name=lat_<run> job.sh <run>
# Pre-flight: two short copies of the run with one monomer every 5 steps, 100 and 500 steps past
# the last monomer; their difference times a step of the complete lattice (the dearest the run
# gets). If the run's maxIterations would not fit FIT_HOURS at that rate it is cut to what does,
# so the job ends inside its 36 h limit (the longest shared allows; emr and the extended QOS are not on the account) and writes its final files (cut.txt records the cut). A
# heartbeat (epoch seconds, iteration reached) goes to timing.txt every five minutes.
#SBATCH --account=mjohn218
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=36:00:00
#SBATCH --output=slurm-%x-%j.out
export LD_LIBRARY_PATH=/data/apps/extern/easybuild/GCCcore/12.3.0/lib64:$LD_LIBRARY_PATH
R=${SLIMED_SWEEP_ROOT:-/scratch4/mjohn218/yying7/slimed_lattice_sweep}
BIN=$R/bin/slimed_lattice_sweep
FIT_HOURS=${FIT_HOURS:-33}
THREADS=${SLURM_CPUS_PER_TASK:-4}
export OMP_NUM_THREADS=$THREADS OMP_PROC_BIND=true OMP_PLACES=cores
cd $R/runs/$1 || exit 1
echo "$1 start $(date) on $(hostname), $THREADS threads, load $(cut -d' ' -f1 /proc/loadavg)"

# ---- pre-flight -------------------------------------------------------------------------------
n=$(grep -o 'bonded [0-9]*-mer' input.params | grep -o '[0-9]*')
[ -n "$n" ] || { echo "cannot read the monomer count from input.params"; exit 2; }
declare -A wall
for extra in 100 500; do
  rm -rf preflight_$extra && mkdir preflight_$extra && cd preflight_$extra
  steps=$(( 5 * n + extra ))
  sed -e "s/^maxIterations = .*/maxIterations = $steps/" \
      -e 's/^proteinAssemblyAddInterval = .*/proteinAssemblyAddInterval = 5/' \
      -e 's/^proteinAssemblyStartIteration = .*/proteinAssemblyStartIteration = 5/' \
      -e "s/^meshpointOutputInterval = .*/meshpointOutputInterval = $steps/" \
      -e 's/^localOutput = .*/localOutput = false/' ../input.params > input.params
  t0=$(date +%s.%N)
  $BIN 2>&1 | grep -v '=====ITERATION' > run.log
  t1=$(date +%s.%N)
  grep -q "$n of $n monomers assembled" run.log || { echo "pre-flight ($steps steps) failed"; tail -20 run.log; exit 2; }
  grep -q "diverged" run.log && { echo "pre-flight ($steps steps) diverged"; tail -5 run.log; exit 2; }
  wall[$extra]=$(python3 -c "print($t1-$t0)")
  cd ..
done
step_ms=$(python3 -c "print(1000*(${wall[500]}-${wall[100]})/400)")
steps=$(grep '^maxIterations' input.params | awk '{print $3}')
hours=$(python3 -c "print($steps*$step_ms/1000/3600)")
echo "pre-flight: $step_ms ms/step with the lattice complete (runs of ${wall[100]} s and ${wall[500]} s), $steps steps project to $hours h"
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
$BIN 2>&1 | grep --line-buffered -v '=====ITERATION' > run.log
rc=${PIPESTATUS[0]}
kill $HB 2>/dev/null
echo "$(date +%s) $(tail -1 inputassembly.csv | cut -d, -f1)" >> timing.txt
echo "$1 exit $rc after $(( $(date +%s) - start )) s, $(date)" | tee time.txt
