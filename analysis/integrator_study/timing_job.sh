#!/bin/bash
# One timing case (timing_make_runs.py): <case>_new, then <case>_old, one after the other on the
# same cores, so that the two are compared on one node under one neighbourhood.
#   sbatch --job-name=tm_<case> timing_job.sh <case>            on Rockfish (root from SLIMED_TIMING_ROOT)
#   SLIMED_TIMING_ROOT=<root> SLIMED_BIN=<binary> timing_job.sh <case>     anywhere else
# About every 2 s a line "epoch iteration" goes to <run>/timing.txt (the iteration is the last one
# the binary announced on its standard output; the assembly log is only written once a frame);
# timing_reduce.py turns those into the cost of a step over the growth and over the hold at the end.
# The lines are stamped by a perl filter on the binary's output, with no file written per step:
# the first version (awk rewriting progress.txt at every step, a shell loop reading it) lost most
# beats of a fast run on the cluster's scratch, where the reader finds the file empty.
#SBATCH --account=mjohn218
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=12:00:00
#SBATCH --output=slurm-%x-%j.out
R=${SLIMED_TIMING_ROOT:-/scratch4/mjohn218/yying7/slimed_precond_timing}
BIN=${SLIMED_BIN:-$R/bin/slimed_precond_timing}
if [ -n "$SLURM_JOB_ID" ]; then
  export LD_LIBRARY_PATH=/data/apps/extern/easybuild/GCCcore/12.3.0/lib64:$LD_LIBRARY_PATH
fi
THREADS=${SLURM_CPUS_PER_TASK:-${SLIMED_THREADS:-4}}
export OMP_NUM_THREADS=$THREADS OMP_PROC_BIND=true OMP_PLACES=cores
now() { local t; t=$(date +%s.%N); case $t in *N) date +%s ;; *) echo ${t:0:14} ;; esac; }  # BSD date has no %N
load() { if [ -r /proc/loadavg ]; then cut -d' ' -f1 /proc/loadavg; else sysctl -n vm.loadavg | cut -d' ' -f2; fi; }
case_name=${1:?case}
cd $R/runs || exit 1
echo "$case_name on $(hostname), $THREADS threads, binary $(md5sum $BIN 2>/dev/null | cut -c1-8 || md5 -q $BIN | cut -c1-8), $(date)"

# Pre-flight: 50 steps of the new variant must reach iteration 50, or the job stops here.
pre=preflight_$case_name
rm -rf $pre && mkdir $pre
sed -e 's/^maxIterations = .*/maxIterations = 50/' -e 's/^meshpointOutputInterval = .*/meshpointOutputInterval = 50/' \
  ${case_name}_new/input.params > $pre/input.params
( cd $pre && $BIN > run.log 2>&1 )
if [ "$(tail -1 $pre/inputassembly.csv 2>/dev/null | cut -d, -f1)" != 50 ]; then
  echo "pre-flight FAILED:"; tail -5 $pre/run.log; exit 1
fi
echo "pre-flight ok: $(tail -1 $pre/inputassembly.csv | cut -d, -f1,2)"
rm -rf $pre

for variant in new old; do
  run=${case_name}_$variant
  cd $R/runs/$run || exit 1
  rm -f timing.txt time.txt progress.txt
  echo "$(now) 0" > timing.txt
  start=$(date +%s)
  l0=$(load)
  if perl -MTime::HiRes=time -e1 2>/dev/null; then
    $BIN 2>&1 | perl -MTime::HiRes=time -e '
      open(T, ">>", "timing.txt"); select((select(T), $| = 1)[0]); $last = time; $it = "";
      while (<STDIN>) {
        if (index($_, "=====ITERATION:") >= 0) {
          ($it = $_) =~ s/[^0-9]//g; $now = time;
          if ($now - $last >= 2) { printf T "%.3f %s\n", $now, $it; $last = $now }
        } else { print }
      }
      printf T "%.3f %s\n", time, $it if $it ne "";' > run.log
    rc=${PIPESTATUS[0]}
  else
    ( while sleep 2; do l=$(cat progress.txt 2>/dev/null); [ -n "$l" ] && echo "$(now) $l" >> timing.txt; done ) &
    HB=$!
    $BIN 2>&1 | awk '{ if (index($0, "=====ITERATION:")) { s = $0; gsub(/[^0-9]/, "", s); print s > "progress.txt"; close("progress.txt") } else print }' > run.log
    rc=${PIPESTATUS[0]}
    kill $HB 2>/dev/null; wait $HB 2>/dev/null
    echo "$(now) $(cat progress.txt)" >> timing.txt
  fi
  echo "$run exit $rc after $(( $(date +%s) - start )) s on $(hostname), $THREADS threads, load $l0 -> $(load), $(date)" | tee time.txt
done
