#!/bin/bash
# One assembly run on a NERDSS lattice per job:
#   sbatch --job-name=nl_<run> job.sh <run>
#   sbatch --job-name=nl_<run> --export=ALL,CHAIN=3 job.sh <run>     ... and up to three more jobs after it
#
# `shared` gives 36 h, so a slow growth of a 3761-mer does not finish in one job: the run is
# stopped RUN_HOURS in (default 35.5).
#
# With a checkpoint (checkpointOutputFile in input.params; make_run.py --checkpoint-steps) the stop
# is not the end of the run. SIGTERM makes the driver finish its step, write the checkpoint and
# exit, and the next job on the same run continues from it: this script sees the checkpoint, adds
# restartInputFile to input.params and starts the driver again, which cuts the outputs back to the
# checkpoint and appends to them (docs/protein_assembly.md, "Checkpoint and restart"). run.log,
# time.txt and timing.txt are appended to as well, a line "== part N" in run.log before each job's
# output. With CHAIN=n the job submits the next one itself when it was stopped that way, n times
# at most, with the same name, cpus and environment; without it (or once the chain is used up)
# submit the same command again by hand. A job that died without the signal (node failure, a
# kill -9) is continued the same way from the last checkpoint of the interval. A run that
# reached its last step leaves done.txt, and a job on it does nothing. FRESH=1 starts the run
# over instead: it removes the checkpoint, done.txt and the restart line. Continue a run with the
# binary that started it, and on the same number of cpus if the trajectory is to be the one the
# uninterrupted run would have taken (it is bit for bit at one thread only).
#
# Without a checkpoint the run is as it always was: what it has written by the stop (frames,
# inputassembly.csv, inputproteins.csv; all appended as the run goes) is the result.
#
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
echo "$1 start $(date) on $(hostname), $THREADS threads, load $(cut -d' ' -f1 /proc/loadavg 2>/dev/null)"

# The checkpoint the input names, if it names one (the last such line wins, as in the driver).
CKPT=$(awk '$1 == "checkpointOutputFile" || $1 == "checkpointFile" {v = $3} END {print v}' input.params)
if [ -n "$CKPT" ] && [ "${FRESH:-0}" = 1 ]; then
  # From the start, whatever an earlier job left.
  rm -f "$CKPT" "$CKPT.tmp" done.txt
  sed -i.bak -E '/^(restartInputFile|restartFrom)[ =]/d' input.params && rm -f input.params.bak
fi
if [ -n "$CKPT" ] && [ -f done.txt ]; then
  echo "$1 is finished ($(cat done.txt)); nothing to do. To extend it, raise maxIterations and remove done.txt."
  exit 0
fi
part=1
if [ -n "$CKPT" ] && [ -s "$CKPT" ]; then
  # A job before this one left a checkpoint: continue from it.
  grep -Eq '^(restartInputFile|restartFrom)[ =]' input.params || printf '\nrestartInputFile = %s\n' "$CKPT" >> input.params
  part=$(( $(grep -c '^== part ' run.log 2>/dev/null) + 1 ))
  echo "$1 continues from $CKPT ($(date -r "$CKPT" 2>/dev/null)), part $part"
else
  rm -f timing.txt run.log time.txt
fi
[ -n "$CKPT" ] && echo "== part $part, job ${SLURM_JOB_ID:-none}, $(date)" >> run.log
logged=0; [ -f run.log ] && logged=$(wc -l < run.log)
touch .part_start

( while sleep 300; do l=$(tail -1 inputassembly.csv 2>/dev/null | cut -d, -f1,2); echo "$(date +%s) ${l:-0,0}" >> timing.txt; done ) &
HB=$!
start=$(date +%s)
seconds=$(python3 -c "print(int($RUN_HOURS*3600))")
# TERM at the mark; KILL ten minutes later if the run has not stopped by itself (it stops within
# one step and a checkpoint, seconds).
# Kept out of run.log: the line per iteration, and "REVERSE NORM VEC ON <face>", which binaries built
# before 10 December print at every step for each face normal turned once the bud overhangs (117.8
# million lines, most of a 2.9 GB run.log, in the dt 0.12 run of 7 December; the print is gone
# from src/mesh/Vertex.cpp since).
timeout -s TERM -k 600 $seconds $BIN 2>&1 | grep --line-buffered -v -e '=====ITERATION' -e 'REVERSE NORM VEC' >> run.log
rc=${PIPESTATUS[0]}
kill $HB 2>/dev/null
echo "$(date +%s) $(tail -1 inputassembly.csv | cut -d, -f1,2)" >> timing.txt

# Finished, or to be continued? Finished: the driver returned by itself. To be continued: it was
# stopped (124: by the TERM, 137: by the KILL after it; any other status is a failure to look at)
# and there is a checkpoint written during this job to continue from.
note=""; again=0; label="$1"
[ -n "$CKPT" ] && label="$1 part $part"
if [ "$rc" = 0 ]; then
  [ -n "$CKPT" ] && echo "exit 0 after $part part(s), $(date)" > done.txt
elif [ "$rc" = 124 ] || [ "$rc" = 137 ]; then
  note=" (stopped at the $RUN_HOURS h mark, not finished)"
  if [ -n "$CKPT" ] && [ "$CKPT" -nt .part_start ]; then
    again=1
    if tail -n +$((logged + 1)) run.log | grep -q 'Stop requested (signal)'; then
      note=" (stopped at the $RUN_HOURS h mark with a checkpoint; the next job continues)"
    else
      note=" (killed at the $RUN_HOURS h mark; the next job continues from the last interval checkpoint)"
    fi
  fi
fi
rm -f .part_start
echo "$label exit $rc$note after $(( $(date +%s) - start )) s, $(date)" | tee -a time.txt

if [ "$again" = 1 ] && [ "${CHAIN:-0}" -gt 0 ]; then
  unset FRESH
  cd $R/runs && sbatch --job-name="${SLURM_JOB_NAME:-nl_$1}" --cpus-per-task=$THREADS \
    --export=ALL,CHAIN=$((CHAIN - 1)) job.sh "$1"
fi
