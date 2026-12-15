#!/bin/bash
# One run per job: sbatch --job-name=cat_<run> --time=<h>:00:00 job.sh <run>
#SBATCH --account=mjohn218
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --output=slurm-%x-%j.out
export LD_LIBRARY_PATH=/data/apps/extern/easybuild/GCCcore/12.3.0/lib64:$LD_LIBRARY_PATH
R=/scratch4/mjohn218/yying7/slimed_catenoid
BIN=$R/bin/membrane_dynamics_catenoid
cd $R/runs/$1 || exit 1
echo "$1 start $(date) on $(hostname)"
start=$(date +%s)
OMP_NUM_THREADS=2 $BIN 2>&1 | grep --line-buffered -v '=====ITERATION' > run.log
echo "$1 exit ${PIPESTATUS[0]} after $(( $(date +%s) - start )) s, $(date)"
