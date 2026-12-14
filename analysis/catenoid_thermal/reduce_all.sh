#!/bin/bash
# Reduce every run (finished or not): sbatch reduce_all.sh
#SBATCH --job-name=cat_reduce
#SBATCH --account=mjohn218
#SBATCH --partition=shared
#SBATCH --time=01:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --output=slurm-reduce-%j.out
R=/scratch4/mjohn218/yying7/slimed_catenoid
module load anaconda3/2024.02-1
cd $R/runs
for r in ${@:-$(cut -d" " -f1 runlist.txt)}; do
  python $R/scripts/reduce.py $R/runs/$r 2>&1 | tail -1 &
  while [ $(jobs -r | wc -l) -ge 8 ]; do sleep 1; done
done
wait
