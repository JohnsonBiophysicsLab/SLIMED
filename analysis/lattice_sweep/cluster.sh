#!/bin/zsh
# Rockfish side of the lattice sweep, through the control socket ~/.ssh/rockfish.sock (opened by
# hand: ssh -M -S ~/.ssh/rockfish.sock -o ControlPersist=72h yying7@login.rockfish.jhu.edu).
#   cluster.sh check                 is the socket up; partitions and limits
#   cluster.sh build                 tar the current source, build under $R (GCC 12.3.0, Release,
#                                    OpenMP), copy the lattices
#   cluster.sh push                  write the nine input.params with the cluster's paths, copy job.sh
#   cluster.sh smoke                 run the --set smoke copies there in one express job (4 cpus, the QOS limit)
#   cluster.sh submit [name ...]     sbatch one 36 h job per run on shared (default: all nine)
#   cluster.sh status                squeue + where every run is
#   cluster.sh pull <local dir>      bring back the small files of every run
set -e
SSH=(ssh -o BatchMode=yes -S $HOME/.ssh/rockfish.sock rockfish)
SCP=(scp -o ControlPath=$HOME/.ssh/rockfish.sock)
R=/scratch4/mjohn218/yying7/slimed_lattice_sweep
SRC=/Users/yue/Workspace/SLIMED
LOCAL=${SLIMED_SWEEP_LOCAL:-$HOME/slimed_runs/lattice_sweep}
HERE=${0:A:h}
PY=/Users/yue/anaconda3/bin/python
RUNS=(crack156_K100 crack156_K1000 crack156_K10000 gag392_K100 gag392_K1000 gag392_K10000 gag796_K100 gag796_K1000 gag796_K10000)

case $1 in
check)
  ssh -o BatchMode=yes -S $HOME/.ssh/rockfish.sock -O check rockfish
  $SSH "hostname; sinfo -o '%.12P %.12l %.6D %.6c' -p shared,emr,express 2>/dev/null | head; sacctmgr -n show assoc user=yying7 format=account%20,partition%12,maxwall,grptres%30 2>/dev/null | head; df -h /scratch4/mjohn218 | tail -1"
  ;;
build)
  $SSH "mkdir -p $R/SLIMED $R/bin $R/runs $R/lattices/cracked $R/analysis"
  cd $SRC
  COPYFILE_DISABLE=1 tar czf $LOCAL/src.tgz --exclude='._*' CMakeLists.txt src include EXEs data/sample_csv data/csv
  { git rev-parse HEAD; git status --short; } > $LOCAL/src.rev
  $SCP $LOCAL/src.tgz $LOCAL/src.rev rockfish:$R/
  $SCP $LOCAL/lattices/GagR50_392.csv $LOCAL/lattices/GagR50_796.csv rockfish:$R/lattices/
  $SCP $LOCAL/lattices/cracked/lattice.csv $LOCAL/lattices/cracked/lattice_ref.json $LOCAL/lattices/cracked/edges.csv rockfish:$R/lattices/cracked/
  $SSH "bash -lc 'module load GCC/12.3.0 && module load cmake/3.27.7 && cd $R && rm -rf SLIMED/* build && tar xzf src.tgz -C SLIMED && cmake -S SLIMED -B build -DCMAKE_BUILD_TYPE=Release -DSLIMED_ENABLE_OPENMP=ON -DSLIMED_BUILD_TESTS=OFF > build_configure.log 2>&1 && cmake --build build --target membrane_dynamics -j 4 > build.log 2>&1 && cp build/bin/membrane_dynamics bin/slimed_lattice_sweep && md5sum bin/slimed_lattice_sweep && tail -2 build.log'"
  ;;
push)
  tmp=$(mktemp -d)
  $PY $HERE/make_runs.py $tmp/runs $R/lattices
  $PY $HERE/make_runs.py $tmp/smoke $R/lattices --set smoke > /dev/null
  (cd $tmp && COPYFILE_DISABLE=1 tar czf - runs smoke) | $SSH "cd $R && tar xzf -"
  $SCP $HERE/job.sh rockfish:$R/runs/job.sh
  $SSH "ls $R/runs $R/smoke"
  rm -rf $tmp
  ;;
smoke)
  $SSH "cd $R/smoke && cat > smoke.sh <<'JOB'
#!/bin/bash
#SBATCH --account=mjohn218
#SBATCH --partition=express
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=02:00:00
#SBATCH --output=slurm-smoke-%j.out
export LD_LIBRARY_PATH=/data/apps/extern/easybuild/GCCcore/12.3.0/lib64:\$LD_LIBRARY_PATH
R=$R
for d in \$R/smoke/*/; do ( cd \$d && OMP_NUM_THREADS=1 \$R/bin/slimed_lattice_sweep 2>&1 | grep -v '=====ITERATION' > run.log; echo \"\$(basename \$d) exit \${PIPESTATUS[0]}\" ) & done
wait
for d in \$R/smoke/*/; do echo \"\$(basename \$d): \$(tail -1 \$d/inputassembly.csv | cut -d, -f1,2,6,7) | diverged \$(grep -c diverged \$d/run.log) | \$(grep -o '[0-9]* of [0-9]* monomers assembled' \$d/run.log)\"; done
JOB
sbatch smoke.sh"
  ;;
submit)
  shift
  [ $# -eq 0 ] && set -- $RUNS
  for name in "$@"; do
    $SSH "cd $R/runs && sbatch --job-name=lat_$name job.sh $name"
  done
  ;;
status)
  $SSH "squeue -u yying7 -o '%.10i %.22j %.9P %.8T %.11M %.11l %R'; cat $R/smoke/slurm-smoke-*.out 2>/dev/null | tail -12; cd $R/runs && for d in */; do d=\${d%/}; echo \"== \$d: \$(tail -1 \$d/timing.txt 2>/dev/null) | \$(tail -1 \$d/inputassembly.csv 2>/dev/null | cut -d, -f1,2,6,7) | \$(cat \$d/cut.txt 2>/dev/null) | \$(grep -h 'pre-flight:' slurm-lat_\$d-[0-9]*.out 2>/dev/null | tail -1 | cut -d' ' -f2-3) | \$(cat \$d/time.txt 2>/dev/null)\"; done"
  ;;
pull)
  dest=${2:?local dir}
  mkdir -p $dest
  $SSH "cd $R/runs && tar czf - */input.params */run.log */time.txt */timing.txt */cut.txt */inputassembly.csv */EnergyForce.csv slurm-*.out 2>/dev/null" | tar xzf - -C $dest
  ls $dest
  ;;
*)
  echo "usage: cluster.sh check|build|push|smoke|submit [names]|status|pull <dir>"; exit 1;;
esac
