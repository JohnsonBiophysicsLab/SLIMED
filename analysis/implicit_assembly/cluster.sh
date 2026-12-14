#!/bin/zsh
# Rockfish side of the campaign, through the control socket ~/.ssh/rockfish.sock.
#   cluster.sh build                 tar the current source, build a fresh binary under
#                                    /scratch4/mjohn218/yying7/slimed_implicit (GCC 12.3.0, Release, OpenMP)
#   cluster.sh push <local runs dir> copy <dir>/*/input.params and job.sh to $R/runs
#   cluster.sh submit <name> [...]   sbatch one job per run name (36 h, shared, 2 cpus)
#   cluster.sh status                squeue + the tail of every run's log
#   cluster.sh pull <local dir>      bring back every run's small files and reduced.npz
#   cluster.sh reduce                run reduce.py on the cluster for every run (anaconda3 numpy)
set -e
SSH=(ssh -o BatchMode=yes -S $HOME/.ssh/rockfish.sock rockfish)
SCP=(scp -o ControlPath=$HOME/.ssh/rockfish.sock)
R=/scratch4/mjohn218/yying7/slimed_implicit
SRC=/Users/yue/Workspace/SLIMED
HERE=${0:A:h}

case $1 in
build)
  $SSH "mkdir -p $R/SLIMED $R/bin $R/runs $R/analysis"
  cd $SRC
  tar czf /tmp/slimed_implicit_src.tgz CMakeLists.txt src include EXEs data/sample_csv
  git rev-parse HEAD > /tmp/slimed_implicit_src.rev
  git status --short >> /tmp/slimed_implicit_src.rev
  $SCP /tmp/slimed_implicit_src.tgz /tmp/slimed_implicit_src.rev rockfish:$R/
  $SCP $SRC/analysis/protein_assembly_limit_surface.py $SRC/analysis/protein_assembly_inplane_compare.py \
       $HERE/reduce.py rockfish:$R/analysis/
  $SSH "bash -lc 'module load GCC/12.3.0 && module load cmake/3.27.7 && cd $R && rm -rf SLIMED/* build && tar xzf slimed_implicit_src.tgz -C SLIMED && cmake -S SLIMED -B build -DCMAKE_BUILD_TYPE=Release -DSLIMED_ENABLE_OPENMP=ON -DSLIMED_BUILD_TESTS=OFF > build_configure.log 2>&1 && cmake --build build --target membrane_dynamics -j 4 > build.log 2>&1 && cp build/bin/membrane_dynamics bin/slimed_implicit_asm && md5sum bin/slimed_implicit_asm && tail -2 build.log'"
  ;;
push)
  local=${2:?local runs dir}
  cd $local
  tar czf - */input.params | $SSH "cd $R/runs && tar xzf -"
  $SCP $HERE/job.sh rockfish:$R/runs/job.sh
  $SSH "ls $R/runs"
  ;;
submit)
  shift
  for name in "$@"; do
    $SSH "cd $R/runs && sbatch --job-name=imp_$name --time=36:00:00 job.sh $name" | tee -a $HERE/../../../.. 2>/dev/null >/dev/null || true
    $SSH "cd $R/runs && sbatch --job-name=imp_$name --time=36:00:00 job.sh $name"
  done
  ;;
status)
  $SSH "squeue -u yying7 -o '%.10i %.22j %.9P %.8T %.11M %R'; cd $R/runs && for d in p_*/; do d=\${d%/}; echo \"== \$d: \$(tail -1 \$d/timing.txt 2>/dev/null) | \$(grep -c added \$d/run.log 2>/dev/null) added | \$(cat \$d/cut.txt 2>/dev/null) | \$(grep 'pre-flight:' \$d/slurm-*.out 2>/dev/null | tail -1)\"; done"
  ;;
reduce)
  $SSH "bash -lc 'module load anaconda3/2024.02-1 && cd $R/runs && for d in p_*/; do d=\${d%/}; [ -f \$d/inputassembly.csv ] && python $R/analysis/reduce.py \$d > \$d/reduce.log 2>&1 && echo \$d reduced; done'"
  ;;
pull)
  dest=${2:?local dir}
  mkdir -p $dest
  $SSH "cd $R/runs && tar czf - p_*/input.params p_*/run.log p_*/time.txt p_*/timing.txt p_*/cut.txt p_*/reduced.npz p_*/inputassembly.csv p_*/slurm-*.out 2>/dev/null" | tar xzf - -C $dest
  ls $dest
  ;;
*)
  echo "usage: cluster.sh build|push <dir>|submit <names>|status|reduce|pull <dir>"; exit 1;;
esac
