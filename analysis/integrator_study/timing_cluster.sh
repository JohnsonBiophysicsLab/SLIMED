#!/bin/zsh
# Rockfish side of the production-scale timing of the lattice solve (docs/integrator_options.md
# section 9.6), through the control socket ~/.ssh/rockfish.sock (opened by hand:
#   ssh -M -S ~/.ssh/rockfish.sock -o ControlPersist=24h yying7@login.rockfish.jhu.edu ).
# Everything lives in its own tree, /scratch4/mjohn218/yying7/slimed_precond_timing; the trees and
# jobs of analysis/nerdss_lattice are not touched.
#   timing_cluster.sh build            tar the working tree's source, build it there in the
#                                      background (GCC 12.3.0, Release, OpenMP) -> bin/slimed_precond_timing
#   timing_cluster.sh built            how the build ended
#   timing_cluster.sh push [timing_make_runs.py options]
#                                      write the lattices and the runs with the cluster's paths, copy the job
#   timing_cluster.sh submit [sbatch options]
#                                      one 4-CPU job per case on shared (new then old on the same cores)
#   timing_cluster.sh status           squeue and where every run is
#   timing_cluster.sh pull <local dir> bring back the small files of every run (no trajectories)
#   timing_cluster.sh production       heartbeat files of the production jobs of analysis/nerdss_lattice
#                                      (read only), to <local dir given as $2>
set -e
SSH=(ssh -o BatchMode=yes -o ConnectTimeout=20 -S $HOME/.ssh/rockfish.sock rockfish)
SCP=(scp -q -o ControlPath=$HOME/.ssh/rockfish.sock)
R=/scratch4/mjohn218/yying7/slimed_precond_timing
PRODUCTION=/scratch4/mjohn218/yying7/slimed_nerdss_lattice/runs
SRC=${0:A:h:h:h}
HERE=${0:A:h}
PY=/Users/yue/anaconda3/bin/python

case $1 in
build)
  tmp=$(mktemp -d)
  (cd $SRC && COPYFILE_DISABLE=1 tar czf $tmp/src.tgz --exclude='._*' CMakeLists.txt src include EXEs data/sample_csv data/csv \
     && { git rev-parse HEAD; git status --short; } > $tmp/src.rev)
  $SSH "mkdir -p $R/bin $R/SLIMED $R/runs $R/lattices"
  $SCP $tmp/src.tgz $tmp/src.rev rockfish:$R/
  rm -rf $tmp
  $SSH "cd $R && rm -f build.done && nohup bash -lc 'module load GCC/12.3.0 && module load cmake/3.27.7 && rm -rf SLIMED/* build && tar xzf src.tgz -C SLIMED && cmake -S SLIMED -B build -DCMAKE_BUILD_TYPE=Release -DSLIMED_ENABLE_OPENMP=ON -DSLIMED_BUILD_TESTS=OFF > build_configure.log 2>&1 && cmake --build build --target membrane_dynamics -j 4 > build.log 2>&1 && cp build/bin/membrane_dynamics bin/slimed_precond_timing; echo exit \$? > build.done' > build.out 2>&1 < /dev/null & true"
  echo "build started; timing_cluster.sh built"
  ;;
built)
  $SSH "cd $R && cat build.done 2>/dev/null || echo 'still building'; tail -2 build.log 2>/dev/null; md5sum bin/slimed_precond_timing 2>/dev/null; true"
  ;;
push)
  shift
  tmp=$(mktemp -d)
  $PY $HERE/timing_make_runs.py $tmp --seen-as $R "$@" > $tmp/make.log
  tail -3 $tmp/make.log
  cp $HERE/timing_job.sh $tmp/runs/timing_job.sh
  (cd $tmp && COPYFILE_DISABLE=1 tar czf - --exclude='._*' lattices runs) | $SSH "mkdir -p $R && cd $R && tar xzf -"
  $SSH "ls $R/lattices $R/runs | head -60"
  rm -rf $tmp
  ;;
submit)
  shift
  $SSH "cd $R/runs && for c in \$(ls -d *_new | sed 's/_new\$//'); do sbatch --job-name=tm_\$c $* timing_job.sh \$c; done"
  ;;
status)
  $SSH "squeue -u yying7 -o '%.10i %.26j %.9P %.8T %.11M %.11l %R' | grep -v ' tar_'; cd $R/runs && for d in */; do d=\${d%/}; echo \"\$d: \$(tail -1 \$d/timing.txt 2>/dev/null) | \$(cat \$d/time.txt 2>/dev/null)\"; done; true"
  ;;
pull)
  dest=${2:?local dir}
  mkdir -p $dest
  $SSH "cd $R/runs && tar czf - */input.params */run.log */time.txt */timing.txt */inputassembly.csv slurm-*.out 2>/dev/null; true" | tar xzf - -C $dest
  ls $dest
  ;;
production)
  dest=${2:?local dir}
  mkdir -p $dest
  $SSH "cd $PRODUCTION && tar czf - */timing.txt */time.txt */input.params 2>/dev/null; true" | tar xzf - -C $dest
  ls $dest
  ;;
*)
  sed -n 2,20p $0
  ;;
esac
