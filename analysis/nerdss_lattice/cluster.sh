#!/bin/zsh
# Rockfish side of the NERDSS-lattice runs, through the control socket ~/.ssh/rockfish.sock
# (opened by hand, see ../lattice_sweep/cluster.sh).
#   cluster.sh collect               copy the last PDB of every single-lattice NERDSS run into
#                                    /scratch4/mjohn218/yying7/gag_last_pdb (list: LAST_PDB_RUNS)
#   cluster.sh build                 tar the current source, build it under the tree (GCC 12.3.0,
#                                    Release, OpenMP) as bin/slimed_nerdss_lattice; the binary it
#                                    replaces is kept as bin/slimed_nerdss_lattice.<its md5>
#   cluster.sh setup <lattice dir> <tag>
#                                    make the tree and copy the lattice files to lattices/<tag>
#   cluster.sh push <name> <tag> [make_run.py options]
#                                    write runs/<name>/input.params with the cluster's paths, copy job.sh
#   cluster.sh submit <name> [sbatch options]
#                                    sbatch one 36 h job on shared (the run is stopped at 35.5 h);
#                                    e.g. --cpus-per-task=8 (job.sh asks for 4 and uses what it gets).
#                                    On a run pushed with --checkpoint-steps that an earlier job
#                                    stopped, the job continues it from its checkpoint (job.sh)
#   cluster.sh chain <name> <jobs> [sbatch options]
#                                    the same, and each job that is stopped at 35.5 h with a
#                                    checkpoint submits the next, <jobs> jobs at most in all. Needs
#                                    a run pushed with --checkpoint-steps; without one the chain
#                                    ends after the first job
#                                    To start such a run over instead of continuing it:
#                                    cluster.sh submit <name> --export=ALL,FRESH=1
#   cluster.sh seed <name> <new name> [make_seed.py options]
#                                    make runs/<new name> on the cluster from the last whole frame of
#                                    runs/<name> (a run that ended without a checkpoint): seed.dat and
#                                    the old input with seedStateFile added (make_seed.py, run there);
#                                    e.g. --checkpoint-steps 30000. Then submit or chain <new name>:
#                                    a new trajectory from that frame, not a continuation
#   cluster.sh status                squeue + where every run is
#   cluster.sh pull <local dir>      bring back the small files of every run
#   cluster.sh frames <name> <local dir> [<local lattice dir>]
#                                    bring back the trajectory of one run as it stands (running or
#                                    done) into <local dir>/<name>, cut to whole frames, with the
#                                    lattice paths of input.params pointed at the local copy
#                                    (default ~/slimed_runs/gag_nerdss/lattice_<tag>); then
#                                    make_gifs.sh <local dir>/<name>
set -e
SSH=(ssh -o BatchMode=yes -S $HOME/.ssh/rockfish.sock rockfish)
SCP=(scp -q -o ControlPath=$HOME/.ssh/rockfish.sock)
R=/scratch4/mjohn218/yying7/slimed_nerdss_lattice
SRC=${0:A:h:h:h}
NERDSS=/home/yying7/scr4-mjohn218/sikao/gag_generate_initial/run
PDBS=/scratch4/mjohn218/yying7/gag_last_pdb
HERE=${0:A:h}
PY=/Users/yue/anaconda3/bin/python
# Runs 1-48 are the only ones whose restart0319/PDB still holds files (2026-12-02); of those, the
# ones whose last histogram entry has one lattice (second-largest complex under 10 % of the largest).
LAST_PDB_RUNS=(4 5 6 9 12 17 18 22 25 26 30 33 34 41 42 44 48)

case $1 in
collect)
  $SSH "mkdir -p $PDBS; for X in $LAST_PDB_RUNS; do P=$NERDSS/\$X/restart0319/PDB; Y=\$(ls \$P | sort -n | tail -1); cp -p \$P/\$Y $PDBS/run\$(printf %03d \$X)_\$Y; done; ls -la $PDBS"
  ;;
build)
  tmp=$(mktemp -d)
  (cd $SRC && COPYFILE_DISABLE=1 tar czf $tmp/src.tgz --exclude='._*' CMakeLists.txt src include EXEs data/sample_csv data/csv \
     && { git rev-parse HEAD; git status --short; } > $tmp/src.rev)
  $SSH "mkdir -p $R/bin $R/SLIMED"
  $SCP $tmp/src.tgz $tmp/src.rev rockfish:$R/
  rm -rf $tmp
  $SSH "bash -lc 'module load GCC/12.3.0 && module load cmake/3.27.7 && cd $R && rm -rf SLIMED/* build && tar xzf src.tgz -C SLIMED && cmake -S SLIMED -B build -DCMAKE_BUILD_TYPE=Release -DSLIMED_ENABLE_OPENMP=ON -DSLIMED_BUILD_TESTS=OFF > build_configure.log 2>&1 && cmake --build build --target membrane_dynamics -j 4 > build.log 2>&1 && { [ -f bin/slimed_nerdss_lattice ] && mv bin/slimed_nerdss_lattice bin/slimed_nerdss_lattice.\$(md5sum bin/slimed_nerdss_lattice | cut -c1-8); cp build/bin/membrane_dynamics bin/slimed_nerdss_lattice; } && md5sum bin/slimed_nerdss_lattice* && tail -2 build.log'"
  ;;
setup)
  src=${2:?local lattice dir}; tag=${3:?tag}
  $SSH "mkdir -p $R/bin $R/runs $R/lattices/$tag"
  $SCP $src/lattice.csv $src/lattice_ref.json $src/edges.csv $src/lattice_info.json rockfish:$R/lattices/$tag/
  $SSH "ls -la $R/lattices/$tag"
  ;;
push)
  name=${2:?name}; tag=${3:?tag}; shift 3
  tmp=$(mktemp -d)
  $SCP rockfish:$R/lattices/$tag/lattice_info.json $tmp/lattice_info.json
  $PY $HERE/make_run.py $tmp/runs $R/lattices/$tag --info $tmp/lattice_info.json --name $name "$@"
  (cd $tmp && COPYFILE_DISABLE=1 tar czf - runs) | $SSH "cd $R && tar xzf -"
  $SCP $HERE/job.sh rockfish:$R/runs/job.sh
  $SSH "ls $R/runs; head -5 $R/runs/$name/input.params"
  rm -rf $tmp
  ;;
submit)
  name=${2:?name}; shift 2
  $SSH "cd $R/runs && sbatch --job-name=nl_$name $* job.sh $name"
  ;;
chain)
  name=${2:?name}; jobs=${3:?number of jobs}; shift 3
  [[ $jobs == <1-> ]] || { echo "chain: <jobs> must be a positive integer"; exit 1; }
  $SSH "cd $R/runs && grep -Eq '^(checkpointOutputFile|checkpointFile)[ =]' $name/input.params || echo 'NOTE: $name/input.params names no checkpoint (push it with --checkpoint-steps): the chain will end after one job'; sbatch --job-name=nl_$name --export=ALL,CHAIN=$((jobs - 1)) $* job.sh $name"
  ;;
seed)
  name=${2:?name}; new=${3:?new name}; shift 3
  $SCP $HERE/make_seed.py rockfish:$R/make_seed.py
  $SCP $HERE/job.sh rockfish:$R/runs/job.sh
  $SSH "cd $R/runs && [ -d $name ] && [ ! -e $new ] || { echo 'seed: runs/$name must exist and runs/$new must not'; exit 1; }; python3 $R/make_seed.py $name $new $* && tail -8 $new/input.params && ls -la $new"
  ;;
status)
  $SSH "squeue -u yying7 -o '%.10i %.26j %.9P %.8T %.11M %.11l %R' | grep -v ' tar_'; cd $R/runs && for d in */; do d=\${d%/}; echo \"== \$d: heartbeat (epoch iteration,monomers) \$(tail -1 \$d/timing.txt 2>/dev/null) | iteration,monomers,E_bond,E_lattice \$(tail -1 \$d/inputassembly.csv 2>/dev/null | cut -d, -f1,2,6,7) | diverged \$(grep -ci diverged \$d/run.log 2>/dev/null) | checkpoint \$(date -r \$d/run.ckpt +%m-%dT%H:%M 2>/dev/null) \$(cat \$d/done.txt 2>/dev/null) | \$(tail -1 \$d/time.txt 2>/dev/null)\"; done"
  ;;
pull)
  dest=${2:?local dir}
  mkdir -p $dest
  $SSH "cd $R/runs && tar czf - */input.params */run.log */time.txt */timing.txt */inputassembly.csv */done.txt slurm-*.out 2>/dev/null" | tar xzf - -C $dest
  ls $dest
  ;;
frames)
  name=${2:?name}; dest=${3:?local dir}
  # A running job is in the middle of a frame: keep the frames before the last one in
  # meshpointinput.csv (all of them once time.txt says the run is over) and the proteins rows of
  # those iterations. The snapshot is made beside the runs, not in the run's folder.
  $SSH "set -e; cd $R/runs/$name; S=$R/snapshots/$name; rm -rf \$S; mkdir -p \$S
    n=\$(wc -l < meshpointinput.csv); [ -f time.txt ] || n=\$((n - 1))
    every=\$(awk '\$1 == \"meshpointOutputInterval\" {print \$3}' input.params)
    last=\$(( (n - 1) * every ))
    head -n \$n meshpointinput.csv > \$S/meshpointinput.csv
    awk -F, -v last=\$last 'NR == 1 {w = NF; print; next} NF == w && \$1 <= last' inputproteins.csv > \$S/inputproteins.csv
    awk -F, -v last=\$last 'NR == 1 || \$1 <= last' inputassembly.csv > \$S/inputassembly.csv
    cp -p input.params inputface.csv inputvertex_type_begin.csv timing.txt \$S/; cp -p time.txt \$S/ 2>/dev/null || true
    # a periodic or flipping run: the mesh's vertex and face types, the box log, and the
    # connectivity written beside every frame in which it changed
    cp -p inputmesh_vertices.csv inputmesh_faces.csv \$S/ 2>/dev/null || true
    [ -f inputbox.csv ] && awk -F, -v last=\$last 'NR == 1 || \$1 <= last' inputbox.csv > \$S/inputbox.csv
    for f in inputface_*.csv; do [ -f \$f ] || continue; i=\${f#inputface_}; i=\${i%.csv}; [ \$i -le \$last ] && cp -p \$f \$S/; done
    echo \"$name: \$n frames, to iteration \$last, \$(tail -1 \$S/inputassembly.csv | cut -d, -f2) monomers\" | tee \$S/snapshot.txt
    du -sh \$S" 
  mkdir -p $dest
  $SSH "cd $R/snapshots && tar czf - $name" | tar xzf - -C $dest
  remote=$(awk '$1 == "scaffoldingFileName" {print $3}' $dest/$name/input.params); remote=${remote:h}
  lattice=${4:-$HOME/slimed_runs/gag_nerdss/lattice_${remote:t}}
  [ -f $lattice/lattice.csv ] || { echo "no local lattice at $lattice"; exit 1; }
  cp -p $dest/$name/input.params $dest/$name/input.params.cluster
  sed -i '' "s|$remote/|${lattice:A}/|" $dest/$name/input.params
  grep -E "^(scaffoldingFileName|idealizedProteinLatticeFileName)" $dest/$name/input.params
  ls -la $dest/$name
  ;;
*)
  sed -n '2,/^set -e/p' $0 | sed '$d'
  ;;
esac
