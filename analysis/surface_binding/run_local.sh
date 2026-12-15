#!/bin/zsh
# Run every <root>/<name>/input.params that has no run.log yet, P at a time, one thread each,
# with a renamed copy of the binary (never the name membrane_dynamics).
#   run_local.sh <root> [P]            batch driver
#   run_local.sh --one <root> <name>   one run (what the driver calls through xargs)
# Launch the driver detached, from a Bash call (not the Terminal tab):
#   (nohup caffeinate -i run_local.sh ~/slimed_runs/surface_binding/benchmark 8 > launcher.log 2>&1 &)
BIN=${SLIMED_BIN:-$HOME/slimed_runs/surface_binding/bin/slimed_surface_bind}
if [[ $1 == --one ]]; then
  root=$2; name=$3
  cd $root/$name || exit 1
  start=$(date +%s)
  OMP_NUM_THREADS=1 $BIN 2>&1 | grep --line-buffered -v "=====ITERATION" > run.log
  echo "$name exit ${pipestatus[1]} after $(( $(date +%s) - start )) s" | tee time.txt >> $root/batch.log
  exit 0
fi
root=${1:?root}
P=${2:-6}
self=${0:A}
cd $root || exit 1
for d in */; do
  d=${d%/}
  [ -f $d/input.params ] && [ ! -f $d/run.log ] && echo $d
done | xargs -P $P -n 1 $self --one $root
echo "ALL DONE $(date)" >> $root/batch.log
