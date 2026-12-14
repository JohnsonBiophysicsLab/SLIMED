#!/bin/zsh
# Pull the reduced npz of every run (and the small logs) from Rockfish through the control socket.
#   pull.sh [local dir]     default ~/slimed_runs/catenoid_thermal/reduced
dest=${1:-$HOME/slimed_runs/catenoid_thermal/reduced}
mkdir -p $dest
R=/scratch4/mjohn218/yying7/slimed_catenoid/runs
ssh -o BatchMode=yes -S ~/.ssh/rockfish.sock rockfish "cd $R && for d in */; do d=\${d%/}; [ -f \$d/reduced.npz ] && cp \$d/reduced.npz /tmp/cat_\$d.npz; done; cd /tmp && tar cf - cat_*.npz && rm -f /tmp/cat_*.npz" | tar xf - -C $dest
for f in $dest/cat_*.npz; do mv $f $dest/${${f:t}#cat_}; done
ls -la $dest | tail -n +2 | awk '{print $5, $9}'
