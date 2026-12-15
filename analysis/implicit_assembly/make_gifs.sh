#!/bin/zsh
# The three animations of one production run, in the style of the earlier assembly runs
# (docs/figures/protein_assembly_inplane_*): the two-panel animation (side-view cut of the limit
# surface with the monomers and their bonds, height map above the far field), the styled 3D side
# view (geometry) and the styled top-down height map (heatmap), each about 100 frames.
#   make_gifs.sh <run directory> [<figures dir>]
# Output: <figures dir>/<run name>_{animation,sideview,topdown}.gif (skipped where present).
set -e
S=/Users/yue/Workspace/SLIMED/analysis
PY=/Users/yue/anaconda3/bin/python
run=${1:A}; name=$(basename $run)
out=${2:-/Users/yue/Workspace/SLIMED/analysis/implicit_assembly/figures}
nfr=$(wc -l < $run/meshpointinput.csv)
stride=$(( (nfr + 99) / 100 )); [ $stride -lt 1 ] && stride=1
lface=$(grep -E "^lFace" $run/input.params | awk '{print $3}')
depth=2
[ -f $out/${name}_animation.gif ] || $PY $S/protein_assembly_inplane_animation.py $run --depth $depth --stride $stride \
    --quiet --title "$name (lFace $lface nm, implicit lattice step)" --output $out/${name}_animation.gif
[ -f $out/${name}_topdown.gif ]  || $PY $S/protein_assembly_styled_gifs.py topdown  $run --depth $depth --quiet --output $out/${name}_topdown.gif
[ -f $out/${name}_sideview.gif ] || $PY $S/protein_assembly_styled_gifs.py sideview $run --depth $depth --quiet --output $out/${name}_sideview.gif
echo "GIFS DONE $name"
