#!/bin/zsh
# The three animations of one NERDSS-lattice run, in the style of the earlier assembly runs
# (../implicit_assembly/make_gifs.sh, ../cracked_lattice/make_gifs.sh): the styled 3D side view,
# the styled top-down height map and the two-panel animation (side-view cut + height map), each
# about 100 frames, the last frame of the trajectory included.
#   make_gifs.sh <run directory> [<figures dir>] [<tag>]
# <run directory> is a local copy (cluster.sh frames <name> <dir>), whose input.params points at
# the local lattice; the lattice bonds drawn are that lattice's edges.csv (NERDSS's own bonds).
# Output: <figures dir>/<run name>[_<tag>]_{sideview,topdown,animation}.gif and the last frame of
# each as .png. Existing files are overwritten: the run may have moved on since.
# Differences from the earlier runs, for a lattice of thousands that is 130 nm across:
#   the window is 110 nm (CROP) instead of 80, markers are a quarter of the area (MARKER).
# The whole 300 nm sheet (the mesh spans x -150..160, y -156..156): CROP=160 WINDOW=178 MARKER=0.12
# (the two-panel's map shows 0.9 of WINDOW, which defaults to CROP).
# A periodic run (the 400 nm tile): the copy faces of the image band are not drawn, the tile is
# repeated by the box of each frame to fill the window, and the box is outlined in the maps.
# Its whole box: CROP=200 WINDOW=222 MARKER=0.1.
# A close-up of the end of a run: FIRST=<trajectory frame> starts there (every frame from it if
# there are under 100), FPS sets the speed (default 12).
set -e
S=${0:A:h:h}
PY=${PYTHON:-$HOME/anaconda3/bin/python}
[ -x $PY ] || PY=python3
run=${1:A}; name=$(basename $run)
out=${2:-$S/nerdss_lattice/figures}
tag=${3:+_$3}
CROP=${CROP:-110}; MARKER=${MARKER:-0.25}; DEPTH=${DEPTH:-2}; FIRST=${FIRST:-0}; FPS=${FPS:-12}
# 256 palette colours: at 128 the dithering of the darkest heights of the map reads as monomers
COLORS=${COLORS:-256}
WINDOW=${WINDOW:-$CROP}
mkdir -p $out
lattice=$(dirname $(grep -E "^idealizedProteinLatticeFileName" $run/input.params | awk '{print $3}'))
[ -f $lattice/edges.csv ] || { echo "no edges.csv in $lattice (input.params must point at the local lattice)"; exit 1; }
nfr=$(wc -l < $run/meshpointinput.csv)
stride=$(( (nfr - FIRST + 98) / 99 )); [ $stride -lt 1 ] && stride=1
lface=$(grep -E "^lFace" $run/input.params | awk '{print $3}')
K=$(grep -E "^gagKsigma" $run/input.params | awk '{print $3}')
Kth=$(grep -E "^gagKtheta" $run/input.params | awk '{print $3}'); [ "$Kth" != "$K" ] && K="$K, Ktheta $Kth"
kind="implicit lattice step"
grep -qE "^boundaryTypeX *= *Periodic" $run/input.params && kind="periodic elastic box"
grep -qE "^edgeFlipEnabled *= *true" $run/input.params && kind="$kind, edge flips"
base=$out/${name}${tag}
for view in sideview topdown; do
  $PY -W ignore $S/protein_assembly_styled_gifs.py $view $run --depth $DEPTH --quiet --crop $CROP \
      --marker-scale $MARKER --first-frame $FIRST --fps $FPS --colors $COLORS --bonds $lattice/edges.csv --output ${base}_$view.gif
done
$PY -W ignore $S/protein_assembly_inplane_animation.py $run --depth $DEPTH --stride $stride --quiet \
    --window $WINDOW --marker-scale $MARKER --first-frame $FIRST --fps $FPS \
    --title "$name (NERDSS lattice, lFace $lface nm, K $K, $kind)" --output ${base}_animation.gif
$PY - ${base}_sideview.gif ${base}_topdown.gif ${base}_animation.gif <<'EOF'
import sys
from PIL import Image
for path in sys.argv[1:]:
    im = Image.open(path)
    im.seek(im.n_frames - 1)
    im.convert("RGB").save(path[:-4] + "_last.png")
    print(path, im.n_frames, "frames", im.size)
EOF
echo "GIFS DONE $name"
