#!/bin/zsh
# The geometry of the flattenability sample runs as animations, in the style of the first
# cracked-cap run (figures/sideview.gif, figures/topdown.gif): the styled 3D side view and the
# styled top-down height map of analysis/protein_assembly_styled_gifs.py, with the lattice's own
# bond list, so a broken bond is drawn missing.
#   make_gifs.sh <run directory> [<figures dir>]
#   make_gifs.sh --all [<sample dir>] [<figures dir>] [P]   every run of <sample dir>/manifest.csv, P at a time
# Output: <figures dir>/<run name>_{sideview,topdown}.gif (skipped where present).
# Every run is drawn on one colour scale (height -7 to 14 nm above the far field) and one z range
# (-5 to 26 nm), the envelope of the sample, so the animations compare directly; the limit surface
# is subdivided three times (lFace 15).
# The interpreter is $PYTHON if set, else ~/anaconda3/bin/python, else python3.
S=${0:A:h:h}                       # the analysis/ folder this script sits under
PY=${PYTHON:-$HOME/anaconda3/bin/python}
[ -x $PY ] || PY=python3
if [[ $1 == --all ]]; then
  sample=${2:-$HOME/slimed_runs/cracked_flattenability}; out=${3:-$S/cracked_lattice/figures/gifs}; P=${4:-4}
  tail -n +2 $sample/manifest.csv | cut -d, -f1 | xargs -P $P -I{} zsh ${0:A} $sample/{} $out
  exit 0
fi
set -e
run=${1:A}; name=$(basename $run)
out=${2:-$S/cracked_lattice/figures/gifs}
mkdir -p $out
lattice=$(dirname $(grep -E "^idealizedProteinLatticeFileName" $run/input.params | awk '{print $3}'))
for view in sideview topdown; do
  [ -f $out/${name}_$view.gif ] || $PY -W ignore $S/protein_assembly_styled_gifs.py $view $run --depth 3 --quiet \
      --bonds $lattice/edges.csv --height-range -7 14 --z-range -5 26 --output $out/${name}_$view.gif
done
echo "GIFS DONE $name"
