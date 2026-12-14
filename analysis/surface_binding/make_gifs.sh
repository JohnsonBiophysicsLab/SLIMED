#!/bin/zsh
# The three animations of one surface-binding run, as analysis/implicit_assembly/make_gifs.sh made
# them for the campaign: the two-panel animation (side-view cut of the limit surface with the
# monomers and their bonds, height map above the far field), the styled 3D side view and the styled
# top-down height map, about 100 frames each. Under scaffoldingBindingSite = surface the bonds end
# on each monomer's own point of the limit surface (the proteins file's bound_x/y/z).
#   make_gifs.sh <run directory> [<figures dir>]
#   make_gifs.sh --all [<figures dir>] [P]     every run of benchmark/ and mesh/, P at a time
# Output: <figures dir>/<run name>_{animation,sideview,topdown}.gif (skipped where present).
# The limit surface is subdivided to 2.5 nm on either mesh (depth 3 at lFace 20, 2 at lFace 10).
S=/Users/yue/Workspace/SLIMED/analysis
PY=/Users/yue/anaconda3/bin/python
ROOT=${SLIMED_SURFACE_RUNS:-$HOME/slimed_runs/surface_binding}
if [[ $1 == --all ]]; then
  out=${2:-$S/surface_binding/figures/gifs}; P=${3:-4}
  ls -d $ROOT/benchmark/*/ $ROOT/mesh/*/ | xargs -P $P -I{} zsh ${0:A} {} $out
  exit 0
fi
set -e
run=${1:A}; name=$(basename $run)
out=${2:-$S/surface_binding/figures/gifs}
mkdir -p $out
nfr=$(wc -l < $run/meshpointinput.csv)
stride=$(( (nfr + 99) / 100 )); [ $stride -lt 1 ] && stride=1
lface=$(grep -E "^lFace" $run/input.params | awk '{print $3}')
K=$(grep -E "^gagKsigma" $run/input.params | awk '{print $3}')
site=$(grep -E "^scaffoldingBindingSite" $run/input.params | awk '{print $3}')
res=$(grep -E "^scaffoldingBindingResolution" $run/input.params | awk '{print $3}')
flip=$(grep -E "^edgeFlipEnabled" $run/input.params | awk '{print $3}')
depth=2; [ ${lface%.*} -ge 15 ] && depth=3
title="lFace $lface nm, ${site:-vertex} bond"
[ -n "$res" ] && [ "$res" != 0 ] && title="$title on a lattice of $res intervals per edge"
[ -n "$K" ] && title="$title, K $K"
[ "$flip" = true ] && title="$title, edge flips"
[ -f $out/${name}_animation.gif ] || $PY $S/protein_assembly_inplane_animation.py $run --depth $depth --stride $stride \
    --quiet --title "$title" --output $out/${name}_animation.gif
[ -f $out/${name}_topdown.gif ]  || $PY $S/protein_assembly_styled_gifs.py topdown  $run --depth $depth --quiet --output $out/${name}_topdown.gif
[ -f $out/${name}_sideview.gif ] || $PY $S/protein_assembly_styled_gifs.py sideview $run --depth $depth --quiet --output $out/${name}_sideview.gif
echo "GIFS DONE $name"
