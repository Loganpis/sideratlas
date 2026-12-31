#!/bin/sh
# Build the orbit edition using only the two shared fonts and the Fixed A0 asset.
set -eu
cd "$(dirname "$0")"
mode=${1:-check}
case "$mode" in
  check|exact|preview|film) ;;
  *) echo 'Usage: sh build.sh [check|exact|preview|film]' >&2; exit 2 ;;
esac
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
unset PYTHONOPTIMIZE
mkdir -p inputs output
python src/inputs.py
work=$(mktemp -d "$PWD/output/run.XXXXXXXX")
printf 'Working in %s\n' "$work"
cp -R src config checks "$work/"
mkdir "$work/cache" "$work/stills" "$work/diagnostics" "$work/fonts"
cp ../../shared/fonts/lmroman10-regular.otf ../../shared/fonts/lmroman12-bold.otf "$work/fonts/"
cp inputs/SiderAtlas-No011-Fixed-A0.npz "$work/"
cd "$work"
for pair in grav2:dense rayforce:radial optical:optical; do
  "${CXX:-c++}" -O3 -std=c++17 -fPIC -shared "src/${pair%:*}.cpp" -o "cache/${pair#*:}.so"
done
python src/field.py
python src/replay.py
if [ "$mode" = exact ]; then
  python src/control.py --exact
else
  python src/control.py
fi
if [ "$mode" = preview ] || [ "$mode" = film ]; then
  python src/shoot.py preview
  python src/check_orbit.py preview
fi
if [ "$mode" = film ]; then
  python src/shoot.py finish
  python src/check_orbit.py reel
fi
printf 'Completed %s in %s\n' "$mode" "$work"
