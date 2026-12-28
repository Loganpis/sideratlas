#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p cache
CXX=${CXX:-c++}
"$CXX" -std=c++17 -O3 -fPIC -shared src/ray.cpp -o cache/physics.so
"$CXX" -std=c++17 -O3 -fPIC -shared src/refine.cpp -o cache/refine.so
if [ "${1:-}" = optics ]; then exit 0; fi
pin=24c23b9f6954db015870caa262f9f5dc23e177cf
source=cache/athena-$pin.tar.gz
if [ ! -f "$source" ]; then
  curl -fLsS "https://codeload.github.com/morganemacleod/MM-athena-public-version/tar.gz/$pin" -o "$source.part"
  mv "$source.part" "$source"
fi
python3 -c 'import sys,hashlib
if hashlib.file_digest(open(sys.argv[1],"rb"),"sha256").hexdigest()!="50125375de34ca72c95a861139213ce1439d51c3aa7187299a28ce7d0ea0c659": sys.exit("Unverified Athena++ archive")' "$source"
work=$(mktemp -d cache/athena.XXXXXXXX)
tar -xzf "$source" -C "$work" --strip-components=1
patch -s -d "$work" -p1 < solver/inlet.patch
cp solver/defs.hpp "$work/src/"
cp solver/Makefile "$work/"
cp solver/globalwind.cpp "$work/src/pgen/"
for stage in B0 B2; do
  if [ "$stage" = B2 ]; then
    patch -s "$work/src/pgen/globalwind.cpp" < solver/radial.patch
    # Recompile the changed translation unit even on coarse timestamp filesystems.
    mv "$work/obj/globalwind.o" "$work/globalwind-parent.o"
    mv "$work/bin/athena" "$work/athena-parent"
  fi
  make -s -C "$work" -j"${JOBS:-2}" CXX="$CXX"
  cp "$work/bin/athena" "cache/$stage"
done
