#!/bin/sh
# Run in a fresh temporary directory. No external graph files are needed.
set -eu
src=$(cd "$(dirname "$0")" && pwd)
dst=$(mktemp -d "${TMPDIR:-/tmp}/subseven.XXXXXX")
trap 'rm -rf "$dst"' EXIT
cd "$dst"
for name in cores repair small; do
   c++ -std=c++17 -O3 "$src/$name.cpp" -o "$name"
done
./cores 11 16 4 sub11.txt
./cores 14 21 5 sub14.txt
./small
./cores 10 -1 4 r10.txt
./cores 16 -1 6 r16.txt
./cores 13 -1 5 h13.txt
./cores 12 16 5 x13.txt
./cores 19 -1 7 h19.txt
./cores 14 17 6 u19.txt
./cores 20 26 8 u25.txt
python3 -B "$src/prepare.py"
for f in h13 x13 t17 h19 u19 h25 u25; do ./repair "$f.txt"; done
