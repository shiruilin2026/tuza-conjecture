#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmpdir=$(mktemp -d)
trap 'rm -rf "$tmpdir"' EXIT
c++ -std=c++17 -O3 gen12.cpp -o "$tmpdir/gen12"
"$tmpdir/gen12" 12 > "$tmpdir/rows12.txt"
cmp rows12.txt "$tmpdir/rows12.txt"
python3 -B degree11.py
python3 -B general.py
python3 -B audit_direct.py
