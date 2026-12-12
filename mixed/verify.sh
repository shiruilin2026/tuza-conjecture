#!/bin/sh
# 2026-12-12. Add "census" for order 10, "extended" for larger cone tests, "all" for both.
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d "${TMPDIR:-/tmp}/tuza-private.XXXXXXXX")
trap 'rm -rf "$out"' EXIT
python3 -B check_cones.py
python3 -B check_examples.py
for f in check_matching check_incidence; do
    c++ -std=c++17 -O3 "$f.cpp" -o "$out/$f"
    "$out/$f"
done
if [ "${1:-}" = extended ] || [ "${1:-}" = all ]; then
    for pair in "6 4" "7 3"; do
        c++ -std=c++17 -O3 -DRIM_ORDER="${pair% *}" -DMAX_CENTERS="${pair#* }" check_incidence.cpp -o "$out/check_incidence"
        "$out/check_incidence"
    done
fi
if [ "${1:-}" = census ] || [ "${1:-}" = all ]; then
    c++ -std=c++17 -O3 graphs.cpp -o "$out/graphs"
    c++ -std=c++17 -O3 check_private.cpp -o "$out/check_private"
    "$out/graphs" 10 "$out/graph"
    "$out/check_private" 10 "$out/graph"
fi
