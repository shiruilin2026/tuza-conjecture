#!/bin/sh
# Run from the extracted archive. Keep assertions on in both languages.
set -eu
cd "$(dirname "$0")"/..
here=$PWD
tmp=$(mktemp -d "$here"/rerun.XXXXXXXX)
trap 'rm -rf "$tmp"' EXIT
cpp() { c++ -std=c++17 -O3 "$here/$1.cpp" -o "$tmp/$(basename "$1")"; }
if [ "$#" -eq 0 ];then set -- prices; fi
case "$1" in
prices)
 for f in audit/verify_refinement audit/verify_sharper audit/verify_permissions \
     universal/review_sharp universal/heads_direct core/regular_cut audit/sixty \
     core/bound56 core/ledger universal/conditional12 universal/singleton \
     universal/obstruction bare/verify_bare;do
   echo "== $f =="
   python3 -B "$f.py"
 done
 ;;
links)
 cpp census/links
 cpp extension/verify_links_alt
 "$tmp/links" 3
 "$tmp/links" 4
 "$tmp/verify_links_alt"
 sh extension/fractional/run.sh
 ;;
sparse)
 sh sparse/verified/run.sh
 python3 -B sparse/delete7.py
 ;;
mixed)
 sh mixed/verify.sh all
 ;;
components)
 for f in graphs pure one nine tie_alt paths; do cpp "census/$f";done
 cd "$tmp"
 ./graphs 10 graph
 ./one
 ./nine
 ./pure 10 graph
 ./paths 10
 ./tie_alt 3 10
 ;;
bare)
 cpp bare/census/graphs
 cpp bare/census/all_bare
 cd "$tmp"
 ./graphs 10 graph
 ./all_bare 10
 ;;
eleven)
 cpp census/graphs
 cpp census/fast11
 cd "$tmp"
 ./graphs 10 graph
 ./fast11 3 11 0 5500000 >early.log &
 a=$!
 ./fast11 3 11 5500000 9400000 >middle.log &
 b=$!
 ./fast11 3 11 9400000 11500000 >late.log &
 c=$!
 ./fast11 3 11 11500000 12005168 >last.log
 wait "$a"
 wait "$b"
 wait "$c"
 cat early.log middle.log late.log last.log
 ;;
*) echo 'Choose prices, links, sparse, mixed, components, bare, or eleven.'; exit 2;;
esac
echo "$1 checks complete"
