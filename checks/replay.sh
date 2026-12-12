#!/bin/sh
set -eu
cd "$(dirname "$0")"/..
case "${1:-}" in
main)
cd Tuza_Certificates
sh latest/run.sh
;;
sparse)
tmp=$(mktemp -d "${TMPDIR:-/tmp}/tuza-sparse.XXXXXXXX")
trap 'rm -rf "$tmp"' EXIT
cp Tuza_Sparse_Certificates/* "$tmp/"
cd "$tmp"
python3 -B verify.py
c++ -std=c++17 -O3 reduce_59gen.cpp -o reduce_59gen
./reduce_59gen > reduce_59.inputs
python3 -B reduce_59_all.py
c++ -std=c++17 -O3 reduce_jointgen.cpp -o reduce_jointgen
./reduce_jointgen 11 > reduce_jointgen.log
python3 -B reduce_density137.py
python3 -B audit_sparse_profiles.py .
c++ -std=c++17 -O3 audit_sparse59.cpp -o audit_sparse59
./audit_sparse59 reduce_59.inputs reduce_59_all.certs
c++ -std=c++17 -O3 audit_kfree.cpp -o audit_kfree
./audit_kfree reduce_jointgen.log
;;
*) echo 'Choose main or sparse.' >&2; exit 2 ;;
esac
echo "$1 checks complete"
