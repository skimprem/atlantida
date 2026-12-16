#!/bin/sh
# Builds the ORIGINAL programs kept in old_code/python_port_2024/src, for
# regenerating the reference outputs (make_reference.py).
#   sh tests/regression/build_original.sh OUTDIR
# Needs g++, gfortran, Python headers and pybind11 (the original C++ file
# includes pybind11 even for the command line program).
set -eu
out=${1:-build/original}
src=old_code/python_port_2024/src
mkdir -p "$out"
out=$(cd "$out" && pwd)

# atlantida: the original source compiled as is (main() and the module)
g++ -O2 $(python3 -m pybind11 --includes) "$src/atlantida.cpp" \
    $(python3-config --ldflags --embed) -o "$out/atlantida_orig"

# prolet: gfortran >= 13 rejects the formats '(a, 1xa)' of main.f90 at run
# time ("Missing comma between descriptors"); a copy with the commas added.
tmp=$(mktemp -d)
sed -e 's/1xa)/1x,a)/g' -e 's/1xf/1x,f/g' -e 's/(1xi4)/(1x,i4)/g' -e 's/1xi1/1x,i1/g' \
    "$src/main.f90" > "$tmp/main.f90"
(cd "$tmp" && gfortran -O2 -c "$OLDPWD/$src/mprolet.f90" && gfortran -O2 -c main.f90 &&
 gfortran -O2 mprolet.o main.o -o "$out/prolet_orig")
rm -rf "$tmp"
echo "built $out/atlantida_orig $out/prolet_orig"
