#!/bin/bash
# Q42: benchmark_solver with Netlib's dlaed4 (and dlaed5, dlaed6) instead of the math library's.
#
# Compiles the three routines of the reference LAPACK (this folder, unchanged; LICENSE.lapack) and links
# benchmarks/benchmark_solver of a configured and built build directory once more, with them ahead of the
# libraries, as benchmarks/benchmark_solver_netlib. dlamch stays the library's. Not part of the build.
#
# Usage: relink.sh BUILD_DIR FORTRAN_COMPILER [FLAGS...]
#   ILP64 build (MKL ilp64): relink.sh ../../../build-ilp64 ifx -O2 -fp-model=precise -recursive -i8
#                        or: relink.sh ../../../build-ilp64 gfortran -O2 -frecursive -fdefault-integer-8
#   LP64 build:              relink.sh ../../../build ifx -O2 -fp-model=precise -recursive
# -fp-model=precise: ifx's default model is fast; the reference LAPACK assumes IEEE arithmetic.
# -recursive (-frecursive): the D&C calls dlaed4 from several OpenMP threads at once; without it ifx may keep
# the routines' local variables in static memory, shared by the threads (the reference LAPACK's own builds use
# -frecursive for the same reason).
set -euo pipefail
BUILD=$(cd "${1:?build directory}" && pwd)
FC=${2:?Fortran compiler}
shift 2
HERE=$(cd "$(dirname "$0")" && pwd)
WORK=$(mktemp -d)
for f in dlaed4 dlaed5 dlaed6; do
    "$FC" "$@" -c "$HERE/$f.f" -o "$WORK/$f.o"
done
ld -r -o "$BUILD/netlib_dlaed456.o" "$WORK"/dlaed4.o "$WORK"/dlaed5.o "$WORK"/dlaed6.o
rm -r "$WORK"
cd "$BUILD/benchmarks"
LINK=CMakeFiles/benchmark_solver.dir/link.txt
grep -q -- " -o benchmark_solver " "$LINK" || { echo "relink.sh: unexpected $LINK" >&2; exit 1; }
sed "s| -o benchmark_solver | $BUILD/netlib_dlaed456.o -o benchmark_solver_netlib |" "$LINK" | sh
echo "built $BUILD/benchmarks/benchmark_solver_netlib; its dlaed4:"
nm benchmark_solver_netlib | grep -i " dlaed[456]_\?$" || true
