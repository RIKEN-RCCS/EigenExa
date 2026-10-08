# EigenExa::PentaSolver (C++ port of `eigen_sx`)

Work in progress. Design decisions and the roadmap: [`doc/C++PORT.md`](../doc/C++PORT.md).

## 1. Build the Fortran reference (once)

The tests compare the port with the original Fortran EigenExa from `../src`.
Build it as usual in the repository root, and **install** it: `make install`
puts `lib/libEigenExa.a` and the Fortran module files `include/*.mod` into the
repository root, where CMake looks for them.

```sh
./bootstrap && ./configure && make && make install
```

The module files (`*.mod`) are specific to the Fortran compiler. The reference
must be built with the same Fortran compiler CMake uses below (gfortran on
macOS, ifx on the cluster).

## 2. Configure, build, test

### macOS (development)

Apple clang has no OpenMP of its own, so on macOS everything is built with
Homebrew GCC: the Fortran reference, the port and the tests. Open MPI's
wrappers are switched to GCC with `OMPI_CXX`. Use the GCC version whose
gfortran Open MPI was built with (`mpifort --showme:command` shows it;
the commands below assume GCC 16).

```sh
export OMPI_CXX=g++-16          # mpicxx now calls g++ instead of clang

# Fortran reference (repository root):
./bootstrap && ./configure && make && make install

# Port and tests:
CC=gcc-16 CXX=g++-16 FC=$(mpifort --showme:command) \
cmake -S cpp -B cpp/build \
      -DEIGENEXA_SCALAPACK_LIBRARY=/path/to/libscalapack-apple.a
cmake --build cpp/build -j
ctest --test-dir cpp/build --output-on-failure
```

`EIGENEXA_SCALAPACK_LIBRARY` is only needed if CMake does not find the
library by itself (names searched: `scalapack`, `scalapack-openmpi`,
`scalapack-mpich`, `scalapack-apple`). If the linker complains about
compact unwind or `__eh_frame` (Xcode 15 linker with GCC objects), add
`-DCMAKE_EXE_LINKER_FLAGS=-Wl,-no_compact_unwind` (or `-Wl,-ld_classic`).

### Linux (target: Intel oneAPI)

```sh
source /opt/intel/oneapi/setvars.sh

# LP64, with the Fortran reference (A/B comparison):
CXX=icpx FC=ifx cmake -S cpp -B cpp/build-lp64 \
      -DMPI_CXX_COMPILER=mpiicpx -DMPI_Fortran_COMPILER=mpiifx
cmake --build cpp/build-lp64 -j
ctest --test-dir cpp/build-lp64 --output-on-failure

# ILP64 (64-bit integers in MKL), without the reference:
CXX=icpx cmake -S cpp -B cpp/build-ilp64 \
      -DMPI_CXX_COMPILER=mpiicpx \
      -DEIGENEXA_ILP64=ON -DEIGENEXA_WITH_REFERENCE=OFF
cmake --build cpp/build-ilp64 -j
ctest --test-dir cpp/build-ilp64 --output-on-failure
```

The MKL backend is selected by default when `MKLROOT` is set. It uses
oneMKL's own CMake configuration, so the usual MKL variables work, e.g.
`-DMKL_LINK=static` or `-DMKL_THREADING=gnu_thread` (needed with GCC).
The BLACS library is chosen to match the MPI library found
(Intel MPI / Open MPI / MPICH).

ILP64 builds cannot link the reference: the reference uses the LP64 MKL
libraries, and LP64 and ILP64 MKL cannot be linked into one executable.

## 3. Options

| Option                               | Default                         | Meaning |
|--------------------------------------|---------------------------------|---------|
| `EIGENEXA_MATH_BACKEND`              | `MKL` if `MKLROOT` set, else `Generic` | Provider of BLAS/LAPACK/ScaLAPACK |
| `EIGENEXA_ILP64`                     | `OFF`                           | 64-bit integers in BLAS/LAPACK/ScaLAPACK (MKL only) |
| `EIGENEXA_WITH_REFERENCE`            | `ON`                            | Link tests against the Fortran reference |
| `EIGENEXA_REFERENCE_PREFIX`          | repository root                 | Where `lib/libEigenExa.a` and `include/*.mod` are |
| `EIGENEXA_REFERENCE_EXTRA_LIBRARIES` | empty                           | Extra libraries the reference needs on some platforms (see below) |
| `EIGENEXA_SCALAPACK_LIBRARY`         | searched                        | ScaLAPACK library (Generic backend) |
| `EIGENEXA_TEST_NPROCS`               | `1;4`                           | Process counts every MPI test runs with |
| `MPIEXEC_PREFLAGS`                   | empty                           | Extra `mpiexec` flags for tests, e.g. `--oversubscribe` |

Tests run with `OMP_NUM_THREADS=1` per process.

## 4. Tested configurations

| Platform | Compilers | MPI | Math | Status |
|----------|-----------|-----|------|--------|
| Ubuntu 24.04 (Claude's sandbox) | GCC 13.3, gfortran 13.3 | Open MPI 4.1.6 | OpenBLAS + ScaLAPACK 2.2.1 | passes |
| Ubuntu 24.04 (Claude's sandbox) | GCC 13.3, gfortran 13.3 | Open MPI 4.1.6 | MKL 2026.1, LP64 and ILP64 | passes |
| macOS (Kon) | GCC 16 (g++, gfortran) | Open MPI | Accelerate + ScaLAPACK | to be checked |
| Linux cluster (Kon) | ICPX, ifx | Intel MPI | MKL, LP64 and ILP64 | to be checked |

With OpenBLAS, the reference does not link by itself: its C++ part
(`src/blas.hpp`) calls `dlanst`/`slanst` without the trailing underscore,
which MKL and Accelerate export but OpenBLAS does not. A two-line forwarding
object passed via `EIGENEXA_REFERENCE_EXTRA_LIBRARIES` fixes this. It concerns
only the reference, not the port.
