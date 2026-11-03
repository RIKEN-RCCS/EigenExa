# EigenExa::PentaSolver (C++ port of `eigen_sx`)

Work in progress. Design decisions and the roadmap: [`doc/C++PORT.md`](../doc/C++PORT.md).

## 1. Build the Fortran reference (once)

The tests compare the port with the original Fortran EigenExa from `../src`.
Build only the library (`make -C src`; the old Fortran benchmark programs in
`benchmark*/` do not compile with recent gfortran) and **install** it:
`make -C src install` puts `lib/libEigenExa.a` and the Fortran module files
`include/*.mod` into the repository root, where CMake looks for them.

```sh
./bootstrap && ./configure && make -C src && make -C src install
```

The module files (`*.mod`) are specific to the Fortran compiler. The reference
must be built with the same Fortran compiler CMake uses below (gfortran on
macOS, ifx on the cluster).

The library itself needs no Fortran. The tests call the reference's stages
one by one (through `tests/reference/ReferenceShim.f90`); their module files
(`eigen_prd_mod.mod`, ...) are not installed, so CMake takes them from the
reference's build directory `src/` (option `EIGENEXA_REFERENCE_BUILD_DIR`):
keep that build.

The reference's C++ part includes `cblas.h` and `lapacke.h` (unless built
with MKL). If they are not on the default include path, pass their directory
as `LAPACK_INC_DIR=...` to `configure` (not via `CFLAGS`, which would replace
configure's default flags, including `-fopenmp`).

## 2. Configure, build, test

### macOS (development)

Apple clang has no OpenMP of its own, so on macOS everything is built with
Homebrew GCC: the Fortran reference, the port and the tests. Open MPI's
wrappers are switched to GCC with `OMPI_CXX`. Use the GCC version whose
gfortran Open MPI was built with (`mpifort --showme:command` shows it;
the commands below assume GCC 16).

BLAS/LAPACK come from Homebrew OpenBLAS, not Accelerate: the reference
needs LAPACKE, which Accelerate lacks. ScaLAPACK: Homebrew `scalapack`
(built on OpenBLAS and Open MPI), or your own build.

```sh
brew install openblas scalapack
export OMPI_CXX=g++-16          # mpicxx now calls g++ instead of clang

# Fortran reference (repository root). Apple's linker does not accept the
# GNU options used for the shared library, and only the static one is needed.
./bootstrap
./configure --disable-shared-library LAPACK_INC_DIR=$(brew --prefix openblas)/include
make -C src && make -C src install

# Port and tests:
CC=gcc-16 CXX=g++-16 FC=$(mpifort --showme:command) \
cmake -S cpp -B cpp/build \
      -DCMAKE_PREFIX_PATH="$(brew --prefix openblas);$(brew --prefix scalapack)"
cmake --build cpp/build -j
ctest --test-dir cpp/build --output-on-failure
```

If you use your own ScaLAPACK, pass it as
`-DEIGENEXA_SCALAPACK_LIBRARY=/path/to/libscalapack....` (names searched by
default: `scalapack`, `scalapack-openmpi`, `scalapack-mpich`,
`scalapack-apple`).

Known problem with Xcode 15.0: its new linker crashes on some GCC-produced
objects with `ld: Assertion failed: (resultIndex < sectData.atoms.size()),
function findAtom, file Relocations.cpp`. Either update Xcode / the Command
Line Tools, or use the old linker by adding
`-DCMAKE_EXE_LINKER_FLAGS=-Wl,-ld_classic` (reconfigure with `cmake --fresh`).
Drop the flag on newer Xcode, which deprecates it.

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
libraries, and LP64 and ILP64 MKL cannot be linked into one executable. So
ILP64 builds have no comparisons with the reference
(`-DEIGENEXA_WITH_REFERENCE=OFF`); the solver itself and its accuracy tests
work in every build.

## 3. Benchmarks

`benchmarks/benchmark_solver` runs `PentaSolver` (`--impl penta`, default) or
the Fortran reference `eigen_sx` (`--impl reference`) on a test matrix and
reports time, peak memory and (with `--check`) residual and orthogonality.
For `PentaSolver` it also reports the time of each stage. The last output
line is a machine-readable summary (`RESULT impl=penta n=... time=...
scaling=... reduction=... dc=... backtransform=... peak_rss_mib=...
residual=...`; the stage times are -1 for the reference).

```sh
mpiexec -n 4 cpp/build/benchmarks/benchmark_solver --n 4000 --check
mpiexec -n 4 cpp/build/benchmarks/benchmark_solver --impl reference --n 4000 --check
mpiexec -n 4 cpp/build/benchmarks/benchmark_solver --n 20000 --repeat 3
mpiexec -n 4 cpp/build/benchmarks/benchmark_solver --n 2000 --eigenvalues w.bin
python3 cpp/tests/python/eigenexa_check.py eigenvalues --file w.bin --n 2000 --seed 1
```

Options: `--impl penta|reference`, `--n` (default 1000), `--seed` (1),
`--magnitude M` (the test matrix times M, default 1; e.g. to exercise the
scaling),
`--order C|R`, `--mf` / `--mb` (block sizes, 48 / 128), `--repeat`, `--check`,
`--eigenvalues FILE`, `--tol-residual`, `--tol-orthogonality`,
`--check-samples K`, `--digest`.
`--check` computes the residual and the orthogonality with PDGEMM: about
twice the solve for n = 10000, far more for large n (more than 2.5 hours
for n = 33000 on 2 processes). For large runs add `--check-samples 8`: both
are then estimated from 8 random vectors in O(n^2) (seconds; the estimate
is within a small factor of the computed value, and any wrong eigenvector
shows). Compare
the two solvers on the same machine, in the same session, with the same
processes and threads. `--impl reference` exists only in builds with the
reference.

`--digest` adds 64-bit digests of the eigenvalues and of all local
eigenvectors to the summary (`digest_w=... digest_z=...`), with the build
settings that decide the bits (`integers=lp64|ilp64 contract=on|off
kernel=intel|generic`). Equal digests mean bit-for-bit equal results; they
compare only between runs with the same three settings and the same
processes and threads. To compare an ILP64 build with an LP64 build that has
the reference, configure the ILP64 build with `-DEIGENEXA_FP_CONTRACT=OFF`
(the default without the reference is `ON`).

`benchmarks/benchmark_reduction` (built with the tests) compares
`MPI_Allreduce` with the reference's hand-written sum reductions (doc
D16): a table of median times per vector length and algorithm, the
accuracy, and `RESULT` lines. For a picture of a machine, run it over all
processes and over process columns (the back-transformation's
communicator), with a few process counts, e.g. with Intel MPI:

```sh
B=cpp/build/benchmarks/benchmark_reduction
for np in 2 4 8; do
  mpiexec -n $np $B --comm all > reduction_all_np$np.txt
  mpiexec -n $np $B --comm col > reduction_col_np$np.txt
done
mpiexec -n 4 $B --comm col --omp-region   # with OMP_NUM_THREADS as in the solver runs
mpiexec -n 4 $B --comm col --cbwr          # with I_MPI_CBWR=2 on the communicator
mpiexec -n 4 $B --comm col --allocate      # work arrays per call, as the reference's C++
```

Options: `--comm all|col|row`, `--order C|R`, `--sizes N,N,...` (default
1 .. 4194304), `--repeat R`, `--algorithms allreduce,inplace,reduce_bcast,
gather,gather_kahan,tree,tree_kahan`, `--omp-region`, `--cbwr`,
`--allocate`.

In your own program, `PentaSolver::Options::logTimings = true` prints the
stage times of every `solve()` (one `INFO` line from rank 0), and
`PentaSolver::lastTimings()` returns them.

Per-stage times of the reference: build a second reference with timers and select it:

```sh
./configure --enable-timer=1 --prefix=$HOME/eigenexa-ref-timer [other options]
make -C src && make -C src install
cmake -S cpp -B cpp/build-timer ... -DEIGENEXA_REFERENCE_PREFIX=$HOME/eigenexa-ref-timer
```

The reference then prints `TRD-BLK` (reduction), `D&C` and `TRDBAK`
(back-transformation) lines with times in seconds.

## 4. Options

| Option                               | Default                         | Meaning |
|--------------------------------------|---------------------------------|---------|
| `EIGENEXA_MATH_BACKEND`              | `MKL` if `MKLROOT` set, else `Generic` | Provider of BLAS/LAPACK/ScaLAPACK |
| `EIGENEXA_ILP64`                     | `OFF`                           | 64-bit integers in BLAS/LAPACK/ScaLAPACK (MKL only) |
| `EIGENEXA_WITH_REFERENCE`            | `ON`                            | Build the tests and benchmarks that compare with the Fortran reference (the library itself needs no Fortran) |
| `EIGENEXA_REFERENCE_PREFIX`          | repository root                 | Where `lib/libEigenExa.a` and `include/*.mod` are |
| `EIGENEXA_REFERENCE_BUILD_DIR`       | `../src`                        | Build directory of the reference (module files of its stages) |
| `EIGENEXA_REFERENCE_EXTRA_LIBRARIES` | empty                           | Extra libraries the reference needs on some platforms (see below) |
| `EIGENEXA_SCALAPACK_LIBRARY`         | searched                        | ScaLAPACK library (Generic backend) |
| `BLA_VENDOR`                         | `OpenBLAS` on macOS, else any   | BLAS/LAPACK vendor for FindBLAS (Generic backend) |
| `EIGENEXA_FP_CONTRACT`               | `AUTO`                          | Fusing `a * b + c` into FMA within an expression: `AUTO` = `OFF` with the reference (bit-for-bit tests), `ON` without it; FMA needs a target that has it, e.g. `-DCMAKE_CXX_FLAGS=-march=native` (`-xHost` for icpx). Never reassociates (doc D18) |
| `EIGENEXA_REDUCTION_KERNEL`          | `AUTO`                          | Variant of the reduction's matrix-vector kernel: `INTEL` or `GENERIC`, as the reference's `eigen_prd_t2.F` compiled by ifort/ifx or by other compilers (gfortran). `AUTO` = that of the reference's Fortran compiler (bit-for-bit tests), `INTEL` without the reference (doc D20) |
| `EIGENEXA_TEST_NPROCS`               | `1;2;4`                         | Process counts every MPI test runs with (grids 1x1, 1x2, 2x2) |
| `EIGENEXA_PYTHON_TESTS`              | `ON`                            | Tests comparing with Python/numpy (numpy required) |
| `EIGENEXA_LARGE_TESTS`               | `OFF`                           | Also test MPI messages above 2^31 elements (about 2.2 GB per process; `ctest -L large`) |
| `Python3_EXECUTABLE`                 | first `python3` found           | Python used by these tests |
| `EIGENEXA_TEST_OVERSUBSCRIBE`        | `ON` with Open MPI, else `OFF`  | Pass `--oversubscribe` to `mpiexec` in the tests (some run up to 20 processes; only Open MPI needs and accepts the flag) |
| `MPIEXEC_PREFLAGS`                   | empty                           | Extra `mpiexec` flags for tests |

Tests run with `OMP_NUM_THREADS=1` per process. The configure output shows
whether the MPI library has the MPI-4 large-count functions
(`MPI large count = 1`); without them, messages above 2^28 elements are sent
in chunks. The tests `large_leading_dimension.np1`, `.np2` and `.np4` pass leading
dimensions beyond 2^31 elements per local array: they map two arrays of
about 16 GiB per process as virtual memory (only a few MiB are touched) and
are reported as skipped where the system refuses such mappings (Linux with
`vm.overcommit_memory = 2`). Tests that compare with
Python (`tests/python/`) need Python 3 with numpy. CMake uses the first
`python3` on `PATH` (or the active virtual environment); if that one has no
numpy, configuring stops with an error. Point CMake to the right Python with
`-DPython3_EXECUTABLE=$(which python3)`, or switch these tests off with
`-DEIGENEXA_PYTHON_TESTS=OFF`.

## 5. Tested configurations

| Platform | Compilers | MPI | Math | Status |
|----------|-----------|-----|------|--------|
| Ubuntu 24.04 (Claude's sandbox) | GCC 13.3, gfortran 13.3 | Open MPI 4.1.6 | OpenBLAS + ScaLAPACK 2.2.1 | passes |
| Ubuntu 24.04 (Claude's sandbox) | GCC 13.3, gfortran 13.3 | Open MPI 4.1.6 | MKL 2026.1, LP64 and ILP64 | passes |
| macOS 14, Xcode 15.0 (Kon) | GCC 16 (g++, gfortran) | Open MPI | OpenBLAS + ScaLAPACK (Homebrew) | passes (with `-Wl,-ld_classic`) |
| Linux (Kon) | ICPX, ifx (oneAPI) | Intel MPI | MKL 2026.1, LP64 | passes |
| Linux (Kon) | ICPX (oneAPI) | Intel MPI | MKL 2026.1, ILP64 | passes |

The reference's C++ part calls LAPACK's `dlanst`/`slanst` by their C names
(no trailing underscore), which MKL exports but OpenBLAS does not. CMake
detects this and then adds two forwarding functions
(`tests/reference/ReferenceLapackAliases.f90`) to the tests. Likewise, if the
LAPACK found lacks LAPACKE (e.g. Ubuntu's OpenBLAS), `liblapacke` is added.
Both concern only the reference, not the port.

## 6. Install and link

```sh
cmake --install build --prefix lib
```

installs the static library `lib/libEigenExaPenta.a` (`lib64/` on some Linux
distributions) and the public headers `include/EigenExa/*.hpp`. The reference
is not needed for this: a build configured with
`-DEIGENEXA_WITH_REFERENCE=OFF` installs the same library. The install prefix
can also be set when configuring (`-DCMAKE_INSTALL_PREFIX=...`; the configure
output shows it).

A program includes `EigenExa/PentaSolver.hpp` (C++17 or later) and is
compiled and linked with:

- the same MPI and the same C++ compiler family as the library (its OpenMP
  runtime: GCC's `libgomp`, Intel's `libiomp5`), through the MPI compiler
  wrapper;
- the OpenMP flag also when linking (`-fopenmp`, `-qopenmp` with icpx);
- after `-lEigenExaPenta`: ScaLAPACK, then BLAS/LAPACK (with MKL: ScaLAPACK,
  the MKL libraries and MKL's BLACS for the MPI used), with the same
  integer interface as the library (LP64, or ILP64 if it was configured
  with `-DEIGENEXA_ILP64=ON`; `EigenExa::Version::buildInfo()` says which);
- optionally `-DOMPI_SKIP_MPICXX -DMPICH_SKIP_MPICXX`, which keep MPI's
  deprecated C++ bindings (and their warnings) out of `mpi.h`.

The configure output names the math libraries the build found (`math
backend`, the ScaLAPACK library or the MKL interface and BLACS). Examples,
with `EIGENEXA = lib`:

Linux, Intel oneAPI (icpx, Intel MPI, MKL; dynamic MKL as the CMake build,
OpenMP-threaded MKL):

```make
CXXFLAGS = -std=c++20 -O3 -qopenmp -I$(EIGENEXA)/include
MKL      = -L$(MKLROOT)/lib -lmkl_scalapack_lp64 -Wl,--no-as-needed \
           -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -lmkl_blacs_intelmpi_lp64 \
           -liomp5 -lpthread -lm -ldl
main: main.cpp
	mpiicpx $(CXXFLAGS) main.cpp -o main -L$(EIGENEXA)/lib -lEigenExaPenta $(MKL)
```

For an ILP64 build, `_ilp64` instead of `_lp64` in the three MKL library
names. Older oneAPI versions keep the libraries in `$(MKLROOT)/lib/intel64`.
Static MKL works too (`-Wl,--start-group ... -Wl,--end-group` with the `.a`
files); Intel's link line advisor gives the line for other combinations.

Linux, GCC, Open MPI, OpenBLAS and ScaLAPACK (Ubuntu's packages; tested in
Claude's sandbox):

```make
CXXFLAGS = -std=c++20 -O3 -fopenmp -I$(EIGENEXA)/include
main: main.cpp
	mpicxx $(CXXFLAGS) main.cpp -o main -L$(EIGENEXA)/lib -lEigenExaPenta \
	       -lscalapack-openmpi -lopenblas
```

macOS, Homebrew (GCC, Open MPI, OpenBLAS, ScaLAPACK; Open MPI's `mpicxx`
using Homebrew's `g++`, e.g. `OMPI_CXX=g++-16`):

```make
CXXFLAGS = -std=c++20 -O3 -fopenmp -I$(EIGENEXA)/include
main: main.cpp
	mpicxx $(CXXFLAGS) main.cpp -o main -L$(EIGENEXA)/lib -lEigenExaPenta \
	       -L$(shell brew --prefix scalapack)/lib -lscalapack \
	       -L$(shell brew --prefix openblas)/lib -lopenblas
```

With Xcode 15's linker, `-Wl,-ld_classic` may be needed (section 5).

The example program `examples/example.cpp` (the smallest complete program:
solver, layout, the local part of a matrix, `solve`, a check of the
eigenvalues against the trace and the Frobenius norm) comes with a
`Makefile` with these lines (`make linux-mkl` (ILP64 by default,
`INTEGERS=lp64` for an LP64 library), `make linux-generic`, `make macos`,
then `make run`; `EIGENEXA=...` for the install prefix, default `../lib`).
CMake also builds it in the build tree (`build/examples/example`), and CTest
runs it (`example.np*`).

A library linked with BLAS/LAPACK/ScaLAPACK of the other integer width (an
ILP64 build with LP64 MKL, or the other way round) stops when the solver is
created, with a message naming the library and the fix, instead of crashing
later (`ProcessGrid` checks LAPACK, BLACS and ScaLAPACK; design D32).
