# EigenExa::PentaSolver

This is a C++ port of EigenExa's `eigen_sx`. It calculates all eigenvalues
and eigenvectors of a dense real symmetric matrix that is distributed over
the processes of an MPI communicator, with MPI between processes and OpenMP
within them: reduction to pentadiagonal form, the eigenproblem of the
pentadiagonal matrix by bisection and inverse iteration (BI2, the default)
or by the reference's divide-and-conquer, and the back-transformation. Every size, index and offset is 64-bit, so the local arrays and the
matrix are limited only by memory when the library is built for ILP64
BLAS/LAPACK/ScaLAPACK (with LP64 ones, by their 32-bit integers; section 3.5).

Version 1.0.0: all of `eigen_sx` for all eigenpairs (its mode 'A') is
ported and optimised for large runs, among others with a new kernel for the
reduction's products (at the memory bandwidth) and with BI2. The largest
run so far: `n = 575000` on 2527 cores (23 nodes) in 5.2 hours, residual
1.1e-14, orthogonality 1.2e-17 (section 5). In builds with the Fortran
reference the tests compare the port with `eigen_sx`: stage by stage, on
the same inputs and with the reference's floating-point settings (FMA
contraction off), the divide-and-conquer and the back-transformation bit
for bit (where the reference sums with `MPI_Allreduce`; by the eigenvalues
elsewhere), the reduction, whose kernel is no longer the reference's,
within rounding; the whole solver by its eigenvalues, residual and
orthogonality. Design decisions and the history of the port:
[`doc/C++PORT.md`](doc/C++PORT.md); the optimisations and the large runs:
[`doc/optimisation.md`](doc/optimisation.md).

Contents: for users, sections 1-5 (requirements, build and install, usage,
linking, performance); for developers, sections 6-10 (the Fortran
reference, tests, benchmarks, CMake options, tested configurations).

## 1. Requirements

- A C++20 compiler with OpenMP: GCC (13 or newer) or Intel oneAPI `icpx`.
  Apple clang has no OpenMP of its own; on macOS use Homebrew GCC.
- MPI (tested: Intel MPI and Open MPI), initialised by the program with at
  least `MPI_THREAD_FUNNELED` (section 3.4).
- BLAS, LAPACK and ScaLAPACK: Intel MKL (LP64 or ILP64), or OpenBLAS with
  ScaLAPACK (LP64).
- CMake 3.21 or newer.
- Only for the tests: Python 3 with numpy (or `-DEIGENEXA_PYTHON_TESTS=OFF`),
  and for the comparisons with the original the Fortran EigenExa of this
  repository (section 6). Neither is needed to build, install or use the
  library.

## 2. Build and install

Without the tests and without the reference (`BUILD_TESTING=OFF` builds the
library and the example program only; leave it out to build and run the
tests as well):

```sh
# GNU/Linux, Intel oneAPI, ILP64 MKL:
source /opt/intel/oneapi/setvars.sh
CXX=icpx cmake -S cpp -B cpp/build-ilp64 -DMPI_CXX_COMPILER=mpiicpx \
      -DEIGENEXA_ILP64=ON -DEIGENEXA_WITH_REFERENCE=OFF -DBUILD_TESTING=OFF
cmake --build cpp/build-ilp64 -j
cmake --install cpp/build-ilp64 --prefix cpp/lib

# GNU/Linux, GCC, Open MPI, OpenBLAS and ScaLAPACK (Ubuntu: libopenmpi-dev,
# libopenblas-dev, libscalapack-openmpi-dev):
cmake -S cpp -B cpp/build -DEIGENEXA_WITH_REFERENCE=OFF -DBUILD_TESTING=OFF
cmake --build cpp/build -j
cmake --install cpp/build --prefix cpp/lib

# macOS, Homebrew (brew install gcc open-mpi openblas scalapack):
export OMPI_CXX=g++-16          # Open MPI's wrappers call g++ instead of clang
CC=gcc-16 CXX=g++-16 cmake -S cpp -B cpp/build \
      -DCMAKE_PREFIX_PATH="$(brew --prefix openblas);$(brew --prefix scalapack)" \
      -DEIGENEXA_WITH_REFERENCE=OFF -DBUILD_TESTING=OFF
cmake --build cpp/build -j
cmake --install cpp/build --prefix cpp/lib
```

The install puts the static library `lib/libEigenExaPenta.a` (`lib64/` on
some GNU/Linux distributions) and the public headers `include/EigenExa/*.hpp`
under the prefix. The MKL backend is chosen when `MKLROOT` is set
(`EIGENEXA_MATH_BACKEND`, section 9); the configure output names the math
libraries found and the install prefix. With Xcode 15.0's linker, add
`-DCMAKE_EXE_LINKER_FLAGS=-Wl,-ld_classic` (section 7.1).

## 3. Usage

### 3.1 A complete program

```cpp
#include "EigenExa/PentaSolver.hpp"

#include <mpi.h>
#include <vector>

int main(int argc, char **argv)
{
    int provided = 0;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
    {
        const EigenExa::Index n = 10000;
        EigenExa::PentaSolver solver(MPI_COMM_WORLD);           // collective
        const EigenExa::LocalLayout layout = solver.layout(n);  // this process's part
        std::vector<double> a(layout.localSize()), z(layout.localSize()), w(n);
        for (EigenExa::Index j = 0; j < layout.localCols(); ++j)
        {
            for (EigenExa::Index i = 0; i < layout.localRows(); ++i)
            {
                // global element (layout.globalRow(i), layout.globalCol(j))
                a[i + j * layout.ld()] = /* A(globalRow(i), globalCol(j)) */ 0.0;
            }
        }
        solver.solve(n, a.data(), layout.ld(), w.data(), z.data(), layout.ld());  // collective
        // w: all eigenvalues, ascending, on every process; z: this process's
        // part of the eigenvectors (column j belongs to w[j]), laid out as A.
    }   // the solver is released before MPI_Finalize
    MPI_Finalize();
}
```

`examples/example.cpp` is this program in full (a symmetric test matrix,
the time, and a check of the eigenvalues against the trace and the
Frobenius norm of A), with a Makefile (section 4).

### 3.2 The interface

`EigenExa::PentaSolver` (`include/EigenExa/PentaSolver.hpp`):

- `PentaSolver(comm)`, `PentaSolver(comm, options)`: collective over
  `comm`. Duplicates the communicator (the solver's messages never mix with
  the program's) and arranges its processes in a 2D grid. One solver can
  solve any number of matrices, of any sizes.
- `layout(n)`: the `LocalLayout` of this process for an `n x n` matrix
  (section 3.3).
- `solve(n, a, lda, w, z, ldz)`: collective.
  - `a`: in, this process's part of `A`, full storage (both triangles); out,
    destroyed. At least `lda * layout(n).colCapacity()` doubles.
  - `lda`, `ldz`: at least `layout(n).ld()` (larger values are allowed;
    the padding rows of `A` are not touched).
  - `w`: out, all `n` eigenvalues in ascending order, on every process.
  - `z`: out, this process's part of the eigenvectors, in the layout of
    `A`; at least `ldz * layout(n).colCapacity()` doubles. The solver also
    uses `z` as workspace: its padding holds intermediate values afterwards.
  - `n = 0` does nothing.
- `Options`: `reductionBlockSize` (48, even), `backTransformBlockSize`
  (128), `gridOrder` (`ColumnMajor` or `RowMajor`, how ranks fill the
  grid), `pentaEigensolver` (`BisectAndInvIter`, the default, or
  `DivideAndConquer`: the method for the eigenproblem of the pentadiagonal
  matrix; BI2, bisection and inverse iteration (B I I = B I², named like
  MR³), needs memory independent of the input and gives the same
  eigenvalues and eigenvectors of it on every grid; the reference's
  divide-and-conquer needs about two more local blocks of memory; there is
  no automatic choice. BI2 suits all inputs: on a workstation it is the
  faster above n of about 6000 for most spectra and about 15000 for tight
  clusters. The divide-and-conquer pays off only for spectra known to be
  highly degenerate (many equal eigenvalues), where BI2 is slower by a
  share that falls with n: 2.6 times at 20000, a few per cent at 500000),
  `logTimings` (false; measures the times of the stages and their parts
  and prints them for every solve, with the statistics),
  `bisectAndInvIterRoundBytes` (256 MiB; BI2 only: about the memory of a
  process's vectors in one round of its exchange; from n of about 262000
  on it means fewer vectors per round and more rounds, the results stay
  the same).
- `lastTimings()`: wall-clock times of the stages of the last solve on this
  process (scaling, reduction, `pentaEigenproblem`, back-transformation,
  total; the reduction's parts in `reductionParts`: multiply, trailing,
  panel, communication; the back-transformation's in
  `backTransformationParts`: single, gather, products, allreduce, update;
  with the divide-and-conquer its parts in `divideAndConquer`: leaves,
  deflation, secular, pdgemm, sort, redistribute, and the flops of its
  `pdgemm` calls; with BI2 also its parts in `bisectAndInvIter`:
  bisection, grouping, vectors, exchange, order); measured only with
  `logTimings`, otherwise all 0.
- `PentaSolver::memoryEstimate(n, processes, threads, options)` (static):
  the memory a solve would take per process, in bytes, for the process
  with the largest peak, without allocating or communicating anything, so
  that a job can be checked before it is submitted (section 5). By part:
  `matrices` (`A` and `Z`), `eigenvalues`, `band` (the pentadiagonal
  matrix), and the workspaces of `reduction`, `pentaEigenproblem` and
  `backTransformation`; `solver()` is the band plus the largest stage,
  `peak()` everything. Not counted: the memory of MPI, BLAS, LAPACK and
  ScaLAPACK. With BI2 `inputDependent` is true: its estimate assumes that
  no group of close eigenvalues needs more than 128 vectors at once.

`EigenExa::Version::buildInfo()` (`EigenExa/Version.hpp`) describes the
build, e.g. `EigenExa::PentaSolver 1.0.0 (ILP64)`; worth logging.

### 3.3 The distribution

The grid has `rows x cols` processes, rows the largest divisor of the
number of processes `p` with `rows^2 <= p` (4 processes: `2 x 2`, 12: `3 x 4`, 2:
`1 x 2`, a prime `p`: `1 x p`). With `ColumnMajor` (the default) rank `r` sits in
grid row `r mod rows` and grid column `r div rows`.

The matrix is distributed element by element: global row `i` (0-based)
belongs to grid row `i mod rows` as local row `i div rows`, global column `j` to
grid column `j mod cols` as local column `j div cols`. Each process stores its
part column-major in an array of `ld() * colCapacity()` doubles
(`localSize()`): `ld()` is at least the number of local rows, padded
against cache thrashing; `colCapacity()` is at least the number of local
columns, enlarged because the solver also uses the arrays as workspace.
`LocalLayout` gives `localRows()`, `localCols()`, `globalRow(i)`,
`globalCol(j)` and the reverse mapping (`rowOwner`, `colOwner`,
`localRow`, `localCol`), so a program needs no formulas of its own.

### 3.4 Rules and failures

- All processes of the communicator call each collective function, with
  the same arguments where they are global (`n`, the options).
- Every process runs the same number of OpenMP threads (checked).
- MPI is initialised with at least `MPI_THREAD_FUNNELED`: the solver makes
  MPI calls only from the thread that calls it, outside its OpenMP parallel
  regions; with `MPI_THREAD_FUNNELED` that must be the main thread.
- The solver is destroyed before `MPI_Finalize` (it frees communicators).
- Errors are fatal: the solver prints one line and calls `MPI_Abort` on the
  solver's communicator, which ends the whole job. A line looks like
  `2026-10-08 10:56:12.345 [EigenExa rank 3/256] FAIL: message (code 1)`.
  Causes: a NaN or infinite element of `A`; `lda` or `ldz` below `ld()`; an
  odd reduction block size or a block size below 1; different numbers of
  threads; BLAS/LAPACK/ScaLAPACK of the other integer width than the
  library's (an ILP64 build with LP64 MKL or the other way round; checked
  when the solver is created, design D32); with LP64 libraries a size
  beyond their 32-bit integers (section 3.5); a failure of the
  divide-and-conquer; with BI2, a rare input it does not support (a
  sub-group of its safety net without a margin or wider than `eps ||T||`;
  not met in any test or run so far).

### 3.5 LP64 and ILP64

With LP64 BLAS/LAPACK/ScaLAPACK (32-bit integers), every size passed to
them must fit into 32 bits: `n` and the leading dimensions. With the
divide-and-conquer so must its local block of about `n^2 / p` doubles
(ScaLAPACK addresses it with 32-bit offsets): roughly `n^2 / p < 2^31`,
e.g. `n` up to about 46000 on one process or 65000 on two. `solve()` checks this before it starts and fails with a
message naming the size. With ILP64 libraries (`-DEIGENEXA_ILP64=ON`, MKL
only) only memory limits the size; a program then links the ILP64 MKL
libraries (section 4). With the same build settings otherwise, both give
the same results bit for bit (checked up to `n = 33000`).

## 4. Linking a program

A program includes `EigenExa/PentaSolver.hpp` (C++17 or later) and is
compiled and linked with:

- the same MPI and the same C++ compiler family as the library (its OpenMP
  runtime: GCC's `libgomp`, Intel's `libiomp5`), through the MPI compiler
  wrapper;
- the OpenMP flag also when linking (`-fopenmp`, `-qopenmp` with icpx);
- after `-lEigenExaPenta`: ScaLAPACK, then BLAS/LAPACK (with MKL:
  ScaLAPACK, the MKL libraries and MKL's BLACS for the MPI used), with the
  integer width of the library (LP64, or ILP64 if it was configured with
  `-DEIGENEXA_ILP64=ON`; `EigenExa::Version::buildInfo()` says which; a
  mismatch stops the program when the solver is created, section 3.4);
- optionally `-DOMPI_SKIP_MPICXX -DMPICH_SKIP_MPICXX`, which keep MPI's
  deprecated C++ bindings (and their warnings) out of `mpi.h`.

Examples, with `EIGENEXA` the install prefix (e.g. `cpp/lib`):

GNU/Linux, Intel oneAPI (icpx, Intel MPI, MKL; dynamic and OpenMP-threaded MKL,
as the CMake build), ILP64:

```make
CXXFLAGS = -std=c++20 -O3 -qopenmp -I$(EIGENEXA)/include
MKL      = -L$(MKLROOT)/lib -lmkl_scalapack_ilp64 -Wl,--no-as-needed \
           -lmkl_intel_ilp64 -lmkl_intel_thread -lmkl_core -lmkl_blacs_intelmpi_ilp64 \
           -liomp5 -lpthread -lm -ldl
main: main.cpp
	mpiicpx $(CXXFLAGS) main.cpp -o main -L$(EIGENEXA)/lib -lEigenExaPenta $(MKL)
```

For an LP64 library, `_lp64` instead of `_ilp64` in the three MKL library
names. Older oneAPI versions keep the libraries in `$(MKLROOT)/lib/intel64`.
Static MKL works too (`-Wl,--start-group ... -Wl,--end-group` with the `.a`
files); Intel's link line advisor gives the line for other combinations.

GNU/Linux, GCC, Open MPI, OpenBLAS and ScaLAPACK (Ubuntu's packages):

```make
CXXFLAGS = -std=c++20 -O3 -fopenmp -I$(EIGENEXA)/include
main: main.cpp
	mpicxx $(CXXFLAGS) main.cpp -o main -L$(EIGENEXA)/lib -lEigenExaPenta \
	       -lscalapack-openmpi -lopenblas
```

macOS, Homebrew (GCC, Open MPI, OpenBLAS, ScaLAPACK; Open MPI's `mpicxx`
using Homebrew's `g++`, e.g. `OMPI_CXX=g++-16`; with Xcode 15.0's linker
also `-Wl,-ld_classic`):

```make
CXXFLAGS = -std=c++20 -O3 -fopenmp -I$(EIGENEXA)/include
main: main.cpp
	mpicxx $(CXXFLAGS) main.cpp -o main -L$(EIGENEXA)/lib -lEigenExaPenta \
	       -L$(shell brew --prefix scalapack)/lib -lscalapack \
	       -L$(shell brew --prefix openblas)/lib -lopenblas
```

The example program comes with a Makefile with these lines:
`make -C cpp/examples linux-mkl` (ILP64 by default, `INTEGERS=lp64` for an
LP64 library), `linux-generic` or `macos`, then `make run` (4 processes x
2 threads, `N=10000`); `EIGENEXA=...` for the install prefix (default
`../lib`). CMake also builds it in the build tree (`examples/example`).

## 5. Performance and memory

- **Processes and threads.** Use all cores, `processes x threads = cores`,
  the same number of threads everywhere, and at most a NUMA domain's cores
  per process. On a node of two Xeon Platinum 8480+ (112 cores), 16
  processes of 7 threads were right: 64 x 28 halved the reduction's
  memory bandwidth (a process spanning NUMA domains), 100 x 1 spent 43 % of
  the reduction communicating. On an 8-core workstation 4 processes x 2
  threads. Prefer process counts with a square or nearly square grid (4,
  16, 64, 256, 361, ...); a prime count gives a `1 x p` grid.
- **Time** grows as `n^3` and is set by the memory bandwidth. The
  reduction to pentadiagonal form takes about three quarters of it: its
  products with the remaining matrix read that matrix once per pair of
  columns, at the node's full memory bandwidth. The back-transformation
  takes most of the rest, at about 60 % of the processor's FP64 peak. BI2
  costs `O(n^2)`, about 1 % at large `n`; the divide-and-conquer grows as
  `n^3 / p` (at `n = 100000` on 4 nodes 299 s against BI2's 25 s, a
  third of the total). Measured with BI2, 16 processes x 7 threads per
  node of two Xeon 8480+:

  | `n` | nodes | cores | total | reduction | back-transformation |
  |---|---|---|---|---|---|
  | 50000 | 1 | 112 | 286 s | 205 s | 56 s |
  | 100000 | 4 | 448 | 560 s | 424 s | 111 s |
  | 120000 | 16 | 1792 | 260 s | 197 s | 53 s |
  | 575000 | 23 | 2527 (361 x 7) | 18653 s (5.2 h) | 14263 s | 4233 s |

  So about `2.5e-10 n^3` core-seconds on such nodes (`n = 575000`:
  4.7e7, 12 % fewer per core than a 2024 run of the Fortran EigenExa at
  the same size on Ice Lake nodes). On the 8-core workstation (4 x 2)
  `n = 10000` takes 37.5 s with BI2 and 42.0 s with the
  divide-and-conquer. `Options::logTimings` or `lastTimings()` give the
  stages of each solve.
- **Memory** per process, in local blocks of `n^2 / p` doubles, `A` and
  `Z` included: with BI2 about 2.2 to 2.3 (`n = 575000` on 361 processes:
  14.9 GiB peak resident), with the divide-and-conquer about 4.3. Pages of
  the workspace that the solver never touches cost no physical memory.
  `PentaSolver::memoryEstimate` (section 3.2) or `benchmark_solver
  --dryrun` (section 8) give the estimate for a job, e.g.
  `benchmark_solver --dryrun --n 575000 --processes 361 --threads 7
  --memory-per-process 28.2` (17.5 GiB) from one process. It bounds the
  resident memory (the measured peak was 0.55 to 0.93 of it in the runs
  above) but leaves out MPI's own (about 300 MiB per process with 100
  processes per node).
- **Accuracy**: relative residual `||A Z - Z diag(w)||_F / ||A||_F` about
  1e-14 and orthogonality `||Z^T Z - I||_F / n` 1e-17 to 1e-16, up to
  `n = 575000` (on the clusters estimated from 16 sample vectors).
- **Compiler flags**: the build is `Release` (`-O3`) by default.
  `EIGENEXA_ARCH` (section 9) sets the target architecture of the
  library's C++ code: `NONE` (the default, the compiler's portable
  baseline), `NATIVE` (the build host) or a `-march` value such as
  `x86-64-v4` (AVX-512: Kon's workstation and the Xeon clusters; the
  runs above used `sapphirerapids`) or `x86-64-v3` (AVX2 and FMA). With a
  target that has FMA, `EIGENEXA_FP_CONTRACT` (section 9) lets `a * b + c`
  be fused, and
  `std::fma` (the double-double arithmetic of BI2) is one instruction
  instead of a library call. All nodes of a run must execute the same
  binary on the same kind of processor.

---

The following sections are for developing the port: the comparison with
the original Fortran EigenExa, the tests and the benchmarks.

## 6. The Fortran reference (developers; build once)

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

## 7. Build and test with the reference

### 7.1 macOS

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
# On Apple silicon (ARM) instead, with contraction off (see below):
F="-g -fopenmp -fbacktrace -rdynamic -O3 -ffp-contract=off"
./configure --disable-shared-library LAPACK_INC_DIR=$(brew --prefix openblas)/include \
    FFLAGS="$F -fallow-argument-mismatch" FCFLAGS="$F -fallow-argument-mismatch" CFLAGS="$F -Wall"
make -C src && make -C src install

# Port and tests:
CC=gcc-16 CXX=g++-16 FC=$(mpifort --showme:command) \
cmake -S cpp -B cpp/build \
      -DCMAKE_PREFIX_PATH="$(brew --prefix openblas);$(brew --prefix scalapack)"
cmake --build cpp/build -j
ctest --test-dir cpp/build --output-on-failure
```

The tests compare the port with the reference bit for bit, and with the
reference CMake builds the port without contraction to fused multiply-add
(`EIGENEXA_FP_CONTRACT`, section 9). The reference's own flags must do the
same: on x86-64 without `-march` there is no FMA to contract to, but ARM
always has it, and gfortran contracts by default (`-ffp-contract=fast`).
So on Apple silicon the reference gets `-ffp-contract=off`, as above;
otherwise the divide-and-conquer's lockstep tests (`divide_and_conquer.*`)
fail from `formZ` on. Passing `FFLAGS`, `FCFLAGS` and `CFLAGS` replaces
configure's defaults, so they are given in full; the few files built at
`-O0` need nothing (GCC does not contract without optimisation).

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

### 7.2 GNU/Linux (Intel oneAPI)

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

## 8. Benchmarks

`benchmarks/benchmark_solver` runs `PentaSolver` (`--impl penta`, default) or
the Fortran reference `eigen_sx` (`--impl reference`) on a test matrix and
reports time, peak memory and (with `--check`) residual and orthogonality.
The last output line is a machine-readable summary (`RESULT impl=penta
penta_eigensolver=dc n=... time=... peak_rss_mib=... residual=...`). With
`--log-timings` (`Options::logTimings`: `PentaSolver` measures its times
only then) it also reports the time of each stage, and the summary adds
`scaling=... reduction=... penta_eigenproblem=... backtransform=...` (-1
for the reference) and the reduction's parts (`red_multiply=...
red_trailing=... red_panel=... red_comm=...`: v := A u, the trailing
update, the rest of the panel work, and all MPI calls with the waiting for
slower processes; the compute parts without their communication) and the
back-transformation's (`bt_single=... bt_gather=... bt_products=...
bt_allreduce=... bt_update=...`: the reflectors applied one by one, the
gather of each block of reflectors, S and W, their sums, and the update of
Z); with the divide-and-conquer also its parts (`dc_leaves=...
dc_deflation=... dc_secular=... dc_pdgemm=... dc_pdgemm_gflop=...
dc_sort=... dc_redistribute=...`, the GFLOP of its `pdgemm` calls), and
the rates of `optimisation.md` 5.2.1 (`red_gflops=... red_trailing_gflops=...
red_multiply_gbs=... bt_gflops=... dc_pdgemm_gflops=...`). `--bandwidth`
adds the memory bandwidth of the run's configuration (`bandwidth_gbs=...`:
a triad over 3 x 32 MiB per thread in every process and thread at once,
after the solves), to compare with `red_multiply_gbs`. The pentadiagonal T
is solved by bisection and inverse iteration (BI2, the library's default),
or with `--penta-eigensolver dc` by the divide-and-conquer
(`PentaSolver::Options::pentaEigensolver`); with `--log-timings` the summary
adds the times of BI2's parts (`bi2_bisection=... bi2_grouping=...
bi2_vectors=... bi2_exchange=... bi2_order=...`) or of the D&C's.

```sh
mpiexec -n 4 cpp/build/benchmarks/benchmark_solver --n 4000 --check --log-timings
mpiexec -n 4 cpp/build/benchmarks/benchmark_solver --n 4000 --check --penta-eigensolver dc --log-timings
mpiexec -n 4 cpp/build/benchmarks/benchmark_solver --impl reference --n 4000 --check
mpiexec -n 4 cpp/build/benchmarks/benchmark_solver --n 20000 --repeat 3
mpiexec -n 4 cpp/build/benchmarks/benchmark_solver --n 2000 --eigenvalues w.bin
python3 cpp/tests/python/eigenexa_check.py eigenvalues --file w.bin --n 2000 --seed 1
```

Options: `--impl penta|reference`, `--penta-eigensolver dc|bi2` (bi2; dc
with `--impl reference`),
`--n` (default 1000), `--seed` (1),
`--magnitude M` (the test matrix times `M`, default 1; e.g. to exercise the
scaling),
`--order C|R`, `--mf` / `--mb` (block sizes, 48 / 128), `--repeat`, `--check`,
`--eigenvalues FILE`, `--tol-residual`, `--tol-orthogonality`,
`--check-samples K`, `--digest`, `--bandwidth` (the triad's memory
bandwidth), `--log-timings` (stage times and
statistics, among them the reduction's dependent pairs, C12, and the
D&C's deflation per level of merges, N4), `--spectrum FAMILY`
(instead of the test matrix, a matrix with known eigenvalues from the
tests' families, e.g. `cluster_1e-14`, `double`, `degenerate`,
`all_scales`; adds the eigenvalue error against them),
`--bi2-round-mib M` (`Options::bisectAndInvIterRoundBytes` in MiB),
`--dryrun` (no solve: the memory estimate per process by part,
`PentaSolver::memoryEstimate`; with `--processes P` and `--threads T` for
another job than the run's own, and `--memory-per-process GIB` to check that
it fits: exit code 1 if not).
`--check` computes the residual and the orthogonality with PDGEMM: about
twice the solve for `n = 10000`, far more for large `n` (more than 2.5 hours
for `n = 33000` on 2 processes). For large runs add `--check-samples 8`: both
are then estimated from 8 random vectors in `O(n^2)` (seconds; the estimate
is within a small factor of the computed value, and any wrong eigenvector
shows). Compare
the two solvers on the same machine, in the same session, with the same
processes and threads. `--impl reference` exists only in builds with the
reference.

`--digest` adds 64-bit digests of the eigenvalues and of all local
eigenvectors to the summary (`digest_w=... digest_z=...`), with the build
settings that decide the bits (`integers=lp64|ilp64 contract=on|off
arch=...`, the last `EIGENEXA_ARCH`). Equal digests mean bit-for-bit equal results; they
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

`benchmarks/benchmark_count` (built with the tests, one process) times the
eigenvalue count of BI2's bisection one shift at a time against 2, 4 and
8 shifts at a time (`countBatch`), in ns per row and shift, and fails if a
batched count differs. The batched kernel gains mostly where the compiler
vectorises it, so build with the flags of real runs (e.g.
`-DCMAKE_CXX_FLAGS=-march=native`):

```sh
cpp/build/benchmarks/benchmark_count                 # n = 4000, 512 shifts, fastest of 5
cpp/build/benchmarks/benchmark_count --n 20000 --repeat 9
```

In your own program, `PentaSolver::Options::logTimings = true` measures the
stage times of every `solve()`, prints them (one `INFO` line from rank 0),
and `PentaSolver::lastTimings()` returns them (without `logTimings` they are
not measured: all 0).

Per-stage times of the reference: build a second reference with timers and select it:

```sh
./configure --enable-timer=1 --prefix=$HOME/eigenexa-ref-timer [other options]
make -C src && make -C src install
cmake -S cpp -B cpp/build-timer ... -DEIGENEXA_REFERENCE_PREFIX=$HOME/eigenexa-ref-timer
```

The reference then prints `TRD-BLK` (reduction), `D&C` and `TRDBAK`
(back-transformation) lines with times in seconds.

## 9. CMake options

| Option                               | Default                         | Meaning |
|--------------------------------------|---------------------------------|---------|
| `CMAKE_INSTALL_PREFIX`               | `/usr/local`                    | Where `cmake --install` puts the library and headers (or `--prefix`) |
| `BUILD_TESTING`                      | `ON`                            | Build the tests and benchmarks (CTest); `OFF`: the library and the example only |
| `EIGENEXA_MATH_BACKEND`              | `MKL` if `MKLROOT` set, else `Generic` | Provider of BLAS/LAPACK/ScaLAPACK |
| `EIGENEXA_ILP64`                     | `OFF`                           | 64-bit integers in BLAS/LAPACK/ScaLAPACK (MKL only) |
| `EIGENEXA_WITH_REFERENCE`            | `ON`                            | Build the tests and benchmarks that compare with the Fortran reference (the library itself needs no Fortran) |
| `EIGENEXA_REFERENCE_PREFIX`          | repository root                 | Where `lib/libEigenExa.a` and `include/*.mod` are |
| `EIGENEXA_REFERENCE_BUILD_DIR`       | `../src`                        | Build directory of the reference (module files of its stages) |
| `EIGENEXA_REFERENCE_EXTRA_LIBRARIES` | empty                           | Extra libraries the reference needs on some platforms (see below) |
| `EIGENEXA_SCALAPACK_LIBRARY`         | searched                        | ScaLAPACK library (Generic backend) |
| `BLA_VENDOR`                         | `OpenBLAS` on macOS, else any   | BLAS/LAPACK vendor for FindBLAS (Generic backend) |
| `EIGENEXA_ARCH`                      | `NONE`                          | Target architecture of the library's C++ code (`-march`): `NONE` (compiler default; on x86-64 no FMA), `NATIVE` (the build host), or a `-march` value, e.g. `x86-64-v3`, `x86-64-v4`; checked at configure time. The Fortran reference keeps its own flags (optimisation.md, C1) |
| `EIGENEXA_FP_CONTRACT`               | `AUTO`                          | Fusing `a * b + c` into FMA within an expression: `AUTO` = `OFF` with the reference (bit-for-bit tests), `ON` without it; FMA needs a target that has it (`EIGENEXA_ARCH`). Never reassociates (doc D18) |
| `EIGENEXA_TEST_NPROCS`               | `1;2;4`                         | Process counts every MPI test runs with (grids `1x1`, `1x2`, `2x2`) |
| `EIGENEXA_PYTHON_TESTS`              | `ON`                            | Tests comparing with Python/numpy (numpy required) |
| `EIGENEXA_LARGE_TESTS`               | `OFF`                           | Also test MPI messages above `2^31` elements (about 2.2 GB per process; `ctest -L large`) |
| `Python3_EXECUTABLE`                 | first `python3` found           | Python used by these tests |
| `EIGENEXA_TEST_OVERSUBSCRIBE`        | `ON` with Open MPI, else `OFF`  | Pass `--oversubscribe` to `mpiexec` in the tests (some run up to 20 processes; only Open MPI needs and accepts the flag) |
| `EIGENEXA_TEST_MKL_CBWR`             | `COMPATIBLE`                    | `MKL_CBWR` in the environment of every test (empty: not set). MKL's reproducible mode: without it the bit-for-bit comparisons with the reference can fail by rounding-level differences, depending on MKL's version and the alignment of the arrays. Tests only; other BLAS libraries ignore it |
| `MPIEXEC_PREFLAGS`                   | empty                           | Extra `mpiexec` flags for tests |

Tests run with `OMP_NUM_THREADS=1` per process, and with
`MKL_CBWR=COMPATIBLE` (`EIGENEXA_TEST_MKL_CBWR`). The configure output shows
whether the MPI library has the MPI-4 large-count functions
(`MPI large count = 1`); without them, messages above `2^28` elements are sent
in chunks. The tests `large_leading_dimension.np1`, `.np2` and `.np4` pass leading
dimensions beyond `2^31` elements per local array: they map two arrays of
about 16 GiB per process as virtual memory (only a few MiB are touched) and
are reported as skipped where the system refuses such mappings (GNU/Linux with
`vm.overcommit_memory = 2`). Tests that compare with
Python (`tests/python/`) need Python 3 with numpy. CMake uses the first
`python3` on `PATH` (or the active virtual environment); if that one has no
numpy, configuring stops with an error. Point CMake to the right Python with
`-DPython3_EXECUTABLE=$(which python3)`, or switch these tests off with
`-DEIGENEXA_PYTHON_TESTS=OFF`.

## 10. Tested configurations

| Platform | Compilers | MPI | Math | What ran | Status |
|----------|-----------|-----|------|----------|--------|
| Debian 13 (Kon) | icpx, ifx (oneAPI) | Intel MPI | MKL 2026.1, LP64 | with the reference: all tests; `n = 33000` on 2 processes (step 6.4) | passes |
| Debian 13 (Kon) | icpx (oneAPI) | Intel MPI | MKL 2026.1, ILP64 | without the reference: all tests; the example against the install (`make linux-mkl`); `n = 33000` on 2 processes and `n = 46500` on 1 (step 6.4) | passes |
| macOS 14, Xcode 15.0, Intel (Kon) | GCC 16 (g++, gfortran) | Open MPI | OpenBLAS + ScaLAPACK (Homebrew) | with the reference: the tests without the larger thread runs (`quicktest`); the example against the install (`make macos`) | passes (with `-Wl,-ld_classic`) |
| macOS 27.2, Xcode 27.3, Apple M5 (Kon) | GCC 16 (g++, gfortran) | Open MPI | OpenBLAS + ScaLAPACK (Homebrew) | with the reference, built with `-ffp-contract=off` (section 7.1): the tests without the larger thread runs (`quicktest`) | passes |
| CfCA XD2000 cluster, 2 x Xeon Platinum 8480+ per node (Kon) | icpx (oneAPI) | Intel MPI | MKL, ILP64 | without the reference: `n = 50000` to 120000 on 1 to 16 nodes (S13c), `n = 575000` on 23 nodes (S13d), with `--check` | passes |
| Ubuntu 24.04 (Claude's sandbox) | GCC 13.3, gfortran 13.3 | Open MPI 4.1.6 | OpenBLAS + ScaLAPACK 2.2.1 | with and without the reference: all tests but the reduction's invariants on 4 to 20 processes; the example against the install (`make linux-generic`) | passes |
| Ubuntu 24.04 (Claude's sandbox) | GCC 13.3, gfortran 13.3 | Open MPI 4.1.6 | MKL 2026.1, LP64 and ILP64 | phases 0 and 1 only (MKL is no longer installed there) | passed |

The reference's C++ part calls LAPACK's `dlanst`/`slanst` by their C names
(no trailing underscore), which MKL exports but OpenBLAS does not. CMake
detects this and then adds two forwarding functions
(`tests/reference/ReferenceLapackAliases.f90`) to the tests. Likewise, if the
LAPACK found lacks LAPACKE (e.g. Ubuntu's OpenBLAS), `liblapacke` is added.
Both concern only the reference, not the port.
