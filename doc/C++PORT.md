# EigenExa C++ port: design decisions

This document records the architectural decisions for porting the
`eigen_sx` solver to C++. Every decision is discussed with Kon before it is
implemented. Status markers:

- **Agreed**: discussed and accepted.
- **Proposed**: suggested, waiting for review.
- **Open**: needs discussion before the relevant step starts.

---

## 1. Goal and scope

Port EigenExa's `eigen_sx` (the dense symmetric eigensolver that goes through
a pentadiagonal form) to C++ so that:

1. all array sizes, offsets **and indices** are 64-bit, so the problem size is
   limited by memory, not by `int32`;
2. performance matches the Fortran original;
3. the code is readable, documented and maintainable without AI assistance;
4. the public interface is no more complicated than today's
   `eigen_init` / `eigen_get_matdims` / `eigen_sx` / `eigen_free`.

### Why int64 matters (background)

The binding `int32` constraint today is `4 n^2 / p + 6 n + 2 <= 2^31`
(Kon's measurement). It matches the size of the divide-and-conquer workspace
in `src/dcx.F`:

```
lwork = max(1 + 6*N + 2*np*(nq + max(nq, nb)), lddz*lddw, ldz*nx)
```

where `np*nq ~ n^2/p` is the local block size. So the limiting array is the
D&C workspace (about 4 local blocks), not the matrix itself.

For the target `n = 575000`:

| p   | 4 n^2 / p     | fits int32? | memory per rank: A + Z + D&C workspace |
|-----|---------------|-------------|----------------------------------------|
| 256 | 5.17e9        | no (2.4x)   | 10.3 + 10.3 + 41.3 GB, about 62 GB     |
| 616 | 2.15e9        | barely      | about 26 GB                            |

With 64-bit sizes, 256 processes are enough, as long as each rank has
about 62 GB (= 57.7 GiB) of memory, plus the much smaller workspaces of the
other stages.

Measured (section 6): the peak *resident* memory of the reference is lower,
about 4.3 local blocks in total at n = 20000 (A, Z and about 2.3 blocks of
the D&C workspace actually touched), i.e. about 44 GB (41 GiB) per rank for
the target. The allocated (virtual) size is still about 6 blocks; on Linux,
pages that are never touched do not take physical memory.

The cluster nodes have 256 GiB (two NUMA domains of 128 GiB), run as 4 ranks
per node with 64 GiB each, 2 ranks per NUMA domain. So the target fits on
paper, but with only a few GiB to spare per rank. Peak memory per rank is
measured in Phase 0.5 (Fortran baseline) and Phase 6 (real run). Reducing the
D&C workspace without losing performance is a possible later topic, not part
of the port itself.

---

## 2. Decisions

### D1. Only mode 'A' (all eigenvalues and all eigenvectors). **Agreed**

Modes `'N'`, `'X'`, `'S'`, `'C'`, `'T'`, `'R'` are dropped. Consequences:

- `bisect2.F` and `eigen_identity.F` are not ported;
- the `nvec` argument is dropped (always `nvec = n`);
- mode `'R'` (reads `D.data`/`E.data`/`F.data` from disk and broadcasts on
  `MPI_COMM_WORLD`) disappears together with its communicator bug.

### D2. Written from scratch, with `src/` as the reference. **Agreed**

- Hayashi-san's C++ code in `src/` is not reused.
- The reference implementation is the library built from `src/` on the
  `experiments` branch. It produces the same results and performance as
  `src_213` (verified by Kon, after fixing `lda` in the benchmark).
- The reference stays buildable for the whole port and is used for
  stage-by-stage A/B comparison of results and timings.

### D3. Name: `EigenExa::PentaSolver`. **Agreed**

### D4. The solver is split into explicit stages. **Agreed**

Each stage is a separate unit with a descriptive name, its own documentation
and its own tests, so that any stage (in particular divide-and-conquer) can be
replaced later by another algorithm.

| Stage                     | Mathematical meaning                          | Replaces (Fortran)                        |
|---------------------------|-----------------------------------------------|-------------------------------------------|
| Scaling                   | `A <- sigma A` for safe range; `w <- w/sigma` at the end | `eigen_scaling.F`              |
| Pentadiagonal reduction   | `A = Q T Q^T`, `T` symmetric pentadiagonal; reflectors kept in `A` | `eigen_prd*.F`, `eigen_t1.F`, `eigen_house.F` |
| Pentadiagonal eigensolver (divide-and-conquer) | `T = Z_T diag(w) Z_T^T`  | `dcx.F`, `my_pd*.F`, `eigen_dc.F`, `lapack_eigen.F`, `dlacpy.F` |
| Back-transformation       | `Z = Q Z_T`                                   | `trbakwy4.F`, `trbakwy4_body.F`, `eigen_trbak.F` |

The exact data contract between stages (which arrays, which distribution,
what is replicated on all ranks) is written down in this document in the step
that ports each stage. One known detail: the D&C works in a ScaLAPACK
block-cyclic layout (block 64) and `dcx.F` redistributes the result to
EigenExa's element-cyclic layout with `pdgemr2d`. In the port this
redistribution becomes an explicit step between stages, so a future
eigensolver for `T` only has to deliver its own layout.

Stages are plain functions. An abstract interface for the pentadiagonal
eigensolver is introduced only when a second algorithm actually appears.
**Agreed**

### D5. Index types. **Agreed**

Two integer types, and nothing else for sizes and indices:

- `EigenExa::Index = std::int64_t` is used for **every** size, index and
  offset in our own code, including global indices (Kon: matrices with more
  than 2^31 rows are not excluded in the future).
- `EigenExa::Lapack::Int` is the integer type of the linked BLAS / LAPACK /
  ScaLAPACK / BLACS. It is `std::int64_t` with MKL ILP64 (Linux target) and
  `int` with LP64 libraries (macOS development builds). Chosen at build time.
- Every conversion `Index -> Lapack::Int` goes through one checked function
  (`Lapack::toInt`) that fails loudly if the value does not fit. So on macOS a too-large problem
  gives a clear error instead of silent overflow.

### D6. MPI. **Agreed**

- The solver works on the communicator given by the caller. Internally it
  duplicates it (`MPI_Comm_dup`, as the Fortran does) so that its messages
  never mix with the caller's.
- MPI counts are `int` in the classic API. All MPI calls go through a small
  set of wrappers that take `Index` counts (class `EigenExa::MPI`). They use the MPI-4 large-count
  functions (`MPI_Bcast_c`, ...) when the MPI library provides them (checked
  at configure time), and split large messages into chunks otherwise.
- Index arrays are sent as `MPI_INT64_T`.
- The Fortran sets `I_MPI_CBWR=2` (Intel MPI reproducible collectives) on its
  communicator. The port keeps this for Intel MPI.

### D7. Dependencies: BLAS, LAPACK, ScaLAPACK, BLACS stay. **Agreed**

- Linux (target): Intel oneAPI (ICPX, Intel MPI, MKL), ILP64 variants
  (`mkl_intel_ilp64`, `mkl_scalapack_ilp64`, `mkl_blacs_intelmpi_ilp64`).
- macOS (development, smoke tests): Homebrew GCC (g++ and gfortran), Open MPI,
  OpenBLAS and ScaLAPACK, LP64 (`int32` mode, see D5). **Agreed** (instead
  of Accelerate): Apple clang has no OpenMP; the reference's C++ part needs
  LAPACKE, which Accelerate lacks; and Accelerate's legacy Fortran interface
  returns REAL functions as double (f2c convention), which gfortran code does
  not expect. Performance on macOS is not a concern.

Only the routines actually used are declared, in one header.

### D8. Accuracy. **Agreed**

- Initial tolerance: 1e-14 (relative), revisited as we learn the actual
  differences. Bit-for-bit equality with Fortran is not required (OpenMP
  reductions alone make it impractical).
- Metrics: eigenvalue differences (relative to `||A||`), residual
  `||A Z - Z diag(w)||_F / ||A||_F`, orthogonality `||Z^T Z - I||_F / n`.
  Eigenvectors are not compared element-wise (signs, degenerate subspaces).
- **Agreed** (from the baseline, section 6): the eigenvalue error against
  numpy, `max |w_i - lambda_i| / max |lambda_i|`, is not below 1e-14 even for
  the reference itself (1.8e-14 at n = 2000): two correct solvers differ by
  a few tens of `eps`, growing with n. Tolerance for it: `n * eps`
  (2.2e-13 at n = 1000). Residual and orthogonality: 1e-12 for now (the
  reference reaches about 4e-15 and 1e-16 up to n = 5000), to be revisited
  with large n.

### D9. Public interface. **Agreed**

RAII instead of `eigen_init` / `eigen_free`, and one object that owns all
the tuning parameters, so `layout()` and `solve()` can never disagree about
them (today `m_backward` must be passed identically to both calls).

```cpp
namespace EigenExa
{

class PentaSolver
{
public:
    struct Options
    {
        Index reductionBlockSize        = 48;    // was m_forward
        Index backTransformBlockSize    = 128;   // was m_backward
        GridOrder gridOrder             = GridOrder::ColumnMajor;  // was 'C' (see D12)
    };

    PentaSolver(MPI_Comm comm, const Options& options);
    explicit PentaSolver(MPI_Comm comm);   // default options
    ~PentaSolver();

    // Local storage this rank must provide for an n x n matrix
    // (replaces eigen_get_matdims; padding mode 'O' is always used).
    // Also answers "which global row/column is my local row/column".
    LocalLayout layout(Index n) const;

    // a: in = local part of symmetric A (full storage), out = destroyed.
    // w: all n eigenvalues, ascending, on every rank.
    // z: local part of the eigenvectors.
    void solve(Index n, double* a, Index lda, double* w, double* z, Index ldz);
};

}
```

The matrix distribution is EigenExa's element-cyclic 2D layout: global row
`i` (1-based) belongs to grid row `(i-1) mod P` and is local row
`(i-1) div P + 1` there (same for columns). `LocalLayout` exposes this
mapping, so user code does not have to reimplement it.

The current defaults (48, 128) are exactly what the benchmark passes today.

Implemented in step 1.5 (`include/EigenExa/PentaSolver.hpp`). The default
options come from a second constructor rather than a default argument
`Options options = {}`: C++ does not allow that for a nested struct with
default member initialisers (they are not available until the enclosing
class is complete).

### D10. Language, build, layout of the code. **Agreed**

- C++20, OpenMP, MPI. Main compiler: Intel oneAPI ICPX.
- CMake for the new library and tests (works on macOS and Linux, and can
  switch between LP64 and ILP64). The Fortran reference keeps its autotools
  build. It is linked into tests and benchmarks, and, until all stages are
  ported, into the library as well (D14).
- The new code lives in the top-level `cpp/` directory (`include/EigenExa/`,
  `src/`, `tests/`, `benchmarks/`). The location may change when the work is
  proposed upstream.
- Tests are plain executables driven by CTest (and `mpirun`); no external
  test framework. Comparisons with numpy are Python scripts run by CTest.
  Python 3 with numpy is required by default, so the same set of tests runs
  on every platform; it can be switched off explicitly
  (`EIGENEXA_PYTHON_TESTS=OFF`).

### D11. Code conventions. **Agreed**

- 0-based indices everywhere in C++. Conversions from the 1-based Fortran
  formulas are done once, carefully, and covered by tests.
- Column-major matrices are accessed through a tiny inlined view
  (`pointer + leading dimension`, `operator()(i, j)`), never by hand-written
  offset arithmetic.
- Descriptive names. A glossary (section 4) maps Fortran names to C++ names,
  so the Fortran can still be read side by side.
- Classes: private and protected data members are named `m_` + camelCase
  (`m_size`, `m_blacsContext`); the `private` section comes before the
  `public` one (Kon, step 1.2 review). Plain data structs with public fields
  keep plain names. Public nested types that private members need (e.g.
  `PentaSolver::Options`) come in a first, short `public` section before the
  `private` one (Kon, step 1.5 review).
- Braces (Kon, step 1.4 review): the opening brace of every block goes on a
  line of its own, indented like the statement (Allman style): namespaces,
  classes, functions, `if` / `else` / `for` / `while` / `switch`, lambda
  bodies. `else` starts a new line after `}`. Brace initialisers
  (`const Case cases[] = {`) and one-line bodies of short members
  (`int rows() const { return m_rows; }`) stay as they are.
- Every semantic unit is a class; namespaces only group classes (Kon, step
  1.4 review). A unit without state (`Log`, `MPI`, `Lapack`, `CachePadding`,
  `Version`, the test helpers `TestMatrix` and `Verification`) is a class
  with a deleted constructor and static members only, so that a call always
  names its unit (`MPI::bcast`, `Lapack::toInt`). Namespaces: `EigenExa`
  (the library), `EigenExa::Testing` (test support).
- Helpers, constants and state belong to their class as private members,
  also when only one `.cpp` file uses them (Kon, step 1.4 review): e.g.
  `MPI::pathFor`, `MPI::m_chunkLimit`, `Log::timestamp`,
  `LocalLayout::workspaceExtent`. No anonymous namespaces in the library or
  the test support. Private static data members are named `m_` like other
  data members; constants `k` + CamelCase (`kDefaultChunkLimit`).
- Exceptions: the declarations of the external Fortran routines
  (`extern "C"` in `src/Lapack.hpp`: `pdgemm_`, `descinit_`, ...), which are
  the libraries' interface, not ours; and the test and benchmark programs
  (`tests/test_*.cpp`, `benchmarks/*.cpp`), whose `main` helpers (failure
  counter, `check`, option parsing) stay file-local.

  Access for tests to private members goes through a friend class in
  `EigenExa::Testing` that the test defines (e.g. `Testing::MPIAccess`), not
  through public "for testing" functions.
- `Version` has `string()`, `ilp64()` and `buildInfo()`; not `major()` /
  `minor()`, which are macros in glibc's `<sys/sysmacros.h>`.
- Every function has a Doxygen comment (`/** ... */`, `@brief`, `@param`,
  `@return`) stating: what it computes (in math), the distribution of its
  inputs and outputs, and which Fortran routine (file and lines) it replaces.
  Documentation is generated with Doxygen later.
- Performance-critical loops: `__restrict` where the Fortran relied on
  no-aliasing, same OpenMP structure as the Fortran, same BLAS calls.
- Error handling and all output go through the `Log` class (D13).

### D12. Process grid order. **Agreed**

The production code uses `'C'` (column-major grid) only. Whether to keep
`'R'` for other users depends on how much code it costs. Findings in the
reference:

- The order is used in exactly two places: mapping `rank -> (grid row, grid
  column)` in `eigen_init_cartesian_check` (`eigen_libs0.F`, 2 branches of 2
  lines each), and building the BLACS grid map in `eigen_blacs.F` (the same
  formula again).
- Everything else (all three stages, all communication) works with grid
  coordinates and the row/column communicators, and never looks at the order.

So in the port, `'R'` costs one `switch` in one function
(`ProcessGrid`: rank -> coordinates), which the BLACS map reuses, plus one
test. Decision: **keep** `GridOrder::RowMajor` and `GridOrder::ColumnMajor`
(default).

Related: if the caller's communicator has a 2D Cartesian topology
(`MPI_Cart_create`), the Fortran silently takes the grid shape from it and
forces `'R'`. Decision: **drop** this. The grid shape is always chosen by the
solver (largest divisor of `p` not above `sqrt(p)` as the number of grid rows,
as in the Fortran), and the order comes only from `Options`.

### D13. Logging and error handling. **Agreed**

All solver output and all failures go through one small class, so that the
format and the error strategy can change later in one place:

```cpp
namespace EigenExa
{

class Log
{
public:
    /// Informational message from the calling rank (e.g. stage timings).
    static void info(std::string_view message, MPI_Comm comm);

    /// Non-fatal problem.
    static void warning(std::string_view message, MPI_Comm comm);

    /// Fatal error: writes the message, then MPI_Abort(comm, code).
    [[noreturn]] static void fail(std::string_view message, MPI_Comm comm, int code);
};

}
```

- Line format: `2026-10-08 10:56:12.345 [EigenExa rank 3/256] FAIL: message (code 2)`,
  written to `stderr`; rank and size refer to `comm`.
- `info` prints on rank 0 of `comm` only (default); `warning` and `fail`
  print on the rank that calls them.
- Solver code never calls `MPI_Abort`, `exit` or prints directly.
- `fail` always ends the job with `MPI_Abort`; there is no configurable
  handler. The class is deliberately simple: another strategy is a change of
  its code (Kon, step 1.1 review).
- All levels go to `stderr`, which some cluster setups collect more reliably
  than `stdout`.
- The Fortran's `TIMER_PRINT` stage timings become `Log::info` calls,
  enabled by an option. Implemented in step 1.6: `PentaSolver::Options::
  logTimings`; the numbers themselves are available as
  `PentaSolver::lastTimings()`.

### D14. The Fortran stages inside the library during the port. **Agreed** (step 1.5)

The roadmap (section 5) keeps the library working end to end at every step:
`PentaSolver::solve` calls the stages that are not ported yet from the
Fortran reference. How:

- **The driver is C++ from the start.** `solve()` contains the former body
  of `eigen_sx` (scaling, reduction, preparation of the subdiagonals for the
  D&C, D&C, back-transformation, unscaling of the eigenvalues) and calls
  each stage separately, so each one can be replaced on its own. `eigen_sx`
  itself is no longer called.
- **Bridge.** `src/fortran/FortranStages.f90` gives the stage routines
  (module procedures with compiler-specific symbol names) fixed C names via
  `bind(C)`; `src/FortranStages.hpp` (class `FortranStages`) declares them
  for C++ and checks every size against the 32-bit Fortran integers. The
  back-transformation is already C++ in the reference
  (`eigen_common_trbakwy_dbl`) and is called directly. Each function of
  `FortranStages` disappears when its stage is ported; the class and the
  bridge go in phase 7.
- **Build.** With `EIGENEXA_WITH_REFERENCE=ON` (macOS, Linux LP64) the
  library compiles the bridge and links the reference
  (`EIGENEXA_HAVE_FORTRAN_STAGES = 1`). The stage modules
  (`eigen_prd_mod.mod`, ...) are not installed by the reference's
  `make install`; CMake takes them from its build directory
  (`EIGENEXA_REFERENCE_BUILD_DIR`, default `../src`). Without the reference
  (ILP64 builds), `layout()` works, but `solve()` fails with a clear message
  until all stages are ported (phase 6).
- **The reference's global state.** The stages read communicators and the
  process grid from Fortran module variables set by `eigen_init`, so the
  `PentaSolver` constructor calls `eigen_init` on its duplicated
  communicator (with the same grid order; the reference's grid equals
  `ProcessGrid` on `MPI_COMM_WORLD`, test `reference_grid`); the destructor
  calls `eigen_free`.

Limitations while any stage is Fortran. They are **not checked** (Kon,
step 1.5 review): the intermediate library is for testing only, and they
disappear with the bridge.

1. The communicator must be congruent with `MPI_COMM_WORLD` (all processes,
   same order), because the reference's `eigen_init` fails on other
   communicators (section 6, "The reference on a sub-communicator").
   `ProcessGrid` itself has no such restriction.
2. Only one `PentaSolver` at a time per process (one Fortran state).
3. Local arrays up to 2^31 - 1 elements (the reference's 32-bit sizes;
   `FortranStages` only checks the sizes and leading dimensions it passes).
4. Leading dimensions `lda`, `ldz` must be multiples of 8 (64 bytes).
   Compiled with Intel compilers, the reference's inner loops carry
   `!DIR$ VECTOR ALIGNED` (e.g. `eigen_prd_t2.F`), i.e. promise aligned
   columns; with an odd leading dimension the reduction crashes (found on
   Kon's Linux workstation with `lda = ld() + 5`; gfortran ignores the
   directive). `layout(n).ld()` is always a multiple of 32 (an odd multiple
   of the 256-byte cache line, `CachePadding`), so only callers that pad
   further are affected. Whether the C++ port keeps such a requirement
   is decided when the reduction is ported (phase 4).

Behaviour compared with `eigen_sx` (mode `'A'`):

- Results are bit-for-bit identical (tested, also with several OpenMP
  threads).
- A failure of the D&C (`info != 0`) ends the job through `Log::fail`;
  `eigen_sx` only stored it in a global variable.
- A NaN or infinite element in A (the scaling checks the upper triangle)
  ends the job through `Log::fail`; `eigen_sx` returned NaN eigenvalues.
  A NaN in the input means an error before the solver (Kon, step 1.5
  review).
- `eigen_sx` wrote timing data into `a(1:3, 1)` on exit; `solve()` does not
  (A is destroyed either way).
- New checks: `n >= 0`, `lda`, `ldz >= layout(n).ld()`, positive block sizes,
  and the same number of OpenMP threads on all processes (as `eigen_init`
  did, but at every `solve()`, since the number can change in between).

### D15. Scaling bounds that the solver can actually handle. **Agreed** (proposed in step 2.1, implemented in 2.2)

Found while porting the scaling (step 2.1; measurements in section 6,
"Other reference bugs"). The reference scales A when max |a_ij| lies
outside [rmin, rmax], with LAPACK's bounds rmin = sqrt(s / p) ~ 1.5e-146
and rmax = min(sqrt(p / s), s^(-1/4)) ~ 8.2e76 (s = safe minimum 2^-1022,
p = precision 2^-52). Its own reduction, however, fails (NaN) already for
max |a_ij| below about 1e-77 = s^(1/4): somewhere it forms products of four
matrix-sized numbers. So the upper bound was chosen with that in mind, the
lower one was not: every matrix the reference scales *up* (max |a_ij| <
rmin) ends up at max |a_ij| = rmin, deep in the failing range, and so does
every matrix between rmin and 1e-77, which it leaves alone. In addition,
scaling *down* by rmax / max |a_ij| rounds every element once and costs
about one decimal digit in the residual (3e-14 instead of 2e-15, n = 200).

Decision (step 2.2):

- lower bound 2^-200 (~ 6.2e-61), far from the failure at 1e-77 and from
  rounding trouble; upper bound unchanged (rmax ~ 8.2e76);
- outside the bounds, scale by an **exact power of two** that brings
  max |a_ij| into [1, 2): multiplying by 2^k changes no significant bit,
  neither in A nor, when unscaling, in the eigenvalues;
- inside the bounds nothing changes, so results stay bit for bit those of
  `eigen_sx` for every matrix the reference handles correctly (all but the
  tiny ones), and the end-to-end comparisons in the tests keep working.

Effect: tiny matrices (max |a_ij| < 1e-77) are solved instead of returning
NaN; huge ones (> 8.2e76) as accurately as normal ones; results for
matrices between 2^-200 and 1e-77 (correct in the reference) change at
rounding level only.

---

## 3. Testing strategy

1. **Deterministic symmetric test matrices** (step 0.3). For size `n` and
   seed `s`, with 0-based `i, j`, `lo = min(i, j)`, `hi = max(i, j)` and the
   SplitMix64 finaliser `sm`:

   ```
   h      = sm(sm(sm(s) xor lo) xor hi)
   A[i,j] = ((h >> 11) - 2^52) * 2^-52        in [-1, 1)
   ```

   Every step is exact (64-bit integer arithmetic, then a 53-bit integer
   scaled by a power of two), so C++ (`cpp/tests/support/TestMatrix.hpp`) and
   Python (`cpp/tests/python/eigenexa_test_matrix.py`) produce bit-identical
   matrices; a test checks this. Any rank computes its own elements without
   communication. The entries are i.i.d. uniform, so for large `n` the
   spectrum is Wigner's semicircle on `[-2 sqrt(n/3), 2 sqrt(n/3)]`, with
   well-separated eigenvalues. Later: matrices with a prescribed spectrum
   (`Q diag(lambda) Q^T`) and with clustered/degenerate eigenvalues, which
   exercise deflation in D&C.
2. **Small n:** compare with `numpy.linalg.eigh`.
3. **Any n:** compare with the Fortran reference, and check residual and
   orthogonality (D8).
4. **Per stage:** while porting, the C++ stage and the Fortran stage get
   identical inputs and their outputs are compared. The rest of the pipeline
   stays Fortran (strangler approach, see section 5).
5. **Performance:** per-stage timings of C++ vs Fortran on the same machine,
   same `n`, same `p`, same threads.
6. **Reference and ILP64:** the reference uses the LP64 MKL libraries, and
   LP64 and ILP64 MKL cannot be linked into one executable. So direct A/B
   comparison with the reference runs in LP64 builds (macOS and cluster).
   ILP64 builds are verified with residual/orthogonality checks and against
   reference results saved to files by an LP64 run.
7. **64-bit paths without huge memory:** pass a small matrix with a huge
   leading dimension (e.g. `n = 1000`, `lda = 3e6`, so `lda * n > 2^31`). On
   Linux, untouched pages of a large allocation cost no physical memory, so
   this exercises all offset arithmetic cheaply. The final proof is a real run
   beyond the `int32` limit on the cluster.

---

## 4. Glossary (Fortran -> C++), grows during the port

| Fortran                    | Meaning                                           | C++ (proposed)            |
|----------------------------|---------------------------------------------------|---------------------------|
| `TRD_COMM_WORLD`           | duplicated solver communicator                    | `ProcessGrid::comm`       |
| `x_nnod`, `y_nnod`         | process grid rows, columns                        | `gridRows`, `gridCols`    |
| `x_inod`, `y_inod`         | this rank's grid coordinates (1-based)            | `myGridRow`, `myGridCol` (0-based) |
| `x_COMM_WORLD`, `y_COMM_WORLD` | communicators along a grid column / row       | `colComm`, `rowComm`      |
| `nx`, `ny` (`eigen_get_matdims`) | leading dimension / column capacity of local arrays | `LocalLayout::ld`, `LocalLayout::colCapacity` |
| `m_forward` (48)           | block size of the reduction                       | `reductionBlockSize`      |
| `m_backward` (128)         | block size of the back-transformation             | `backTransformBlockSize`  |
| `eigen_NB` (64)            | ScaLAPACK block size inside D&C                   | `dcBlockSize`             |
| `MBAND` (2)                | half-bandwidth of `T` (pentadiagonal)             | `kHalfBandwidth`          |
| `SIGMA`                    | scaling factor                                    | 2^`scaleExponent` (`Scaling::scaleMatrix` returns the exponent) |
| `RMIN`, `RMAX` (`eigen_scaling`) | bounds of max abs(a_ij) before scaling     | `Scaling::kLowerBound` (2^-200, D15), `upperBound` |
| `eigen_loop_end(i, 'X')`   | number of local rows with global row <= i         | `Scaling::upperRows`      |
| `GRID_major` (`'C'`/`'R'`) | rank order in the process grid                    | `GridOrder`               |
| `CSTAB_get_optdim`         | padded leading dimension (avoids cache thrashing) | `CachePadding::leadingDimension` |
| `eigen_sx`                 | the solver (driver of the stages)                 | `PentaSolver::solve`      |
| `nme`                      | offset of the second subdiagonal in `e`           | `lde`                     |
| `e2`                       | subdiagonals as the D&C expects them              | `shifted`                 |

---

## 5. Roadmap

The port follows a "strangler" approach: the library works end-to-end at every
step. `PentaSolver::solve` first calls the Fortran stages, and they are
replaced by C++ one at a time. (During this period `PentaSolver` also calls the
Fortran `eigen_init` on the same communicator, so the Fortran stages find their
global state.) Each step is small enough to be reviewed in one sitting and
ends with a test Kon can run.

**Phase 0: baseline and harness**

- 0.1 This document.
- 0.2 *(done; tests pass on macOS and Linux/oneAPI)* CMake skeleton in `cpp/`: finds MPI, OpenMP, BLAS/LAPACK/ScaLAPACK for
  the two toolchains (macOS: Homebrew GCC/gfortran + libomp + Open MPI +
  Accelerate + ScaLAPACK, LP64; Linux: ICPX + Intel MPI + MKL, LP64/ILP64
  switch), imports the Fortran reference library, builds an empty library and
  one trivial MPI test run by CTest. Also: C-callable wrappers around the
  reference (`cpp/tests/reference/`), so tests do not depend on the Fortran
  compiler's symbol names. Build instructions: `cpp/README.md`.
- 0.3 *(done; tests pass on macOS and Linux/oneAPI)* Deterministic test-matrix generator (C++
  and the identical Python), with the element-cyclic local fill. Tests: fixed
  values, symmetry and range, local fill for several sizes and grids (all
  grid positions together give the full matrix, padding untouched), and
  bit-for-bit comparison with Python.
- 0.4 *(done)* Verification tools:
  - `cpp/tests/support/Verification.hpp`: distributed residual
    `||A Z - Z diag(w)||_F / ||A||_F` and orthogonality `||Z^T Z - I||_F / n`,
    computed with ScaLAPACK PDGEMM/PDLANGE on block-size-1 descriptors (which
    describe exactly the element-cyclic layout);
  - `cpp/tests/support/TestGrid.hpp`: the reference's process grid (shape and
    rank order) with a BLACS context, created as in the reference (the Fortran
    communicator handle serves as BLACS system context). Temporary, until the
    library's ProcessGrid (1.2);
  - `cpp/tests/python/eigenexa_check.py`: eigenvalue error
    `max |w_i - lambda_i| / max |lambda_i|` against `numpy.linalg.eigvalsh`;
  - `cpp/src/Lapack.hpp`: `Lapack::Int` and the declarations of the BLAS /
    LAPACK / ScaLAPACK / BLACS routines used so far (part of 1.1, needed
    here). Character arguments get explicit hidden-length arguments.

  Tests: the measures agree with a direct serial computation for arbitrary
  A, Z, w, and are at rounding level (about 1e-15) for an exact LAPACK
  eigendecomposition; both grid orders, padded local arrays, 1, 2 and 4
  processes (grids 1x1, 1x2, 2x2). TestGrid equals the reference's grid. The
  numpy comparison agrees with LAPACK DSYEVD to 0 - 6e-15 for n <= 500.
- 0.5 *(done: Claude's sandbox, macOS, Linux workstation)*
  Run the Fortran reference through the harness with
  `cpp/benchmarks/benchmark_reference` (since 1.6: `benchmark_solver
  --impl reference`; time, peak memory, residual,
  orthogonality, eigenvalues for the numpy check); small runs are tests
  (`reference_accuracy.*`). Results: section 6.

**Phase 1: foundations** *(complete: the C++ `PentaSolver` runs end to end on
the Fortran stages, bit-for-bit equal to `eigen_sx` and as fast; section 6,
"Baseline of the port")*

- 1.1 *(done)* `Index` (`include/EigenExa/Types.hpp`),
  checked narrowing `Lapack::toInt` (`src/Lapack.hpp`), `Log`
  (`include/EigenExa/Log.hpp`, `src/Log.cpp`) as in D13. (`Lapack::Int` and the
  first declarations came with 0.4.) Test code switched from `std::int64_t`
  to `Index`. Tests: line format and rank/size on `MPI_COMM_WORLD` and on a
  split communicator, `info` only on rank 0, `Lapack::toInt` at the int range
  limits. Runs expected to abort (`log_fail.*`, `log_overflow`): the FAIL
  line of `Log::fail`, and of `Lapack::toInt(2^40)` in LP64 builds (exact
  conversion in ILP64 builds).
- 1.2 *(done)* `ProcessGrid` (`src/ProcessGrid.hpp`):
  duplicate of the caller's communicator (with `I_MPI_CBWR=2` under Intel
  MPI), grid shape and position for both orders (`GridOrder` in
  `include/EigenExa/Types.hpp`), column and row communicators, BLACS grid on
  the duplicate itself. Replaces the temporary `TestGrid` in the tests and
  the benchmark. Tests: on `MPI_COMM_WORLD`, on all ranks in reversed order
  and on the even/odd halves (sub-communicators that do not start at world
  rank 0): duplicate, shape, positions, `rankOf`, row/column communicators,
  and a ScaLAPACK computation on the grid equal to the single-process
  result; `rowsFor` table. `ProcessGrid` equals the reference's grid on
  `MPI_COMM_WORLD`.

  Not taken over from the reference's `eigen_init` (each comes with the code
  that needs it): the check that all processes use the same number of OpenMP
  threads (-> `PentaSolver`, 1.5); the tables and extra communicators for
  row/column vector redistribution on non-square grids (`n_common`, `p0_`,
  `q0_`, `diag_0/1`, `z_/w_COMM_WORLD`; -> with that communication primitive);
  the measurement of collective-communication overheads and the
  reproducibility check (-> if the ported code turns out to use them).
- 1.3 *(done)* `LocalLayout`
  (`include/EigenExa/LocalLayout.hpp`, public): local row/column counts,
  leading dimension `ld()` (= `nx`), column capacity `colCapacity()` (= `ny`),
  `localSize()`, and the local <-> global index mapping. It reproduces
  `eigen_get_matdims0` in mode `'O'`, the layout `eigen_sx` itself requires;
  the public `eigen_get_matdims` adds the maximum with the FS solver's
  requirement (`eigen_s`, not ported), which made no difference for any of
  the 3011 sizes tested. No 32-bit limit (the reference refuses e.g.
  n >= 46341 on one process). The padding search `CSTAB_get_optdim` is
  `CachePadding::leadingDimension` (`src/CachePadding.hpp`), with the
  reference's cache parameters (256-byte lines, 64 KiB 4-way L1, 8 MiB 16-way
  L2: apparently tuned for Fujitsu processors; candidate for tuning on x86
  later). Tests: padding identical to the reference for 1 .. 50000 (and for
  unroll factors 1 .. 16); `ld`, `colCapacity` identical to
  `eigen_get_matdims0` for n = 1 .. 3000 and larger n, block sizes 32 .. 256,
  on grids 1x1, 1x2, 2x2; index mapping consistent for grids up to 4x4; a
  layout far beyond 2^31 elements.
- 1.4 *(done)* MPI wrappers with 64-bit counts
  (`src/MPI.hpp`, class `EigenExa::MPI`): `barrier`, `bcast`,
  `allreduce`, `allreduceInPlace`, `send`, `recv`, `isend`, `irecv` (with a
  `Requests` object and `waitAll`) and `allgather`, for `double`, `float`,
  `int`, `Index`, `uint64`, `uint8` and `char` (templates on top of the
  type-erased implementation `MPI::Typeless`): the MPI calls of the
  reference's `eigen_sx` path. Per call: classic MPI function up to the chunk
  limit (2^28 elements); above it, the MPI-4 large-count function
  (`MPI_Bcast_c`, ...) if CMake detected them
  (`EIGENEXA_HAVE_MPI_LARGE_COUNT`), otherwise consecutive chunks (allgather:
  one chunked broadcast per process). EigenExa's own collective algorithms
  (`comm.F`: `bcast_dbl`, `reduce_dbl`, row/column redistribution) are not
  part of this step; they are ported with the stages that use them, on top of
  these wrappers.

  Tests: every wrapper with counts 0, 1, 7, 8, 100 for `double` and `Index`,
  checked element by element, in three modes (classic; chunk limit 7 with
  large-count functions, where available; chunk limit 7 with chunks); 1, 2, 4
  processes. Opt-in (`EIGENEXA_LARGE_TESTS=ON`): real messages of 2^31 + 5
  bytes, about 2.2 GB per process. In Claude's sandbox: Open MPI 4.1 has no
  large-count functions (chunks, large test on 2 processes ok); MPICH 4.2
  has them, but Ubuntu's MPICH runs every process as a singleton there
  (PMIx/launcher mismatch), so the large-count path is verified on single
  processes only (all modes, and the real 2^31 + 5 message). With several
  processes it is to be verified on Kon's machines, where CMake reports
  `MPI large count = 1`.

  Review changes (Kon): `Mpi` -> `MPI`, `Detail` -> `Typeless`, and every
  semantic unit a class (D11): `MPI`, `Lapack` (`Int`, `kDescriptorLength`,
  `toInt`), `CachePadding`, `Version`, and in the tests `TestMatrix`,
  `Verification`; file-local helpers and state moved into their classes as
  private members (`MPI`, `Log`, `LocalLayout`). The test switches of the
  chunk limit are private, reached through `Testing::MPIAccess`. CMake defines `MPICH_SKIP_MPICXX` and
  `OMPI_SKIP_MPICXX` for the library and its users: otherwise MPICH and Intel
  MPI declare the deprecated MPI C++ bindings as a global namespace `MPI`,
  and `MPI::bcast` after `using namespace EigenExa;` is ambiguous (checked
  with MPICH 4.2).
- 1.5 *(done)* `PentaSolver` shell
  (`include/EigenExa/PentaSolver.hpp`, `src/PentaSolver.cpp`): constructor,
  destructor, `layout()`, and `solve()` driving the Fortran stages through
  `FortranStages` (D14). Tests (`test_penta_solver`): bit-for-bit the
  eigenvalues and eigenvectors of `eigen_sx` for n = 1 .. 400 (11 sizes),
  both grid orders, block sizes 48/128 and 32/64, and leading dimensions
  larger than `ld()`, on 1, 2 and 4 processes (in the sandbox also with 2
  and 4 OpenMP threads); residual and orthogonality below 1e-12;
  `layout()`. (The larger leading dimension is `ld() + 32`; `ld() + 5`
  crashed the reference's Intel-compiled reduction, see D14, limitation 4.)
  Runs expected to fail with a `Log::fail` message: `lda` too
  small, different numbers of OpenMP threads, a NaN in the matrix, and
  (ILP64) `solve()` without Fortran stages.

  Also in this step: the LAPACK aliases for OpenBLAS
  (`src/fortran/ReferenceLapackAliases.f90`) moved from the test shim into
  a small static library that CMake links right after the reference, since
  the library itself now links the reference. MKL on Linux is linked with
  `--no-as-needed` (as Intel's link line advisor does): otherwise the linker
  may drop `mkl_core` before MKL's BLACS library, which needs it (seen with
  the ILP64 build of `test_penta_solver`, which calls no MKL routine but
  BLACS).

- 1.6 *(done)* Measuring the port.
  - `PentaSolver` measures its stages (`MPI_Wtime`, no extra
    synchronisation): scaling (with the unscaling of the eigenvalues),
    reduction, divide-and-conquer (with its input preparation),
    back-transformation, total. `lastTimings()` returns them for the calling
    process; with `Options::logTimings` each `solve()` prints them via
    `Log::info` (rank 0), as D13 planned for the reference's `TIMER_PRINT`.
  - `cpp/benchmarks/benchmark_solver` replaces `benchmark_reference`:
    `--impl penta` (default) or `--impl reference`, same test matrices and
    options. The `RESULT` line gains `scaling`, `reduction`, `dc`,
    `backtransform` (PentaSolver: maximum over the processes in the
    fastest repeat; reference: -1). Small runs are tests for both solvers
    (`reference_accuracy.*`, `penta_accuracy.*`: residual, orthogonality,
    eigenvalues against numpy).
  - Tests: stage times non-negative and at most the total; the INFO line of
    `logTimings` on rank 0 only.
  - Measured on Kon's Linux workstation in the reference configuration:
    port and reference equally fast; section 6, "Baseline of the port".

**Phase 2: scaling** (warm-up) *(complete: the scaling is C++, with bounds the
solver can handle (D15); 2.6 times faster than the Fortran stage, the whole
solve as fast as the reference; section 6, "After phase 2")*

- 2.1 *(done)* The scaling in C++: `Scaling`
  (`src/Scaling.hpp`, `src/Scaling.cpp`) replaces `eigen_scaling` and the
  unscaling of the eigenvalues at the end of `eigen_sx`; `solve()` calls
  it, and `FortranStages::scaling` (with its Fortran wrapper) is gone. Same
  algorithm, constants, OpenMP structure and MPI reduction as the
  reference: max |a_ij| over the upper triangle (global row <= global
  column), a NaN / infinity check, then the upper triangle times
  rmin / max or rmax / max if max |a_ij| lies outside [rmin, rmax]. A
  NaN or infinity now fails inside `Scaling` (message "Scaling: the matrix
  contains NaN or infinite elements").

  Tests (`test_scaling`, 1, 2, 4 processes): magnitudes 0, 1, 1e-150,
  1e-300, 1e100, 1e200, 1e300 times the test matrix, n = 1 .. 257, both
  grid orders: factor and scaled matrix bit for bit those of the
  reference's `eigen_scaling` (new test-shim wrapper
  `eigenexa_reference_scaling`); upper triangle scaled, lower triangle and
  padding untouched; max |a_ij| afterwards in the safe range; a NaN in the
  lower triangle ignored (as the reference); unscaling; an infinity fails
  (`scaling_inf`). `test_penta_solver` also solves matrices that get
  scaled (magnitudes 1e-150 and 1e100) and stays bit for bit equal to
  `eigen_sx`. For 1e-150 the result of both is NaN (D15), so only the
  equality is checked there. `benchmark_solver` got `--magnitude`.

  Performance: section 6, "After phase 2".
- 2.2 *(done)* Bounds the solver can handle, exact
  power-of-two factors (D15). `Scaling::scaleMatrix` returns the exponent
  k of the factor 2^k (0: not scaled) and scales with `std::ldexp` (a
  multiplication by 2^k would not do for a subnormal max |a_ij|, where k >
  1023); `unscaleEigenvalues(k, ...)` multiplies by 2^-k. Lower bound
  2^-200, upper bound the reference's rmax.

  Tests: `test_scaling` now checks the exponent against an independent
  computation for magnitudes 0, 4e-320 (subnormal) .. 1e300 and for
  matrices whose largest element is exactly 2^-200 (not scaled) or just
  below (scaled); upper triangle exactly times 2^k, max |a_ij| afterwards
  in [1, 2); matrices inside the bounds still bit for bit as the
  reference's `eigen_scaling`. `test_penta_solver`: magnitudes 1e-50 and
  1e70 (inside the bounds) bit for bit as `eigen_sx`; 1e-70, 1e-150 and
  1e100 (scaled by the port) checked for residual and orthogonality, now
  also for 1e-150, where the reference returns NaN.

  Accuracy of the port across magnitudes: section 6, "Tiny matrices break
  the reference".

  Also: the OpenMP thread check uses `#pragma omp single` instead of the
  reference's `master`, deprecated since OpenMP 5.1 (GCC 16 warns); its
  replacement `masked` would need OpenMP 5.1 compilers.

**Phase 3: back-transformation** (`trbakwy4*`; roughly 3-5 steps)

**Phase 4: pentadiagonal reduction** (`eigen_prd*`, the most intricate part;
roughly 6-10 steps)

**Phase 5: divide-and-conquer** (`dcx`, `my_pdsxedc`, `my_pdlaed0..3`,
`my_pdlaedz`, `my_pdlasrt`, explicit redistribution; roughly 6-8 steps)

**Phase 6: 64-bit end to end**: ILP64 MKL on Linux, remove the size guard,
the huge-`lda` test, then a real run beyond the `int32` limit.

**Phase 7: cleanup**: remove the Fortran from the library build (it stays as
the test reference), port the benchmark, user documentation.

Phases 3-5 are split into concrete steps when each phase starts, after
reading the Fortran in detail.

---

## 6. Baseline of the reference

Measured with `cpp/benchmarks/benchmark_reference` (now `benchmark_solver
--impl reference`; see `cpp/README.md`,
"Benchmarks"). Per-stage times come from a reference built with
`./configure --enable-timer=1` (lines `TRD-BLK`, `D&C`, `TRDBAK`), installed
to a separate prefix and selected with `-DEIGENEXA_REFERENCE_PREFIX`.

### Claude's sandbox (2 cores; times only indicative)

GCC 13, Open MPI 4.1, MKL 2026.1 (sequential, `OMP_NUM_THREADS=1`).

Accuracy and memory (seed 1, order 'C'):

| n    | p | grid | residual | orthogonality | eigenvalue error vs numpy | peak RSS / process |
|------|---|------|----------|---------------|---------------------------|--------------------|
| 1000 | 1 | 1x1  | 3.2e-15  | 1.3e-16       | 8.0e-15                   | 68 MiB             |
| 1000 | 4 | 2x2  | 2.7e-15  | 1.2e-16       | 7.8e-15                   | 44 MiB             |
| 2000 | 2 | 1x2  | 3.5e-15  | 1.1e-16       | 1.8e-14                   | 98 MiB             |
| 3000 | 4 | 2x2  | 3.5e-15  | 1.0e-16       | 8.1e-15                   | 106 MiB            |

Peak memory agrees with section 1: A and Z plus the D&C workspace of about
4 local blocks (n = 1000, p = 1: 8 + 8 + 32 MB, plus the process itself).

Per-stage times in seconds, `src` (current, with Hayashi-san's C++ parts
compiled at -O0) vs `src_213` (pure Fortran 2.13), best of 3:

| n    | p | reference | reduction (TRD-BLK) | D&C   | back-transformation (TRDBAK) | total |
|------|---|-----------|---------------------|-------|------------------------------|-------|
| 2000 | 1 | src       | 0.696               | 0.761 | 0.330                        | 1.792 |
| 2000 | 1 | src_213   | 0.716               | 0.769 | 0.329                        | 1.829 |
| 2000 | 2 | src       | 0.416               | 0.504 | 0.176                        | 1.123 |
| 2000 | 2 | src_213   | 0.410               | 0.492 | 0.171                        | 1.075 |
| 3000 | 1 | src       | 2.283               | 1.980 | 1.099                        | 5.382 |
| 3000 | 1 | src_213   | 2.255               | 1.994 | 1.084                        | 5.363 |
| 3000 | 2 | src       | 1.282               | 1.466 | 0.574                        | 3.326 |
| 3000 | 2 | src_213   | 1.210               | 1.419 | 0.553                        | 3.193 |

The two references agree within a few percent per stage, so the -O0 C++ parts
do not cost measurably (the work is in BLAS). With 2 processes `src_213` is
3-5 % faster, which is within the noise of this machine; the cluster
measurements decide which reference is the performance target.

The accuracy check (`--check`) costs about twice the solve (two PDGEMMs);
leave it off for large production-size runs.

### The reference on a sub-communicator

Found while writing `ProcessGrid` (step 1.2), tested in Claude's sandbox
(Open MPI, reference ScaLAPACK) with 4 processes, of which only 2 call
`eigen_init` on a sub-communicator:

| sub-communicator   | result                                   |
|--------------------|------------------------------------------|
| world ranks {0, 1} | hangs in `eigen_init`                    |
| world ranks {0, 2} | `MPI_ERR_RANK` in `MPI_Group_incl`       |
| world ranks {1, 3} | `MPI_ERR_RANK` in `MPI_Group_incl`       |

Two causes in `eigen_init`:
1. The C++ initialisation (`src/eigen/eigen_blacs.hpp`, reached through
   `FS_init`) creates a second BLACS grid in the default system context,
   i.e. on `MPI_COMM_WORLD`; `BLACS_GRIDMAP` is collective over it, so it
   waits for world ranks that never call it.
2. The Fortran grid (`src/eigen_blacs.F`) creates the BLACS grid on the
   solver's communicator but maps ranks of `MPI_COMM_WORLD` into it; that
   is only right when the communicator's ranks equal the world ranks. This
   is an old bug: Kon proposed a fix to Imamura-san for an older EigenExa
   version, but it did not make it into the upstream code, and it travelled
   into the C++ refactoring as well.

So with this `src`, `eigen_init` on a sub-communicator works only if all
world ranks call it. Consequences: comparisons with the reference run on
`MPI_COMM_WORLD`; `ProcessGrid` is tested on sub-communicators (even/odd,
reversed). Worth knowing before using the current upstream EigenExa in
production inside a dedicated communicator.

### Other reference bugs (found in step 1.5)

- **`eigen_free` releases only part of the state.** It calls `FS_free`
  (C++), which calls the C++ `eigen_free0`. That one checks a C++ copy of
  the "initialised" flag, which `eigen_init` never set (it initialised the
  Fortran state), so the Fortran communicators stay; the next `eigen_init`
  prints "CAUTION ... EigenExa was not freed at last call" and frees them
  itself. Also, the BLACS grid created by every `eigen_init` is never
  released (`call Eigen_BLACS_Exit()` is commented out in `eigen_free0`).
  Our wrappers (`FortranStages::free`, the test shim) therefore call
  `eigen_blacs_exit` and the Fortran `eigen_free0` after `eigen_free`.
- **D&C for n = 2** (`my_pdsxedc.F`, scaling of the second subdiagonal):
  `DLASCL` is called with `M = 0` and `LDA = 0`, which LAPACK rejects
  (`On entry to DLASCL parameter number 9 had an illegal value`; with MKL:
  `Intel oneMKL ERROR: Parameter 9 was incorrect on entry to DLASCL`).
  Harmless: the call has nothing to do, LAPACK only prints the message and
  returns, and the results are correct. The tests include n = 2, so the
  message appears in their output.

### After phase 2 (C++ scaling)

Same configuration and procedure as "Baseline of the port", Kon's
workstation, n = 10000, `--repeat 2`, interleaved:

| run | impl      | time [s] (best of 2) | scaling [s] | reduction [s] | D&C [s] | back-transf. [s] |
|-----|-----------|----------------------|-------------|---------------|---------|------------------|
| 1   | penta     | 42.095               | 0.011       | 20.71         | 14.71   | 6.67             |
| 2   | reference | 42.027               | -           | -             | -       | -                |
| 3   | penta     | 42.186               | 0.011       | 20.73         | 14.71   | 6.73             |
| 4   | reference | 42.219               | -           | -             | -       | -                |

- The C++ scaling takes 0.011 s instead of the Fortran stage's 0.029 s
  (phase 1 baseline), for the same work (one pass over the upper triangle
  and one reduction). Probably the vectorisation of the search for max
  |a_ij|: the reference is compiled with `-fp-model strict`, which
  restricts how the compiler may reorder floating-point reductions (not
  verified). The unscaling of the eigenvalues is
  negligible either way. (These are matrices inside the bounds, which are
  not scaled; a scaled matrix adds one pass over the upper triangle.)
- Totals: port and reference equal within the noise; the differences
  change sign between the pairs. Run 3 had one disturbed repeat (mean
  45.1 s against a best of 42.2 s), which is why the best of the repeats
  is compared.
- The other stages are unchanged (still Fortran) and take the same time
  as in the baseline.

### Tiny matrices break the reference (found in step 2.1)

`benchmark_solver --impl reference --check --magnitude M` (test matrix times
M), p = 2, Claude's sandbox:

| M (max \|a_ij\| ~ M) | n = 50                | n = 200               |
|------------------------|-----------------------|-----------------------|
| 1e-60 .. 1e-76         | residual ~2e-15       | residual ~2e-15       |
| 1e-77                  | residual 1.7e-15      | **NaN**               |
| 1e-78 .. 1e-300        | **NaN**               | **NaN**               |
| 1e60 .. 1e76           | residual ~2e-15       | residual ~2e-15       |
| 1e77 .. 1e300 (scaled down) | -                | residual ~3e-14       |

The failure sets in at about s^(1/4) ~ 1.2e-77 (s = 2^-1022), the
mirror image of the upper bound s^(-1/4) ~ 8.2e76 that the reference does
use. Matrices with max |a_ij| below rmin ~ 1.5e-146 are scaled *up to*
rmin, still in the failing range. Fix: D15 (step 2.2).

The port after step 2.2, same runs (`--impl penta`): residual 1.6e-15 ..
2.2e-15 and orthogonality about 2e-16 for every M from 1e-300 to 1e300,
n = 50 and 200 (M = 1e-60, 1e-76, 1e-78, 1e-100, 1e-150, 1e-300, 1e76,
1e77, 1e100, 1e300). Only a subnormal matrix (M = 4e-320, elements with
a few significant bits) gives residual 4e-4 .. 9e-4: its eigenvalues are
subnormal too and cannot be represented to more than a few bits; the
eigenvectors stay orthogonal (2e-16).

A related oddity in the reference's C++ part: the Fortran interfaces of
`eigen_loop_start_C`, `eigen_loop_end_C`, `eigen_translate_l2g_C`, ...
(`eigen_libs0.F`) declare `integer(c_int)` arguments and results, while
the C++ definitions (`eigen/eigen_libs0_C.cpp`) take and return `int64_t`.
That works on x86-64 only because 32-bit register writes clear the upper
half; it is undefined behaviour. The port does not use these functions.

### Linux workstation (Kon): the performance target

Intel Core i9, 8 cores, 3.5 GHz, 128 GiB; Intel oneAPI (ICPX, ifx, Intel MPI,
MKL). It stands in for the cluster during development; cluster runs follow
when the port is well tested locally. p = 4 (grid 2x2, order 'C'),
`OMP_NUM_THREADS=4`, seed 1, best of the repeats:

| n     | `src` time [s] | `src_213` time [s] | nominal GFLOP/s (`src`) | peak RSS / process (`src`) |
|-------|----------------|--------------------|-------------------------|----------------------------|
| 1000  | 0.095          | 0.087              | 35.0                    | 132 MiB                    |
| 2000  | 0.474          | 0.480              | 56.2                    | 175 MiB                    |
| 3000  | 1.448          | 1.430              | 62.1                    | 221 MiB                    |
| 10000 | 44.38          | 44.04              | 75.1                    | 993 MiB                    |
| 20000 | 346.7          | 343.3              | 76.9                    | 3379 MiB                   |

- `src` and `src_213` perform the same (within 1 % for n >= 2000). `src`
  stays the reference, and these `src` times are the performance target for
  the port, on this machine and in this configuration.
- Time scales as n^3 (n = 10000 -> 20000: factor 7.8).
- 4 processes x 2 threads (no hyperthreading) is faster: n = 10000 in
  42.11 s (79.2 nominal GFLOP/s, 919 MiB), 5 % less than with 4 threads.
  **Reference configuration from now on: p = 4, `OMP_NUM_THREADS=2`.**
  Port and reference are always compared in the same configuration, on the
  same machine, in the same session; the table above is for orientation.
- Peak memory: about 130 MiB per process for MPI/MKL, plus about 4.3 local
  blocks (n^2/p doubles) at n = 20000; see section 1.
- Accuracy, n = 5000: residual 4.0e-15, orthogonality 9.4e-17, eigenvalue
  error against numpy 3.2e-14 (tolerance n eps = 1.1e-12).

### Baseline of the port (step 1.6, end of phase 1)

`PentaSolver` with all stages still Fortran (D14) against the reference's
`eigen_sx`, `benchmark_solver --impl penta|reference --n 10000 --repeat 2`,
Kon's Linux workstation, p = 4 (grid 2x2), `OMP_NUM_THREADS=2`, one session,
runs interleaved in this order:

| run | impl      | time [s] (best of 2) | mean [s] | peak RSS / process |
|-----|-----------|----------------------|----------|--------------------|
| 1   | penta     | 42.069               | 42.088   | 960 MiB            |
| 2   | reference | 42.145               | 42.180   | 963 MiB            |
| 3   | penta     | 42.144               | 42.157   | 960 MiB            |
| 4   | reference | 42.250               | 42.256   | 965 MiB            |

- Port and reference are equally fast. Each run is about 0.06 s slower
  than the one before, whichever solver it is (the machine warms up during
  the session), and the port is never slower than the reference run after
  it. A first measurement with the reference run first had shown the port
  0.1 % behind (42.160 s against 42.109 s): the same drift, in the other
  order. So comparisons are made in interleaved runs, in both orders.
- The C++ driver costs nothing measurable: the four stage times add up to
  the total within a millisecond.
- Stages of the port (best run): scaling 0.029 s (0.1 %), reduction
  20.71 s (49 %), divide-and-conquer 14.66 s (35 %), back-transformation
  6.67 s (16 %). These per-stage times are the targets for phases 2-5.
- Residual and orthogonality: identical to the reference (bit-for-bit equal
  results, step 1.5).

### macOS (Kon)

p = 4, `OMP_NUM_THREADS` not set (16 threads per process):

| n    | time [s] | peak RSS / process |
|------|----------|--------------------|
| 1000 | 6.29     | 44 MiB             |
| 2000 | 30.96    | 74 MiB             |
| 3000 | 77.49    | 120 MiB            |

These times are dominated by oversubscription (4 processes x 16 OpenMP
threads, plus OpenBLAS's own threads, on one laptop) and are not meaningful
for performance, which is not a concern on macOS (D7). For quicker test runs
there: `OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1`.

## 7. Open questions

None at the moment.

## 8. Resolved questions

- **Q1** Code location: `cpp/` (D10).
- **Q2** Build system: CMake (D10).
- **Q3** Tests: plain executables + CTest (D10).
- **Q4** Stages: plain functions for now (D4).
- **Q5** Grid order: keep `'R'`, drop Cartesian topology detection (D12).
- **Q7** `Log`: structure as in D13, `info` from rank 0 only (D13).
- **Q6** Cluster toolchain: Intel oneAPI (ICPX, Intel MPI, MKL) (D7).
- **Q8** Memory: 64 GiB per rank available; D&C workspace taken as is for
  now (section 1).
- **Q9** Eigenvalue tolerance against numpy: `n * eps` (D8).
