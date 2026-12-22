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
measured in Phase 0.5 (Fortran baseline) and Phase 6 (synthetic runs beyond
the int32 limit, step 6.4: 4.0-4.1 local blocks per process; the target run
itself is outside the project's scope). Reducing the D&C workspace without
losing performance is a possible later topic (phase 8), not part of the port
itself.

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

    PentaSolver(MPI_Comm comm, const Options &options);
    explicit PentaSolver(MPI_Comm comm);   // default options
    ~PentaSolver();

    // Local storage this rank must provide for an n x n matrix
    // (replaces eigen_get_matdims; padding mode 'O' is always used).
    // Also answers "which global row/column is my local row/column".
    LocalLayout layout(Index n) const;

    // a: in = local part of symmetric A (full storage), out = destroyed.
    // w: all n eigenvalues, ascending, on every rank.
    // z: local part of the eigenvectors.
    void solve(Index n, double *a, Index lda, double *w, double *z, Index ldz);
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

Extended in route P's step S11 (optimisation.md, L1; Kon): the method for
the eigenproblem of the pentadiagonal T is an option,
`Options::pentaEigensolver` = `PentaEigensolver::DivideAndConquer` (the
default) or `PentaEigensolver::BisectAndInvIter`; the stage time
`Timings::divideAndConquer` is renamed `Timings::pentaEigenproblem` (the
subproblem it solves, not the generic "eigensolver" of the whole library),
and `Timings::bisectAndInvIter` (`BisectAndInvIterTimings`) holds the parts
of BI2 (bisection, grouping, vectors, exchange, order; zero with the
divide-and-conquer). The benchmark's `RESULT` field `dc` became
`penta_eigenproblem`, with `penta_eigensolver=dc|bi2` and, for bi2,
`bi2_bisection` .. `bi2_order`. The method was first called
`InverseIteration`; renamed after S11 (Kon) to `BisectAndInvIter`, "B&II":
bisection and inverse iteration, the name of its two halves, beside
`DivideAndConquer`, "D&C" (D11 has the exception for the abbreviation).
After S13 (Kon, 2026-12-21) the short name became "BI2", as "B&II" is hard
to say aloud: B I I = B I², named like MR³ (MRRR); also in the log lines,
the benchmark's option value and fields (`bi2`, `bi2_*`, before `bii`) and
the CTest names. The identifiers (`BisectAndInvIter`, ...) stay.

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
  so the Fortran can still be read side by side. One deliberate exception
  (Kon, after route P's S11): `BisectAndInvIter`, "BI2" (until 2026-12-21
  "B&II"; D9), the bisection
  and inverse iteration for the pentadiagonal T, abbreviated to mirror
  `DivideAndConquer`, "D&C": the same length, "And" at the same place, and
  both name their method by its verbs (bisect, and inverse-iterate).
- Classes: private and protected data members are named `m_` + camelCase
  (`m_size`, `m_blacsContext`); the `private` (or `protected`, see the
  tests below) section comes before the `public` one (Kon, step 1.2 review). Plain data structs with public fields
  keep plain names. Public nested types that private members need (e.g.
  `PentaSolver::Options`) come in a first, short `public` section before the
  `private` one (Kon, step 1.5 review).
- Braces (Kon, step 1.4 review): the opening brace of every block goes on a
  line of its own, indented like the statement (Allman style): namespaces,
  classes, functions, `if` / `else` / `for` / `while` / `switch`, lambda
  bodies. `else` starts a new line after `}`. Brace initialisers
  (`const Case cases[] = {`) and one-line bodies of short members
  (`int rows() const { return m_rows; }`) stay as they are.
- Constructor initialiser lists (Kon, after step 7.2): the colon ends the
  signature's (last) line, and each initialiser, base classes included,
  stands on a line of its own, indented 4 more than the signature; also
  for a single initialiser:
  ```cpp
  DivideAndConquer::DivideAndConquer(const ProcessGrid &grid, Index n, Index ldz) :
      m_grid(grid),
      m_n(n),
      ...
  {
  ```
- Pointers into arrays are formed by subscripts, never by pointer
  arithmetic (Kon, route P's step S10a review): `&z[j * ldz]`, not
  `z + j * ldz`; `&v[static_cast<std::size_t>(k * ld)]` for a
  `std::vector`, not `v.data() + k * ld` (`v.data()` alone for the start).
  For a `std::vector` the index must lie inside it (`operator[]` requires
  it, and hardened builds check it), so a segment that may be empty at
  the end is addressed by index instead (`VectorRedistribution`). The one
  exception: the end of a range that an algorithm or a container takes as
  two pointers stays `p + n` (`std::copy(source, source + rows, out)`,
  `std::vector<double> x(z, z + n)`). It is one past the last element, so
  `&p[n - 1]` would drop that element, and `&p[n]` is not allowed for a
  `std::vector` (Kon, S10a review).
- `*`, `&` and `&&` of a declarator belong to the name, not to the type
  (Kon, after step 7.2): `double *a`, `const ProcessGrid &grid`,
  `char **argv`, `PentaSolver(PentaSolver &&other)`, `const auto &x`,
  `double *const p`, return types `double *data()`, `const Options
  &options() const`; where no name follows, with a space before the symbol
  (`static_cast<double *>(p)`, `std::vector<double *>`,
  `PentaSolver(const PentaSolver &) = delete`). So `int *a, b;` shows that
  only `a` is a pointer.
- Namespaces (Kon, after step 7.2): their contents are not indented; `.cpp`
  files enclose their definitions in the namespace (no `using namespace`),
  and names from `std` keep their `std::` (no `using namespace std`), so
  that every name shows where it comes from.
- Every semantic unit is a class; namespaces only group classes (Kon, step
  1.4 review). A unit without state (`Log`, `MPI`, `Lapack`, `CachePadding`,
  `Math`, `Version`, the test helpers `TestMatrix` and `Verification`) is a class
  with a deleted constructor and static members only, so that a call always
  names its unit (`MPI::bcast`, `Lapack::toInt`). Namespaces: `EigenExa`
  (the library), `EigenExa::Testing` (tests and test support),
  `EigenExa::Benchmarks` (benchmark programs).
- Helpers, constants and state belong to their class as private members,
  also when only one `.cpp` file uses them (Kon, step 1.4 review): e.g.
  `MPI::pathFor`, `MPI::m_chunkLimit`, `Log::timestamp`,
  `LocalLayout::workspaceExtent`. No anonymous namespaces in the library or
  the test support. Private static data members are named `m_` like other
  data members; constants `k` + CamelCase (`kDefaultChunkLimit`).
- Exceptions: the declarations of the external Fortran routines
  (`extern "C"` in `src/Lapack.hpp`: `pdgemm_`, `descinit_`, ...), which are
  the libraries' interface, not ours. Tests and benchmarks have no exception
  (Kon, step 4.2 review; Q10):
- Tests and benchmarks (Kon, step 4.2 review): each program defines its
  class (`MathTest`, `ScalingTest`, ... in `EigenExa::Testing`;
  `ReductionBenchmark`, `SolverBenchmark` in `EigenExa::Benchmarks`), with
  the checks or measurements as members and a static `run(argc, argv)` that
  `main` calls; programs without helpers (the smoke tests) only have
  `main`. Pass/fail bookkeeping is `Testing::Checks`
  (`tests/support/Checks.hpp`: `check`, `everywhere`, `sameBits`,
  `sameValues`,
  `summarise`, which also gives the exit code). What several programs need
  lives in the support classes: `TestMatrix` (`local`, `full`, `fillLocal`
  with a magnitude, `splitMix64`, also for the reduction benchmark's
  inputs), `Verification::serialEigensystem`, `CommandLine::splitList`,
  `RawFile::writeDoubles` (a wrong command line ends the job through
  `Log::fail`, as in the library); and in the library where it is the
  library's knowledge: `ProcessGrid` gives the grid geometry also to the
  reduction benchmark, and `ProcessGrid::orderLetter` /
  `orderFromLetter` convert between `GridOrder` and the reference's 'C' /
  'R'. A test that needs internals of a unit derives from it, and the unit
  declares those members `protected` instead of `private` (`MPI`,
  `Scaling`; `BackTransformation` and `PentadiagonalReduction` until
  their lockstep tests went, optimisation.md roadmap item 8): no friend
  classes, no public "for testing" functions. `protected` only on demand
  (Q11): `private` still says that nobody else uses a member.
- No test code in the library (Kon, step 4.3 review): no members,
  counters or branches that only a test reads; they make the library
  harder to understand, and making the code clear is one of the port's
  aims. A test checks what the library computes, against the reference
  or against the expected effect of an agreed deviation (D23, now C12).
- One definition per function (Kon, step 4.2 review; doc/TASK.md, coding
  style): nothing is implemented twice. A helper that more than one class
  needs moves into a helper class and is used everywhere, also in the tests
  and the test support; e.g. `Math` (`src/Math.hpp`: `ceilDiv`, `roundUp`,
  `cyclicCount`), which replaced private copies in `LocalLayout`,
  `VectorRedistribution`, `PentadiagonalReduction` and `TestMatrix`
  (`cyclicLocalCount`), and inline formulas for the same in
  `BackTransformation`, `CachePadding`, `Scaling`, `PentaSolver` (`lde`) and
  the tests. Plain casts (`static_cast<std::size_t>`) are written out, as
  everywhere else, rather than wrapped. Exception: test code that mirrors a
  reference routine line by line (the lockstep driver's loop bounds in
  `test_pentadiagonal_reduction.cpp`) keeps the reference's expressions.
- Arithmetic that could overflow `int` (Kon, step 6.0 review): the
  variable is `Index`, the `int` operand is cast up where it is compared
  or combined (`for (Index r = 1; r * r <= static_cast<Index>(nProcs);
  ++r)`), and the value is cast down to `int` where an `int` is needed;
  no inline widening of one operand (`Index{r} * r`).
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
  `PentaSolver::lastTimings()`. Since optimisation.md A0.2a (Q34) the
  times are measured only with `logTimings` (otherwise all 0), through
  the internal `Timer`.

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
  back-transformation, already C++ in the reference
  (`eigen_common_trbakwy_dbl`), was called directly until it was ported
  (step 3.4); the tests still call it as the reference. Each function of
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

*Step 5.9:* the last stage is C++, so the bridge went then instead of in
phase 7 (Kon left the timing to me): `FortranStages` (C++ and
`src/fortran/FortranStages.f90`) is removed, the library compiles and
links no Fortran, and `PentaSolver` no longer calls `eigen_init` /
`eigen_free`. The tests take the reference's `eigen_init`, `eigen_free`
and `eigen_dcx` from the test shim (`eigenexa_reference_init`, `_free`,
`_dcx`). Limitations 1 and 2 are gone; 3 is checked where sizes reach
BLAS, LAPACK and ScaLAPACK (`Lapack::toInt`) until phase 6; 4 is gone
(the C++ stages assume no alignment; `test_penta_solver` now also solves
with an odd padding of the leading dimensions, accuracy only, since the
reference cannot). `EIGENEXA_HAVE_FORTRAN_STAGES` now only means that the
build has the reference; `solve()` stays unavailable without it (ILP64)
until phase 6 compiles and tests it there (lifted in step 6.1, where the
flag went as well, D30).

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
  an even reduction block size (D22; odd ones give wrong eigenpairs in
  `eigen_sx`), and the same number of OpenMP threads on all processes (as `eigen_init`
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

### D16. Sum reductions: `MPI_Allreduce` in place. **Agreed** (measured in step 3.0)

The reference's `reduce` (C++ `src/comm/comm.hpp`, Fortran `reduce_dbl` in
`src/comm.F`, the same logic) chooses between `MPI_Allreduce` and two
hand-written algorithms: `ALLREDUCE_sum` (every process sends its vector to
rank 0, which sums them in rank order; `MPI_Bcast`) and
`ALLREDUCE_binary_sum` (a binary tree of point-to-point messages towards
rank 0; `MPI_Bcast`). The choice depends on the compiler:

| Build                         | n < max(p, 32)  | longer vectors  |
|-------------------------------|-----------------|-----------------|
| GCC, gfortran                 | `MPI_Allreduce` | `MPI_Allreduce` |
| icpx (C++ back-transformation, and the Fortran's `reduce_dbl_C`) | gather sum | `MPI_Allreduce` |
| ifort, ifx (Fortran `reduce_dbl`) | gather sum  | `MPI_Allreduce` |
| ifort, ifx, `I_MPI_ADJUST_ALLREDUCE` = 4, 6 or `I_MPI_ADJUST_REDUCE` = 3, 4, 6 | gather sum | binary tree |

The Fortran tests `__INTEL_COMPILER`, the C++ `__INTEL_LLVM_COMPILER`.
With ifort and ifx, `repro_check` reads the `I_MPI_ADJUST_*` variables
(`src/eigen_libs0.F`), and the communicator gets the info `I_MPI_CBWR=2`
(reproducible collectives in Intel MPI; `eigen_init_comm_setup`, again
only under `__INTEL_COMPILER`). (Corrected in step 4.4: this text first
said that only classic ifort defines `__INTEL_COMPILER`; ifx defines it
too, as its release date, e.g. 20260101, so ifx builds of the reference
take the Intel paths of the Fortran, like ifort builds.) Both
hand-written algorithms sum with Kahan compensation, in C++ and Fortran:
`#define Kahan 0` followed by `#ifdef Kahan` switches it on, probably not
intended.

Note: our `ProcessGrid` sets `I_MPI_CBWR=2` whenever the MPI is Intel MPI
(`I_MPI_VERSION`); so does the reference built with ifort or ifx (see the
correction above), so both run their collectives in the same mode. The
benchmark measures its cost (`--cbwr`).

Kon observed in 2024 (ifort, cluster) that the hand-written reductions
were faster; he expected `MPI_Allreduce` to be at least as fast. Step 3.0
measured it (`benchmarks/benchmark_reduction`; results in section 6,
"Reductions"), on Kon's workstation (Intel MPI 2021.18, 2-8 processes) and
on the cluster (Intel MPI 2021.14, 32 processes on 4 nodes):

- `MPI_Allreduce` in place is the fastest, or within a few percent of it,
  for every length on the cluster, both within a node (process columns)
  and across nodes (all 32 processes). Across nodes the hand-written
  algorithms lose by far: the tree 1.5-4.4 times slower, the gather up to
  20 times (it funnels all data through rank 0).
- The only exceptions are on the workstation, for vectors of about 1M
  doubles (8 MB) and more: with 2-process communicators the gather is
  up to 14-22 % faster (around 0.7M: within 3 %), with 8 processes Intel
  MPI's own `MPI_Reduce` + `MPI_Bcast` up to 24 %. That is the MPI library's algorithm choice on
  that machine (tunable with `I_MPI_ADJUST_ALLREDUCE`), not a reason to
  hand-write reductions. In the reference configuration (n = 10000,
  2 x 2) the 78 block reductions of 705542 doubles take 0.30 s in the
  reference (out of place) and 0.26 s in place; the gather would save
  another 8 ms of the 6.67 s back-transformation.
- In place beats out of place almost everywhere (no copy); on a grid with
  one process row the reference still copies the whole vector twice.
- `I_MPI_CBWR=2` costs about 0.2 us on short vectors over 4 processes and
  nothing measurable on long ones; running from the master thread of an
  OpenMP region changes nothing.
- Kahan makes the hand-written sums 20-100 % slower on long vectors. With
  the p terms of a reduction it can only gain a fraction of an ulp; with 2
  processes (every process column of the test grids and of the reference
  configuration) every algorithm returns the correctly rounded sum.

So the 2024 observation does not reproduce with the current Intel MPI;
its cause (older Intel MPI, `I_MPI_ADJUST_*` settings, the fabric) stays
unknown.

Decision: every sum reduction goes through `MPI::allreduceInPlace`
(`MPI_Allreduce` with `MPI_IN_PLACE`); no hand-written algorithms, no
Kahan, no choice by compiler or length. `ProcessGrid` keeps
`I_MPI_CBWR=2` (run-to-run reproducibility, as the reference intended,
for a negligible cost). Consequence for the bit-for-bit tests (GCC builds
use `MPI_Allreduce` anyway): with 2 processes every algorithm computes the
same a + b (also with the Kahan correction), and the normalisation sums
one nonzero value with zeros, exact in any order; so all current test
grids (process columns of 1 or 2) and the reference configuration (2 x 2)
stay bit for bit in Intel builds too. A short reduction over a process
column of 3 or more could differ at rounding level.

This happened in step 4.4 (`v := A u` on the 2 x 3 grid, Kon's Linux
workstation, reference compiled by icpx and ifx): the reference sums v over
the grid row of 3 processes by hand when it has fewer than 32 elements
(L < 32), and v differed from the port's by up to 2.7e-15 relative to the
column's largest |v| (reproduced in the sandbox by compiling the reference's
`comm.hpp` path for icpx). The lockstep test compares v with a tolerance
(1e-13) exactly where the reference sums by hand (icpx builds; a grid row or
column of 3 or more processes; fewer than max(processes, 32) elements),
and bit for bit everywhere else.

### D17. Dead code of the reference's back-transformation is not ported. **Agreed** (Phase 3 plan)

The parts listed in the Phase 3 plan (section 5) as dead or ineffective:
the overlap auto-tuning compiled out of the C++, the timing values carried
in the block reductions (their 6 slots stay, as zeros), the
cache-alignment offsets, the unused `nss` argument and the `TIMER_PRINT`
output. Everything that determines the arithmetic (BLAS call shapes,
tiles, padded S, message lengths) is kept.

*Since optimisation.md C7*: the 6 slots and the padding of S to 256 x 256
are gone too; the block's message is S's lower triangle (packed) and W,
and S has leading dimension blockSize. This changes the message length,
so with 3 or more processes in a grid column the bits may differ from the
reference's at rounding level (MPI's choice of reduction algorithm).

### D18. Floating-point model of the library. **Agreed** (found and implemented in step 3.0, revised with Kon)

The reference compiles all its C++ (`comm_C.cpp`, `trbakwy4_C.cpp`, the
FS and D&C helpers, ...) with `CFLAGS0`, i.e. **at `-O0`**, plus
`-fp-model strict` with Intel compilers (`src/Makefile.am`,
`configure.ac`: `I_BASE`); its Fortran with `-O3 -fp-model strict` (Intel)
or `-O3` (gfortran). So in the reference no compiler reassociates
floating-point operations, and its own code is not contracted into FMAs
(the default configure passes no architecture flags either, and the x86-64
baseline has no FMA instruction). icpx's default `-fp-model=fast` does
both, and may assume that there are no NaNs or infinities: the benchmark's
Kahan variants, built that way, evidently lost their compensation (their
results are bit for bit those of the plain sums on the workstation and the
cluster, while with GCC Kahan does change them; section 6), and a check
like the scaling's `std::isfinite` could be optimised away.

Decision:

1. **Never reassociate, never assume finite values**, in every build: no
   `-fp-model=fast`, no `-ffast-math`. icpx gets `-fp-model=precise`;
   GCC and Clang need nothing for this.
2. **Contraction to FMA is an option**, `EIGENEXA_FP_CONTRACT`
   (`AUTO` / `ON` / `OFF`; `EIGENEXA_FP_CONTRACT_ENABLED` in `Config.hpp`,
   since phase 9's P9a in the internal `BuildDetails.hpp`):
   - `OFF` (`-ffp-contract=off`): the default (`AUTO`) of builds with the
     reference. The port's own arithmetic is then compared bit for bit
     with the reference (from step 3.1 on).
   - `ON` (`-ffp-contract=on`, fusion within one expression only, as the
     C++ standard permits): the default of release builds (without the
     reference). One rounding instead of two per multiply-add; the gain is
     speed in compute-bound loops of our own (phase 4), while the accuracy
     changes at rounding level only (error bounds of the same order).
     GCC before 14 treats `on` as `off` for C++.
   - In a build with the reference and contraction `ON`, comparisons with
     the reference use tolerances instead of bitwise equality (added with
     the first test that needs it, step 3.1).
   Turning FMA on in the reference instead is no alternative: which
   operations a compiler fuses depends on the code's shape, the
   optimisation level, vectorisation and the front end, so the port (other
   language, restructured loops) would not fuse the same ones, and bitwise
   comparison would be lost for the whole port.
3. **Architecture flags** (`-march=native`, `-xHost`, ...) stay the user's
   choice through `CMAKE_CXX_FLAGS` for now; without them x86-64 code has
   no FMA at all. A proper option and its measurement come in phase 8
   (Kon, phase 7 plan; first planned for phase 4 or 7).
   *Since optimisation.md C1*: the option `EIGENEXA_ARCH` (`NONE` by
   default, `NATIVE`, or a `-march` value such as `x86-64-v4`), `-march`
   for every compiler (Intel's `-x` options are not used: their code
   refuses to run on AMD), C++ only; the benchmark's digest line names
   it (`arch=`), since it decides the bits together with the three
   settings below.
4. **Porting rule**: contraction can break exact cancellation and symmetry
   (`x*x - y*y` with `x == y` becomes `fma(x, x, -(y*y))`, the rounding
   error of `y*y`, possibly negative; `a*b + c*d` becomes `fma(a, b,
   c*d)`, not symmetric in the two pairs). Where the reference relies on
   such identities, the C++ splits the expression into separate statements
   (which `-ffp-contract=on` never fuses); where an FMA is wanted on
   purpose, it is written as `std::fma`.

Implemented in `cpp/CMakeLists.txt` (`add_compile_options`, C++ only,
for this directory tree only, so programs that use the library keep their
own flags). icpx reports `-ffp-contract=off` after `-fp-model=precise` as
overriding the model (`-Woverriding-option`); since only the contraction
is meant to change, that warning is silenced in exactly this case. Cost of no reassociation and no contraction: none
measurable, since our loops are memory-bound and the heavy work is in BLAS
(MKL / OpenBLAS keep their own kernels, with FMA).

Side note: since the reference's C++ back-transformation runs at `-O0`,
its non-BLAS loops (normalisation, copies, the Kahan sums) are slower than
they need to be; the ported stage may come out faster than the reference.

### D19. One `MPI_Allgather` gathers a block of reflectors. **Agreed** (step 3.2)

The reference's `trbakwy_datacast` (with `USE_BCASTW`, its only active
variant) has two paths: if the grid row's size y_nnod divides the block
size m, every process packs its columns of the block and one
`MPI_Allgather` collects them; otherwise it broadcasts the block in groups
of y_nnod columns, one `MPI_Bcast` per column for groups of up to 4, one
`MPI_Allgatherv` per group beyond. Decision: always the first path, with
equal shares of ceil(m / y_nnod) columns per process (the last one unused
where a process owns fewer columns). It is the reference's own path
whenever y_nnod divides m (with the default m = 128: whenever the number
of grid columns is a power of two), one collective instead of up to m
otherwise, and only `MPI::allgather` is needed (no `MPI_Allgatherv` with
64-bit counts).
The data moved per process grows by at most one column. Since the
datacast only moves data, V is the same either way (tested on 1-6
processes, both paths of the reference). Kon: one call is better than
many unless proven otherwise.

### D20. The reduction is ported in the reference's Intel and generic variants, chosen at build time, with its thread partition. **Agreed** (Phase 4 plan; revised in step 4.4), **superseded by C2**

*Superseded* (optimisation.md, C2): `multiplyMatrix` has one kernel of its
own, plain loops (`multiplyPanel`, `multiplyGroup`, `multiplyColumn`):
panels of 256 local columns dealt to the threads, in a panel shares of 16
columns streamed down together in chunks of 160 rows, groups of 4 columns
(unroll-and-jam), the dot products summed in vector lanes (`omp simd
reduction`), U u summed over the panels in panel order. It reads A only
(no zeroing below the diagonal) and its result does not depend on the
number of threads. `EIGENEXA_REDUCTION_KERNEL` and
`EIGENEXA_REDUCTION_KERNEL_INTEL` are gone; the lockstep test compares v
within a tolerance and the whole stage by the eigenvalues of T. The text
below is D20 as decided in phase 4.

The reduction's hand-written kernels fix the order of every floating-point
operation (unrolling by 4 and 6, row blocks of 576, chunks of 96, explicit
partial sums), and the matrix-vector kernel exists in five variants chosen
by the Fortran compiler. Decision: port the variants our references run,
loop for loop; give each thread the same columns as the reference and sum
the threads' partial vectors in the same order.

The plan assumed that both references, gfortran (macOS) and ifx (Linux),
run the generic variant. ifx, however, defines `__INTEL_COMPILER` (found in
step 4.4: the lockstep test failed on Linux), so the Linux reference runs
the Intel variant. Both variants are ported (Kon, step 4.4 review): they
differ in two constants only, both with groups of 4 columns
(`DO_UNROLL`):
- Intel: all rows in one block (`K_LOOP` 0), each thread takes 16
  consecutive columns at a time (`DO_ITR` 4: 4 groups), so the columns
  taken one by one are the first count mod 16; the rows zeroed below the
  diagonal reach 15 grid columns down; chunks of 160 rows;
- generic: blocks of 576 rows (`K_LOOP` 1, `LX`), shares of 4 columns
  (`DO_ITR` 1), single columns count mod 4 per block; zeroing 3 grid
  columns down; chunks of 96 rows.
(The chunk size does not change the arithmetic.) CMake option
`EIGENEXA_REDUCTION_KERNEL` = `AUTO` (default), `INTEL`, `GENERIC`; `AUTO`
takes the variant of the reference's Fortran compiler (CMake's
`CMAKE_Fortran_COMPILER_ID` `Intel` or `IntelLLVM`: Intel, otherwise
generic) and Intel without the reference, the variant the authors tuned
for x86-64 (`EIGENEXA_REDUCTION_KERNEL_INTEL` in `Config.hpp`,
`PentadiagonalReduction::kIntelKernel`).

Consequences: bit for bit equal to the reference built with gfortran, ifx
or ifort, for the same number of threads (as the reference, the result
depends on the number of threads); not equal to a reference built with the
Fujitsu, IBM or NEC compilers (other variants; CMake warns). Two variants
are against keeping the port distilled (Kon); accepted for now, to keep
the bitwise comparisons on both platforms. Any simplification (one
variant, BLAS `dsymv`-like kernels, a thread-count-independent sum)
belongs to phase 8.

### D21. One collective over the grid column redistributes a vector from rows to columns. **Agreed** (Phase 4 plan; refined in step 4.1: `MPI_Allgatherv`)

The reduction often turns a vector distributed like the rows of A (process
(r, c) holds the elements g with g mod rows = r, the same on every process
of grid row r) into one distributed like the columns (elements g with
g mod cols = c). The reference's `datacast2` has three paths: copies on a
1 x c grid, one broadcast per grid column from the diagonal process on
square grids, and on other grids a scheme over two extra communicators
derived from gcd(rows, cols) (`w_COMM_WORLD`, `z_COMM_WORLD`, the tables
`p0_`, `q0_`). Decision: on every grid, each process of grid column c
contributes the elements it holds with g mod cols = c, and one collective
over the grid column (`colComm`) gives every process all of them. Only
data moves, so the result is the same (tested bit for bit against the
reference on square and non-square grids), and no extra communicators or
tables are needed. The amount of data received per process is the same as
in the reference (n / cols per vector); the count of messages may differ,
which the benchmark of step 4.7 shows.

Refinement in step 4.1 (`VectorRedistribution`): grid row r shares
elements with grid column c only if r = c modulo gcd(rows, cols), so only
rows / gcd processes of a grid column contribute, each about n / lcm(rows,
cols) elements per vector. A plain `MPI_Allgather` needs equal blocks from
all rows processes, which would move gcd(rows, cols) times the data (rows
times on a square grid, where one process holds everything). So the
collective is `MPI_Allgatherv` with the exact counts (0 for the processes
without shared elements), and `MPI_Bcast` from the only contributor where
there is just one (rows divides cols: square grids as in the reference,
1 x p without communication, 2 x 4, ...). Both vectors of a pair travel in
one message, as in the reference.

### D22. The reduction block size must be even. **Agreed** (Phase 4 plan, implemented in step 4.0)

With an odd block size the reference computes wrong eigenpairs, silently
(section 6, "Other reference bugs"). Decision: `PentaSolver` fails
(`Log::fail`) for an odd `reductionBlockSize`, as for a non-positive one
(rounding it up silently would hide a wrong setting). The default (48) is
even.

### D23. A pair whose second Gram pivot is negative drops its second reflector. **Agreed** (implemented in step 4.3), **superseded by C12**

*Superseded* (optimisation.md, Q33 and 5.2.2, step C12): the tests
without the reference (A0.1c, A0.1d) found that the exact tests and D23
do not suffice: a nearly dependent pair whose first pass cancels to
s22 = 0 loses a remainder from T (residuals up to 2e-11), A already
tridiagonal (u_1 = 0) loses T's entry u_0(L - 1), and the unscaled
all-ones matrix reduces rounding noise until the scalars overflow. C12
replaces D23 by three rules: only the second pass decides dependence
(s22 <= 0.5 t22 of that pass, or negligible); a squared norm is
negligible if <= (eps max |a_ij|)^2 over the upper triangle of A; for
u_1 = 0, u_0(L - 1) goes to T as it is. Ordinary matrices keep the
reference's bits; the lockstep test compares the dependent pairs only by
finiteness and their stages by the invariants. The text below is D23 as
decided in step 4.3.

`compute_u` orthogonalises a pair of columns through the Cholesky
factorisation of their 2 x 2 Gram matrix: s22 = t22 - s12 t12 is the
squared norm of the second column after removing the first. In exact
arithmetic s22 >= 0; the reference drops the second reflector only for
s22 == 0 and takes sqrt(s22) otherwise. For a rank-deficient pair rounding
can make s22 slightly negative, sqrt gives NaN, and the NaN spreads through
the whole matrix: `eigen_sx` returns 100 NaN eigenvalues for the 100 x 100
matrix of all ones on one process (n = 10, 20, 30, 50, 200 and 4
processes happen to work; found with the lockstep test, which now has an
all-ones case: at column 93, s22 = -2^-348 after the exact rank-1 part was
reduced and only rounding residue is left). Low-rank matrices are
realistic inputs.

Decision (Kon, step 4.3 review): the loop of both passes keeps the
reference's test (`mask0 = s22 != 0`); after the loop, a negative final
s22 drops the second reflector (`if (s22 < 0)`: u_0 := 0, as for
s22 == 0). The final s22 is accurate: the second pass computes it from
the already orthogonalised column, so no cancellation is left, and it is
negative only when that column is rounding residue. A negative s22 of the
first pass, by contrast, is a cancellation result and still serves the
orthogonalisation; the reference produces no NaN from it, and dropping it
there would change results the reference gets right (the lockstep test
found such pairs on a 2 x 4 grid). NaN stays NaN, as in the reference
(`NaN < 0` is false). So the result changes only where the reference
produces NaN, and the port stays bit for bit equal everywhere else.

Exact zero tests (`s22 != 0`, `t11 != 0`) are standard in this place, as
in LAPACK's `dlarfg` (`xnorm == 0`): a Householder reflector is
scale-invariant, so a tiny positive s22, rounding residue, still gives an
orthogonal (only meaningless) reflector, which is harmless. A threshold
relative to the column norm, the textbook numerical-rank test, would drop
such reflectors too, but changes results against the reference; it is a
phase 8 candidate. Wherever the reference turns finite inputs into NaN
in `compute_u` (2 pairs of the all-ones case on 1 x p grids), the lockstep
test expects the reference's outputs with D23 applied: u_0 = 0 above row
L (panel buffer, u_x, u_y), sigma_0 = 0 in e and 1 / beta_0 = 1 in c, and
everything else (u_1, sigma_1, beta_1, the other entries of e), which D23
does not touch, bit for bit equal to the reference's; the port's e and c
must be finite. (In these pairs u_0 is already exactly 0 after the second
pass, so only sigma_0 and beta_0 change.)

### D24. The reduction's parts open their own parallel regions; communication between them. **Agreed** (step 4.4; agreed in step 7.0)

The reference runs the whole reduction in one OpenMP parallel region
(`eigen_prd_stub`): every part is called by all threads, the master thread
alone communicates or runs the sequential parts (`compute_u`,
`local_2update`, the panel loads and stores), and barriers separate the
parts. Proposal: as in the back-transformation (steps 3.1, 3.3), every
member of `PentadiagonalReduction` is called from one thread, outside
parallel regions; a member that computes in parallel opens its own region
(`multiplyMatrix`: one region for the zeroing, the kernel and the sums over
the threads), and its reductions run on the calling thread after the
region. Reasons: each member is self-contained (no orphaned barriers or
master sections, no "must be called by all threads of the enclosing
region" contract), and the driver of step 4.6 reads like the algorithm.
Cost: one region start per parallel part, i.e. a few per pair of columns
(not measured separately yet; the benchmark of step 4.7 shows it). At the
target size (n = 575000: 287500 pairs, so about a million region starts
of a few microseconds each) that is seconds in a stage of hours; at
n = 10000 on Kon's workstation (5000 pairs) some tens of milliseconds of
the 20.7 s reduction. The arithmetic does not change: the thread
partition of every kernel is the reference's (D20), and the number of
threads of a region is that of the reference's region
(`omp_get_max_threads()`).

The lockstep test follows the same structure: its driver runs on the main
thread, and the reference's parts that `eigen_prd_body` calls from all
threads run on all threads of a region of their own (step 4.4).

Agreed by Kon (step 7.0): reasonable for now; one region for the whole
reduction is noted as a candidate for phase 8.

### D25. The D&C keeps the reference's block-cyclic layout and its library calls. **Agreed** (Phase 5 plan)

During the D&C the eigenvectors of T live in a 2D block-cyclic matrix Q
(block size nb = min(64, n), the reference's `eigen_NB`; ScaLAPACK
descriptor on the solver's process grid), stored in the memory of Z as in
the reference (`LocalLayout::workspaceExtent` sizes Z for it), and are
redistributed to the element-cyclic Z only at the end. The arithmetic of
the D&C is almost entirely in library routines: LAPACK `dsyevd` (leaves),
`dgesvd` (tearing), `dlaed4` (secular equation), `dlamc3`, `dlapst`,
`dlanst`, `dlascl`, `dlapy2`, `drot`, `dnrm2`, `dscal`, `idamax`;
ScaLAPACK `pdgemm`, `pdlaset`, `pdlamch`. The port calls the same
routines with the same arguments (D7) and rewrites what the reference's own
code does: the orchestration, the index bookkeeping and the data movement.
ScaLAPACK's index tools (`numroc`, `indxg2p`, `indxg2l`, `indxl2g`,
`infog1l`, `infog2l`) become a small C++ class without MPI, tested against
ScaLAPACK. Another layout, or replacing `pdgemm`, is phase 8.

### D26. Reductions in the D&C: the reference's trees, with the same bits on every process. **Agreed** (Phase 5 plan; revised in step 5.3)

The reference's D&C calls its hand-written binary trees directly, not
through `reduce` (`ALLREDUCE_MPI` is never defined): so in every build, also
with GCC, unlike the rest of the reference (D16). `ALLREDUCE_binary_sum_C`
(with Kahan compensation) sums the vector z of each rank-one update
(`my_pdlaedz`, all processes) and gathers the new eigenvalues
(`my_pdlaed3`, grid column and grid row); `ALLREDUCE_binary_prod_C`
multiplies the processes' parts of Loewner's z (`my_pdlaed3`, all
processes); `reduce_dbl_C` gathers the leaves' eigenvalues. All of them
end with `MPI_Bcast` from rank 0.

Proposal: `MPI_Allreduce` as everywhere (D16). Bitwise consequences:
- the sums: every entry of z has one or two nonzero contributions (the
  rows of Q involved lie in one or two grid rows), every gathered
  eigenvalue one; adding zeros is exact, and for x + y Kahan's
  compensation does not change fl(x + y) (up to ties), so these should
  stay bit for bit in any order (to be confirmed by the tests);
- the product: one factor per process, so the order of the multiplications
  matters with 3 or more processes, unless MPI's order happens to be the
  tree's (likely for 4 processes, to be checked); where it differs the
  tests compare with a tolerance (as `ReferenceSums` in phase 4).

The D&C also needs every process to hold the same bits of d and z: every
process takes the deflation decisions (`my_pdlaed2`) on its own copy, and
diverging copies would mean wrong results or a deadlock. The reference's
trees guarantee it (broadcast from rank 0); `MPI_Allreduce` does not by the
standard (in practice the common algorithms do, and Intel MPI's
`I_MPI_CBWR=2`, which `ProcessGrid` sets, is about run-to-run
reproducibility). Options: (a) `MPI_Allreduce` and a test that compares
the replicated vectors across processes; (b) for the replicated
quantities of the D&C `MPI_Reduce` + `MPI_Bcast` (guaranteed, two
collectives on vectors of at most n doubles, a few per rank-one update).
Recommendation: (b), behind one helper of `MPI`, since a divergence would
be silent. Agreed: (b).

*Revised in step 5.3* (Kon: exact match with the reference until phase 8).
The expectation for the sums was wrong. The reference's Kahan compensation
is kept per process and not passed on with the partial sum: it is applied
in that process's next addition, also when that adds a zero received from
a later subtree. When the two nonzero terms of an entry of z meet early in
the tree (on a 2 x 2 grid in order C, ranks 0 and 1 hold the two grid rows
of a grid column), the compensation is not exactly the rounding error of
their sum (Fast2Sum needs the larger term first), and subtracting it later
moves the result by one ulp: in about 3 % of the entries of the second
update's z in Kon's failing runs (step 5.3), never with one grid row. No
`MPI_Allreduce` or `MPI_Reduce` order gives that. So the D&C uses the
reference's trees themselves, translated operation by operation:
`TreeReduction` (src/TreeReduction.hpp; an exception to D16 limited to the
D&C): `TreeReduction::sum` (`ALLREDUCE_binary_sum`, with its Kahan
compensation) for z (step 5.3) and the gathers of the new eigenvalues
(step 5.5); the product (`ALLREDUCE_binary_prod`, no compensation) on
the same tree walk in step 5.5, so the product needs no tolerance either.
Both end with the broadcast from rank 0, which gives the same bits on
every process. The leaves' eigenvalues (`reduce_dbl_C`, one nonzero term
per entry, exact in any order) keep `MPI::allreduceIdentical` (b).
`test_tree_reduction` compares `TreeReduction::sum` with the reference's
`comm_allreduce_binary_sum_dbl` bit for bit. Phase 8 may replace the
trees (the compensation as the reference applies it buys no accuracy
for two terms).

### D27. The D&C's thread partition is the reference's. **Agreed** (Phase 5 plan)

The reference runs parts of the D&C in OpenMP regions. One of them
changes the arithmetic with the number of threads: in `my_pdlaed3` every
thread multiplies the Loewner factors of its eigenvalues (dealt
round-robin, `schedule(static, 1)`), and the threads' partial products
are multiplied in thread order. As for `au` (D20), the port keeps this
partition, so that it is bit for bit equal for the same number of
threads; the other loops (index tables, copies, rotations) are
element-wise and their partition is free. Each part opens its own
regions (D24). (The plan also proposed to switch MKL's dynamic thread
adjustment off around the D&C, as `eigen_dcx` does under
`#if defined(__INTEL_COMPILER) && USE_MKL`; step 5.0 found that code dead:
`USE_MKL` is only a Makefile variable of the reference's build, never a
preprocessor definition, so `mkl_set_dynamic` is never called, and the
port does not call it either.)

### D28. One collective redistributes Q to the element-cyclic Z. **Agreed** (Phase 5 plan)

The reference moves Q from the block-cyclic to the element-cyclic layout
in two hand-scheduled passes (`dc_redist1` along the grid rows,
`dc_redist2` along the grid columns: pairwise send/receive rounds, with
packing factors chosen at run time to fit the work array); `pdgemr2d` is
the unused alternative. Proposal: one `MPI_Alltoallv` over the grid (pack
by destination, unpack), as D19 and D21 replaced hand-written schedules.
It is data movement only, so the result is bit for bit the same whatever
the schedule; time and memory (send and receive buffers of about one
local block each, against the reference's work array of the same order)
are compared in the step.

### D29. The D&C reports the merges' info. **Agreed** (step 5.7)

In the reference the D&C's INFO never reports a failure: `my_pdsxedc`
passes one INFO to `my_pdlaed0`, which may set it from a failing
`dlaed4` (INFO = IINFO (n + 1) + first column of the merge), then to
`my_pdlasrt`, which sets it to 0 (and `dlapst` again), and to the
unscaling `dlascl`, which sets it to 0 once more (step 5.0's finding).
`PentaSolver` checks the D&C's info (`Log::fail`, `MPI_Abort`), a check
that can never fire with the reference.

Proposal: the port keeps the merges' info: `solveBlockCyclic` returns
`mergeSubproblems`' info as the reference computes it (per process; a
nonzero value on any process aborts the job through `PentaSolver`'s
check, `MPI_Abort` needs no agreement). It deviates from the reference
only when `dlaed4` fails to converge, which has not been observed; the
arithmetic is unchanged. The alternative, returning 0 as the reference,
would leave a failed solve undetected. The lockstep test compares the
port's info with the driver's info after the merges, before
`my_pdlasrt` overwrites it. Agreed by Kon (step 5.7: better to carry the
result and fail clearly).


### D30. The flag of the Fortran stages goes; the tests get their own. **Agreed** (Phase 6 plan)

Since step 5.9 the library has no Fortran, and `EIGENEXA_HAVE_FORTRAN_STAGES`
(public `Config.hpp`) only means "built with the reference", used by the
gate of `PentaSolver::solve` (until step 6.1) and by tests. Step 6.1 removes
the gate, so the flag leaves `Config.hpp`; tests that compare with the
reference where it is available get a private compile definition
`EIGENEXA_TEST_WITH_REFERENCE` (set by CMake on the test targets). Moved
forward from phase 7 (Kon).


### D31. The solver leaves the padding of A and Z alone and does not size buffers by the caller's leading dimensions. **Agreed** (step 6.3)

The reference's reduction zeroes A's padding rows (local rows
`localRows .. lda - 1` of every local column): in `eigen_prd_init` (the
strictly lower triangle, up to lda) and in `eigen_prd_au` (the rows below
the diagonal that the unrolled shares read, capped at lda). Nothing reads
those rows: the shares read at most the local rows. With a large lda this
touches every page of A (step 6.3's test: 16 GiB per process), and it
writes memory the caller did not hand over as part of the matrix.

Decision (Kon chose option B of two: A, keep zeroing and let the test
measure it; B, stop): the port zeroes the local rows only (both places,
`PentadiagonalReduction::initialise` and `multiplyMatrix`). The results
are unchanged, bit for bit. `test_pentadiagonal_reduction` compares A's
local part with the reference's and requires the port's padding to be
what it was before the part (its markers), instead of comparing the whole
local array.

Found in the same step, the same principle for the workspace: two
buffers grew with the caller's lda or ldz, as in the reference.
- `DivideAndConquer`'s doubles were max(1 + 6 n + 2 np (nq + max(nq,
  nb)), lddz lddw, ldz ceil(n / cols)), as eigen_dcx's lwork. The third
  term was the reference's redistribution through a copy of Z; the
  port's needs at most lddz lddw (copy path, the second term) or its
  send and receive buffers (alltoallv path, with a fallback vector if
  they do not fit). The third term goes; with ld = layout.ld() it was
  never the largest. (`test_divide_and_conquer` compares the port's size
  with the reference's first two terms.)
- `BackTransformation`'s block of reflectors V has the reference's
  leading dimension nm = optdim(lda), so V grew with lda (the reference
  allocates three such buffers and a fourth for the gather). The port
  takes optdim(layout.ld()) instead: the same as before for lda =
  layout.ld() (the benchmark's and the default), and smaller for a
  padded lda. V's rows below the local rows are never used. Where lda >
  layout.ld() the port's V has another leading dimension than the
  reference's; `test_penta_solver` compares such a case (lda =
  layout.ld() + 32) with `eigen_sx` bit for bit, which holds as long as
  dgemm's bits do not depend on the leading dimension (true in the
  sandbox, OpenBLAS, and on Kon's Linux, MKL, and macOS).

Both extensions agreed by Kon (step 6.3). He also chose to make Z
uniform with A: the D&C's redistribution writes Z's local part only. The
reference (eigen_dcx) also writes some padding of Z: with one process (or
block size 1) it copies min(ldq, ldz) rows of the first ceil(n / cols)
columns and zeroes rows ldq .. ldz - 1 of them, which touches all of Z for
a large ldz; on the alltoallv path it zeroes, in the first ceil(n / cols)
local columns, the rows below n of a column whose global column is n or
more (a padding column). The port does neither; the rest of Z's local
array keeps what Q left there (Q lives in Z's memory, D25) or what it
held before. Nothing after the D&C reads Z's padding (the
back-transformation works on the local rows and columns).
`test_divide_and_conquer` compares Z's local part with the reference's
and requires the rest of the array to be unchanged by the redistribution;
the solve against eigen_dcx compares the local part.


### D32. The integer width of the linked libraries is checked at run time. **Agreed** (step 7.2)

A library built for one integer width (`Lapack::Int`, D5) and linked with
BLAS/LAPACK/ScaLAPACK of the other does not fail cleanly. 32-bit
arguments read as 64-bit ones take garbage in their upper half, and a
32-bit integer returned where 64 bits are read takes garbage in its upper
half (`idamax_`); 64-bit arguments read as 32-bit ones survive by accident
on little-endian machines (their lower half is the value). Found in step
7.2: Kon's installed ILP64 library, linked by the example's Makefile with
LP64 MKL, crashed in `DivideAndConquer::deflate` (the first `idamax_`)
even for n = 100, after a reduction that happened to work.

Decision (Kon): `ProcessGrid`'s constructor checks the width of each
library it is about to use and fails through `Log::fail` with a message
naming the library and the fix: LAPACK (`ilaver_`) and BLACS
(`blacs_pinfo_`) before `blacs_gridinit_`, ScaLAPACK (`descinit_` on the
new grid) after it (class `IntegerWidth`). Each probe passes its integer
outputs as 8-byte slots filled with a marker: a 32-bit library writes the
first 4 bytes, a 64-bit one all 8 (the descriptor of `descinit_`: 36 or 72
bytes); inputs sit in 8-byte slots whose upper half is 0, which a library
of either width reads as the same value. So a probe is safe with either
width. A library that writes nothing (unknown width) passes. BLAS is not
probed separately: MKL's `mkl_intel_lp64`/`_ilp64` and OpenBLAS are BLAS
and LAPACK in one library. Cost: three calls when a solver (its grid) is
created.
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
   Since the optimisation (optimisation.md, P6, roadmap item 8) a stage
   whose arithmetic has changed is tested by its invariants instead: the
   reduction and the back-transformation by `test_reduction_invariants`
   on the lockstep tests' grid set (`eigenexa_add_grid_test`, P7); their
   lockstep tests and the shim routines only these used are gone. The
   D&C's lockstep test stays while its arithmetic is unchanged.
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
8. **Who runs what** (agreed with Kon after step 4.6). The test suite is
   too heavy for the AI's sandbox (2 cores; the 30 lockstep runs of the
   reduction alone take hours there, the larger grids starve) and for
   Kon's Mac (about an hour before step 4.6), while Kon's Linux
   workstation runs all of it in under 10 minutes. Therefore:
   - the AI builds everything before a delivery (no compiler errors or
     warnings reach Kon) and may run a new or changed test once on one
     process when that takes seconds, as a smoke test; it runs no process
     or thread matrix, no emulated compiler setups (Kon has the real icpx)
     and no benchmarks;
   - Kon runs the complete CTest suite on Linux, and on macOS the
     `quicktest` target of `cpp/Makefile.macos` (the default there: CTest
     without the grid-set runs on 4 or more processes, which starve on
     the Mac), and reports back: for each failing test its full
     output (at least the first `FAILED:` lines); when the delivery note
     asks for them, the summary lines of named passing tests (e.g.
     `ctest -V -R <pattern> | grep "<summary prefix>"`), whose numbers the
     step entries record (tolerance counts, largest differences, times);
   - a step's entry in section 5 reports Kon's results; until he has run
     them it says so. Tolerances are derived from the arithmetic first and
     then confirmed with Kon's numbers (which may cost a round trip);
   - performance is measured on Kon's workstation only.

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
| `eigen_loop_end(i, 'X')`, `(i, 'Y')` | number of local rows / columns with global index <= i (1-based) | `LocalLayout::localRowCount(i)`, `localColCount(i)` (0-based: global index < i); `Scaling::upperRows` for the upper triangle |
| `GRID_major` (`'C'`/`'R'`) | rank order in the process grid                    | `GridOrder`               |
| `CSTAB_get_optdim`         | padded leading dimension (avoids cache thrashing) | `CachePadding::leadingDimension` |
| `eigen_sx`                 | the solver (driver of the stages)                 | `PentaSolver::solve`      |
| `nme`                      | offset of the second subdiagonal in `e`           | `lde`                     |
| `e2`                       | subdiagonals as the D&C expects them              | `shifted`                 |
| `nsm` (256)                | largest block size of the back-transformation; leading dimension of S | `BackTransformation::kMaxBlockSize`, `kSLeadingDimension` |
| `iblk` (`trbakwy`)         | half-bandwidth of `T`                             | `halfBandwidth`           |
| `nx` (`trbakwy`)           | number of reflectors applied one by one           | `BackTransformation::singleReflectorCount` |
| `v1`, `ss1` (`trbakwy`, single reflectors) | one reflector; its products with Z | `m_reflector`, `m_products` |
| `trbakwy_datacast`         | gathers a block of reflectors into the grid row   | `BackTransformation::gatherBlock` |
| `datacast_dbl2` (`datacast2`) | copies two vectors from the row to the column distribution | `VectorRedistribution::rowsToColumns` |
| `eigen_vector_zeropad_x`, `_y` | zeroes the padding of a row / column distributed vector | `VectorRedistribution::padRows`, `padColumns` |
| `eigen_translate_g2l(L, 'X')`, `(L, 'Y')` | common local length of a distributed vector of length L: ceil(L / rows), ceil(L / cols) | (computed where needed) |
| `n_common`                 | gcd(rows, cols)                                   | (lcm: `LocalLayout::diagonalPeriod`) |
| `diag_0`, `diag_1`, `eigen_diag_loop_info` | this process's diagonal elements (local column, local row, steps) | `LocalLayout::firstOwnDiagonal`, `diagonalPeriod`, `firstDiagonal` |
| `p0_`, `q0_`, `w_COMM_WORLD`, `z_COMM_WORLD` | tables and communicators of `datacast2` on non-square grids | not needed (D21) |
| `eigen_prd_init`, `_panel_load`, `_panel_store`, `_final` | data movement before, around and after the panels of the reduction | `PentadiagonalReduction::initialise`, `loadPanel`, `storePanel`, `finalise` |
| `eigen_prd_compute_u`      | the pair of Householder reflectors of two columns | `PentadiagonalReduction::computeReflectors` |
| `i`, `L` (`compute_u`)     | 1-based second column of the pair; the reflectors' rows 1 .. L | `column` = i - 1 (0-based), `L` = column - 1 |
| `u_t(1 .. 8)` (`compute_u`) | t11, t12, t22, u(L-1, 1), u(L, 1), u(L-1, 2), u(L, 2), A(L+1, i) | `values[0 .. 7]` (0-based rows L - 2, L - 1, L) |
| `mask(1)`, `mask(2)`, `sgm`, `bet`, `rr`, `c` | second-pivot and first-pivot flags, sigma, beta, sqrt of the pivots, diag(1/beta) | `mask0`, `mask1`, `sigma0/1`, `beta0/1`, `r0/1`, `m_c` |
| `i_base`, `m0` (`eigen_prd`) | columns left of a panel (= 0-based first column), its width | `base`, `width`; `panelBase`, `panelWidth` |
| `mm`, `i_block` (`eigen_prd`) | panel count + 1, panel index + 2 | `panelCount()`, panel q |
| `w`, `d_t`, `nv` (`eigen_prd`) | panel buffer, diagonal by local column, leading dimension of the vector buffers | `m_panel`, `m_diagonal`, `m_ldv` |
| `eigen_prd_au`             | v := A u for a pair of reflectors                 | `PentadiagonalReduction::multiplyMatrix` |
| `eigen_prd_au_body1`, `_body2`, `_body3` (`au`) | the kernel, the sum over the threads, the diagonal | `accumulateProducts`, `sumOverThreads`, (in `multiplyMatrix`) |
| `x_pos`, `y_pos`, `n2` (`au`) | common local length of v (rows), of the column sums, local columns with global index < L | `rowLength`, `columnLength`, `columnCount` |
| `u0_z`, `u1_z`, `v0_z`, `v1_z` | per-thread parts of U u (by row) and U^T u (by column) | `m_threadProducts` |
| `DO_UNROLL`, `LX`, `VLEN` (`au_body1`) | columns per group, rows per block, rows per chunk | `kUnroll` (4), `kRowBlock` (576), `kRowChunk` (96) |
| `eigen_prd_compute_v`      | the vectors of the rank-2 update for a pair       | `PentadiagonalReduction::computeUpdateVectors` |
| `eigen_prd_local_2update`  | rank-2 update of the panel's columns left of the pair | `PentadiagonalReduction::updatePanel` |
| `u0`, `u1`, `v0`, `v1` (`compute_v`, `local_2update`) | the pair's *second* and *first* column (k_1, k_1 - 1), unlike in `compute_u` | `uS`, `uF`, `vS`, `vF` |
| `u_t(1:4, *)`, `g_g`, `LX` (`compute_v`) | the products, the 2 x 2 matrix G, rows per block | `m_updateProducts`, `gFF`, `gFS`, `gSS`, `gUU`, `kProductBlock` (1024) |
| `eigen_common_2update` (`eigen_t1.F`) | the trailing update A := A - U V^T - V U^T after a panel | `PentadiagonalReduction::updateTrailingMatrix` |
| `BLAS_CHUNK_M`, `BLAS_CHUNK_N`, `ii_step` (`common_2update`) | local rows and columns per block, the block counter | `kTrailingRowBlock` (96), `kTrailingColumnBlock` (32), the block's index |
| `eigen_prd`, `eigen_prd_stub`, `eigen_prd_body` | the stage | `PentadiagonalReduction::reduce` |
| `eigen_dcx`, `my_pdsxedc`  | the divide-and-conquer stage; its scaling and sort around `my_pdlaed0` | (phase 5) |
| `my_pdlaed0`, `my_pdlaed1` | tearing, leaves and merges; one rank-one update of a merge | (phase 5) |
| `my_pdlaedz`, `my_pdlaed2`, `my_pdlaed3` | the vector z of an update; deflation; secular equation and eigenvectors | (phase 5) |
| `lapack_eigen2`, `my_pdlasrt`, `dc_redist1`, `dc_redist2` | a leaf (`dsyevd`); the final sort; the redistribution of Q to Z | (phase 5) |
| `HBW`, `eigen_NB` (64)     | half-bandwidth of T (2); block size of Q and leaf size | `DivideAndConquer::kHalfBandwidth`, `kLeafSize` |
| `eigen_dcx`'s `nb`, `np`, `nq`, `lddz`, `lddw`, `descz`, `work`, `iwork` | Q's block size, local rows and columns, leading dimension, storage columns, descriptor; workspace | `DivideAndConquer::m_blockSize`, `m_localRows`, `m_localCols`, `m_ldq`, `m_qColumns`, `m_descQ`, `m_work`, `m_iwork` |
| `NUMROC`, `INDXG2P`, `INDXG2L`, `INDXL2G`, `INFOG1L` (ScaLAPACK tools, 1-based) | one dimension of a block-cyclic distribution | `BlockCyclic::localCount`, `owner`, `localIndex`, `globalIndex`, `localCount` (0-based) |
| `nm` (`trbakwy`)           | leading dimension of a block of reflectors V      | `BackTransformation::blockLeadingDimension` |
| `trbk_buf`                 | receive buffer of the gather                      | `m_gathered`              |
| `eigen_trbakwy_block_body` | applies one block of reflectors                   | `BackTransformation::applyBlock` |
| `v1`, `v2`, `v3` (blocks)  | a block of reflectors V                           | `m_block`                 |
| `ss1`, `ss2`, `ss3` (blocks), `sm` | S and W of a block, reduced together      | `m_blockProducts`         |
| `ns0` (65542)              | offset of W behind S and the 6 timing slots       | `BackTransformation::kWOffset` |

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
  (`include/EigenExa/Log.hpp`, since phase 9's P9b `src/Log.hpp`;
  `src/Log.cpp`) as in D13. (`Lapack::Int` and the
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
  `q0_`, `diag_0/1`, `z_/w_COMM_WORLD`; -> with that communication primitive;
  step 4.1 needs only lcm(rows, cols) and one index per grid row, D21);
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
  layout far beyond 2^31 elements. *Changed by the optimisation*
  (optimisation.md, C9b): `colCapacity()` also covers the D&C's Q with its
  padded leading dimension (`src/QLayout.hpp`), so it exceeds `ny` for
  some n (at most by the padding's 64 rows of Q); `test_reference_layout`
  checks that maximum.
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
  chunk limit are not public (since step 4.2 protected: the test derives
  from `MPI`). CMake defines `MPICH_SKIP_MPICXX` and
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

**Phase 3: back-transformation** *(complete: the back-transformation is C++, bit for bit equal to the reference for block sizes divisible by 16, 4 % faster; section 6, "After phase 3")*

Z := Q Z, where Q is the product of the Householder reflectors that the
reduction left in A. About 16 % of the solve (6.7 s of 42 s at
n = 10000, section 6).

*What the reference actually runs.* `trbakwy4.F` and `trbakwy4_body.F`
contain the original Fortran, but inside `#if 0`; only their interfaces to
C++ are compiled. The active code is the C++ translation in
`src/trbakwy4/trbakwy4.hpp` (about 1300 lines; entry point
`eigen_common_trbakwy_dbl`, which `eigen_sx` and our `FortranStages`
call), with the communication helpers of `src/comm/comm.hpp`. That C++ is
the reference for this phase; the Fortran serves as readable documentation
of the intent.

*The algorithm* (1-based, as in the reference; `iblk` = half-bandwidth 2,
`m` = block size, `backTransformBlockSize`, capped at `nsm` = 256):

1. Normalisation, for the reflectors i = 3 .. nx applied one at a time
   (see 2.): the product a(i-2, i) beta_i (beta: the second half of e from
   the reduction) is formed by the owner of a(i-2, i), summed over all
   processes (`reduce` on `TRD_COMM_WORLD`, the other contributions are
   zero), and beta_i := 1 / product (1 if it is zero). The reflector of
   column i is a(1 .. i-2, i), distributed element-cyclically like A.
2. Single reflectors, i = 3 .. nx with nx = min(((n - 2) mod m) + 2, n):
   broadcast the reflector v along the process row, w := Z^T v (`dot` for a
   remainder of columns, `gemv` on groups of 8 columns), sum w over the
   process column, w := beta_i w, Z := Z + v w^T (`axpy` / `ger` on groups
   of 8). If n < m + 2, this is all there is.
3. Blocks of m reflectors, i = nx + 1, nx + 1 + m, ... ("datacast"
   gathers the block V, m columns, from their owners into every process of
   the row: `MPI_Allgather` if y_nnod divides m, otherwise `bcastw`:
   one broadcast per owner for up to 4 owners, `MPI_Allgatherv`
   beyond). Then S := -V^T V (lower triangle, in 16 x 16 tiles), W := V^T Z
   (64 columns at a time); both summed over the process column in one
   `reduce` (S padded to nsm x nsm, plus 6 timing values); diag(S) := diag(S)
   / 2 (1 where zero); V := V S^-1 (`trsm`, lower); Z := Z + V W (`gemm` in
   128 x 48 tiles). With three buffers V1, V2, V3, the master thread
   gathers the block two ahead (to no effect: the other threads wait at a
   barrier during every gather; found in step 3.3).

OpenMP: one parallel region around the whole stage; the master thread does
all communication, BLAS calls on tiles are dealt round-robin to the threads
(each tile entirely by one thread, so the result does not depend on the
number of threads).

*Dead or ineffective code in the reference* (not ported, D17): the
auto-tuning of communication / computation overlap
(`trbk_decide_overlap_level`, `AT_BCAST_OVERLAP`, `AT_REDUCE_OVERLAP`:
defined only for the Fortran compiler, so compiled out of the C++; it also
passes `int64_t` arrays as `MPI_INT`); the 6 timing values carried along in
every block reduction (only read by that auto-tuning; their slots stay in
the message, as zeros, so that the message length does not change before
step 3.5); `BOOST_BY_CACHE_ALIGNMENT`
offsets (off); the unused `nss` argument; the `TIMER_PRINT` output (our
`Timings` replace it).

*Kept as in the reference, for bit-for-bit equality and speed:* the shapes
of all BLAS calls (tile sizes 16, 64, 128 x 48, groups of 8; except the
reference's oversized last S tile, 3.3), one BLAS call per tile, the
`trsm` split over the threads, `nm` from
`CachePadding::leadingDimension(nma, 9, 64, 96)`, and the padded S in the
reduction. (The triple buffering turned out to have no effect and was not
kept, 3.3.) Changing the message length can change the summation order of
`MPI_Allreduce` on process columns of 3 or more, so any later
simplification there is a separate, measured step (3.5).

*Decisions:* D16 (reductions: `MPI_Allreduce` in place, measured in 3.0), D17 (dead code), D18 (floating-point model: no reassociation; FMA contraction off in builds with the reference, on in release builds; implemented in 3.0) and D19 (one `MPI_Allgather` per block, 3.2) agreed.

*Steps:*

- 3.0 *(done)* Reduction benchmark (`benchmarks/benchmark_reduction`):
  workstation and cluster, section 6; D16 decided on the measurements;
  D18 found and implemented (floating-point model,
  `EIGENEXA_FP_CONTRACT`).
- 3.1 *(done)* `BackTransformation` (`src/BackTransformation.hpp/.cpp`):
  workspace, normalisation (1.) and single reflectors (2.); `apply()`
  fails (`Log::fail`) for n >= m + 2 until the blocks are ported. Test
  (`test_back_transformation`): reflectors from the reference's own
  reduction of test matrices (through `FortranStages::reduction`), Z a test
  matrix; C++ against `eigen_common_trbakwy_dbl` on identical copies, for
  n < m + 2, where step 2 is the whole stage: m = 256 with n = 1 .. 257,
  m = 64 and m = 8 with a few n each, both grid orders, 1, 2, 4 processes,
  1 and 2 threads (CTest runs the 2-thread variant with
  `OMP_WAIT_POLICY=passive`: oversubscribed, spinning threads made it 300
  times slower in the sandbox). Z and the normalised beta are bit for bit
  the reference's in all 44 cases. `PentaSolver` still calls the Fortran
  stage. Differences from the reference that do not change the arithmetic:
  - communication outside OpenMP regions: per reflector the main thread
    broadcasts and reduces, and only the BLAS loops run in parallel
    regions (the reference keeps one region and lets its master thread
    communicate). At most m + 1 reflectors are single, so the extra region
    start-ups cost microseconds; the blocks (3.3) will need the
    reference's structure for the overlap of communication and computation;
  - dropped: the `MPI_Barrier`s on both grid communicators per reflector
    and on `TRD_COMM_WORLD` around the stage (the broadcast and the
    reduction already synchronise); the `TIMER_PRINT` timings (D17);
  - `dscal` by beta replaced by a loop: the same single rounded product;
  - `MPI_Allreduce` in place (D16), no work array `wk`.
  New in `LocalLayout`: `localRowCount` / `localColCount` (the reference's
  `eigen_loop_end`).
- 3.2 *(done)* Gathering a block of reflectors ("datacast"):
  `BackTransformation::gatherBlock`, with one `MPI_Allgather` for every
  block size (D19). Test: every block of n = 3m + 5 test-matrix
  columns gathered by the reference's `trbakwy_datacast_dbl` (called
  directly, after `trbakwy_alloc_buffer`) and by the port, m in {7, 8, 63,
  64, 128, 256} (divisible by y_nnod and not), both grid orders; CTest on
  1, 2, 4 processes and on 5 (a 1 x 5 grid: the reference's
  `MPI_Allgatherv` path), also run here on 3 and 6. The block's rows are
  bit for bit equal in all 36 blocks; the leading dimension of V equals the
  reference's `nm`. Findings and differences:
  - the reference leaves data below the block's rows in V's first column
    when y_nnod divides m (it packs the columns for `MPI_Allgather` into V
    itself); harmless, since the application of the block reads only the
    block's rows (`j_2 .. j_3`), and the port does not write there;
  - not ported: the inactive variant without `USE_BCASTW` (D17), the
    `min(..., nm)` on the number of rows (never smaller: the local rows fit
    into lda <= nm), the timing; the zeroing of the S/W buffer that the
    reference does in the datacast moves to the block application (3.3);
  - the 2-thread and 5-process CTest runs use `OMP_WAIT_POLICY=passive`.
- 3.3 *(done)* Applying blocks (3.): `BackTransformation::applyBlock`
  (S and W, one reduction, diagonal, `trsm`, update); `apply()` now does
  the whole stage. Test: the whole stage against the reference for
  m in {1, 2, 7, 8, 16, 32, 48, 64, 128, 256} and n from 1 to 1000 (116
  stages, with only single reflectors and with blocks), both grid orders,
  on 1, 2, 4, 5, 6 processes with 1 and 2 threads (in the sandbox also 3
  threads, which change the `trsm` split): Z and beta bit for bit equal in
  88 stages; in the other 28 (blocks with m not divisible by 16, where the
  reference reads beyond V, see below) Z within 1e-13 (relative to max |Z|;
  observed up to 1.4e-15) of the reference's with m = 16. Findings and
  differences:
  - **no overlap in the reference**: its master thread gathers the next
    blocks while the other threads wait at a barrier, so the triple
    buffering has no effect; the port gathers each block right before
    applying it, with one V and one S/W buffer (2 (nm m + ns0 +
    m local_nvec) doubles less per process);
  - **off-by-one in the S tiles** (reference): when 16 does not divide m,
    the last tile row and column of S = -V^T V are one larger, so `gemm`
    reads one column beyond V's buffer (and writes S's row and column m,
    which nothing uses). Undefined behaviour: on Linux the column happened
    to be readable, on macOS the reference crashed in the test (Kon). Not
    ported: the port's tiles end at m. Since the rounding of `dgemm` can
    depend on its shape (with OpenBLAS, 1 x 1 instead of the reference's
    2 x 2 tiles for m = 1 changed Z by up to 1.2e-15), those block sizes
    are compared with a tolerance, against the reference run with m = 16.
    For m a multiple of 16 (the default 128) nothing changes;
  - communication outside OpenMP regions, as in 3.1: per block the main
    thread gathers and reduces; one parallel region computes S and W, a
    second one `trsm` and the update (the reference: one region, master
    thread communicating; no difference, since nothing overlapped);
  - tiles dealt to threads by `omp for` instead of the reference's
    round-robin (each tile is one BLAS call, so the assignment does not
    change the result); the `trsm` row split per thread exactly as in the
    reference;
  - the 6 timing slots in the reduced message are zeros (D17); the
    reduction in place (D16).
- 3.4 Integration: `PentaSolver` calls `BackTransformation`;
  `FortranStages::backTransformation` goes (`test_back_transformation`
  calls the reference's `eigen_common_trbakwy_dbl` directly, declared in
  `tests/reference/Reference.hpp`). *(done)* `test_penta_solver` stays
  bit for bit equal to `eigen_sx` (66 solves, back-transformation block
  sizes 128 and 64, also with 2 threads on 1, 2 and 4 processes in the
  sandbox). Benchmark on Kon's workstation, interleaved (section 6, "After
  phase 3"): back-transformation 6.35 s against 6.67 s, total 1 % faster
  than the reference, peak memory 40 MiB less per process.
- 3.5 Optimisations: moved to phase 8 (Kon: the basics first, then the
  optimisations, together). (Done in 3.3 because they were not
  optimisations: one buffer instead of three, since the reference's did not
  overlap; S tiles without the reference's off-by-one, since it reads
  beyond V.)

**Phase 4: pentadiagonal reduction** *(complete: the reduction is C++, bit for bit equal to the reference wherever the reference sums with MPI_Allreduce; section 6, "After phase 4")*

A = Q T Q^T with T pentadiagonal; A is overwritten by the Householder
reflectors of Q (read by the back-transformation, phase 3), T is returned
as d and e. About half of the solve (20.7 s of 41.7 s at n = 10000,
section 6, "After phase 3"). The reference is Fortran: `eigen_prd.F` (driver)
and `eigen_prd_t2.F` (matrix-vector product), `t4x` (reflectors), `t5`,
`t6_3`, `t7`, `t8`, `eigen_t1.F` (trailing update), about 3600 lines, with
the communication helpers of `src/comm/comm.hpp` (called from Fortran
through `comm_C.cpp`, so the reductions take the compiler-dependent path of
D16) and the grid helpers of `eigen_libs0.F`.

*The algorithm* (1-based, as in the reference; MBAND = 2; m = block size
`reductionBlockSize`, default 48, capped at n). The columns are reduced from
the right, two at a time (the reflectors come in pairs, a block Householder
of width 2), in panels of m columns; A is stored in its upper triangle, its
diagonal separately while a panel is worked on.

1. `eigen_prd_init`: d, e := 0; the diagonal of A into d; the strictly
   lower triangle of A (and the columns beyond n) set to 0.
2. For each panel, from the right (i_base = (i_block - 2) m + 2 + mod(n, 2),
   m0 = min(m, n - i_base) columns i_base + 1 .. i_base + m0):
   - `eigen_prd_panel_load`: the panel's local columns into a buffer W; the
     diagonal of A (columns up to i_base + m0 - 1) into d_t and set to 0 in
     A (A is used with zero diagonal, d_t added separately);
   - for each pair of columns (i - 1, i), i = i_base + m0, i_base + m0 - 2, ...:
     - `eigen_prd_compute_u` (master thread): broadcast the pair along the
       grid row (`bcastw`); the 2 x 2 Gram matrix of the pair (only grid
       column 1 computes it, sum over the grid column, broadcast along the
       row), twice (re-orthogonalisation); a modified Cholesky
       factorisation; the two Householder vectors u and their scalars
       (c = 1 / beta); e entries; u back into W; u redistributed from row to
       column distribution (`datacast2`);
     - `eigen_prd_au` (all threads): v := A u for both vectors at once, from
       the upper triangle only (the unrolled symmetric kernel `body1`:
       column dot products for the "lower" half, row updates for the
       "upper" half, per-thread partial vectors), the partial vectors summed
       over the threads (`body2`), the column parts summed over the grid
       column, the diagonal part added (`body3`), the row parts summed over
       the grid row;
     - `eigen_prd_compute_v`: v := v - (U V^T + V U^T) u for the pairs
       already done in this panel (A is updated only per panel), then the
       2 x 2 correction v := v C^T - U S (generalising v - (u^T v / 2 u^T u) u);
       v redistributed to column distribution;
     - `eigen_prd_local_2update` (master thread): the panel's remaining
       columns W := W - u v^T - v u^T (in the reference's unrolled order);
   - `eigen_prd_panel_store`: W back into A, diagonal restored from d_t;
   - `eigen_common_2update`: the trailing matrix A(1 .. i_base, 1 .. i_base)
     := A - U V^T - V U^T (rank 2 m0), `dgemm` in tiles of 96 x 32, dealt
     round-robin to the threads.
3. `eigen_prd_final`: the last entries of e (columns 2 and 3), the
   diagonal exchanged between d and A, d summed over all processes (only
   its owners contribute), a few e entries reduced or broadcast.

Communication per pair: one broadcast of two panel columns along the grid
row, two small reductions (Gram matrices), two redistributions of two
vectors, three reductions of vectors (A u over the grid column and the
grid row, the products in `compute_v`); per panel none beyond that. OpenMP:
one parallel region around the whole stage; `compute_u` and
`local_2update` run on the master thread alone.

*Bit-for-bit equality needs the reference's exact operation order*, which is
written out by hand in the Fortran, so the port reproduces the loops, their
unrolling and their partition over threads:
- the matrix-vector kernel is compiled in one of five variants, chosen by
  the Fortran compiler (`__INTEL_COMPILER`, `__FUJITSU`, `__IBM_REGISTER_VARS`,
  `SX`, and a generic one); gfortran takes the generic one (`DO_UNROLL` 4,
  `K_LOOP` 1, `V_LOOP` 1, `DO_ITR` 1, `VLEN` 96), ifort and ifx the Intel
  one (`DO_UNROLL` 4, `K_LOOP` 0, `V_LOOP` 1, `DO_ITR` 4, `VLEN` 160;
  found in step 4.4, the plan assumed the generic one for ifx): D20;
- the threads' partial vectors in `au` are summed in thread order (pairwise,
  as in `body2`), so the reference's result depends on the number of
  threads; the port uses the same partition, so it is bit for bit equal for
  the same number of threads (tests with 1, 2, 3 threads): D20;
- the reference zeroes parts of A outside the upper triangle (the strictly
  lower triangle at the start, a few rows below the diagonal before each
  panel's first `au`); kept, so that A, compared as a whole, stays equal.

*Dead or ineffective code in the reference* (not ported, as D17): the
other four kernel variants (D20); the `#if 0` global maximum in
`compute_u` and its unused `tol`; the cache-alignment offsets
(`CSTAB_adjust_base`, `n_columns`); the `TIMER_PRINT` output; the
`i_block` argument of `panel_load`, which only enters
k_3 = max(1, 3 (2 - i_block)), always 1 since i_block >= 2 (the same
expression bounds the loop over the pairs in `eigen_prd_body`); the
branch for columns beyond n in `eigen_prd_init`; `eigen_prd_init` and
`eigen_prd_final` also allocate and free the per-thread buffers of `au`
(`u0_z`, ...; with `au`, step 4.4).

*Findings so far*:
- **Odd block sizes give wrong results.** The pairs of a panel are counted
  from its right end, so with an odd m the last pair includes a column left
  of the panel: column 0 of the panel buffer W, which is memory before the
  buffer, not matrix data. Residuals of
  2e-2 .. 2e-1 for `--mf 47`, `7`, `1` (n = 200; orthogonality is fine,
  so only the residual shows it), 2e-15 for even m. Today's `PentaSolver`
  passes such block sizes on: D22.
- For n = 1, `eigen_prd_final` sums e(2), e(3) and e(nme + 3) (1-based)
  over all processes, entries beyond n that `eigen_prd_init` does not
  clear: whatever they hold is multiplied by the number of processes
  (harmless in `eigen_sx`, which does not read them). The port writes only
  the first n entries of each part of e.
- The reductions in `compute_u` and `compute_v` are short (5 to 8 values,
  or (m - k) 4 values), the ones in `au` long (2 n / grid size): the
  compiler-dependent path of D16 matters here (Intel builds: gather with
  Kahan for the short ones). With `MPI_Allreduce` (D16) the port stays bit
  for bit equal on grid rows and columns of up to 2 processes, as in
  phase 3.

*Decisions:* D20 (port the generic kernel variant, with the reference's
thread partition), D21 (one collective over the grid column for the
row-to-column redistribution; `MPI_Allgatherv`, refined in 4.1), D22
(even reduction block sizes) agreed; D24 (a parallel region per part,
communication between them) proposed in 4.4.

*Steps* (each part tested bit for bit against the reference's own routine,
called through a test shim after `eigen_init`: the routines are public
module procedures of `eigen_prd_t*_mod`, and their module files are
available, D14; "lockstep": the test drives the reference through a whole
stage and, before each call, runs the port's part on a copy of the same
inputs and compares the outputs, so that every part is checked on every
state the stage passes through):

- 4.0 *(done)* Even block sizes (D22): the `PentaSolver` constructor
  rejects an odd `reductionBlockSize` (`Log::fail`: "the reduction block
  size must be even"); failure test `penta_solver_odd_block_size` (in
  builds with and without the reference).
- 4.1 *(done)* Row-to-column redistribution of vectors and the diagonal
  bookkeeping (`datacast2`, `eigen_vector_zeropad_x/y`, `diag_0`,
  `n_common`, `eigen_diag_loop_info`; D21):
  - `MPI::allgatherv` (`src/MPI.hpp`): 64-bit counts and displacements;
    classic `MPI_Allgatherv` while the extent fits in an `int`, else
    `MPI_Allgatherv_c` (MPI-4), else one (chunked) broadcast per process.
    The CMake check for the large-count functions now includes
    `MPI_Allgatherv_c`.
  - `VectorRedistribution` (`src/VectorRedistribution.hpp/.cpp`), built per
    grid and maximum length, owns its buffers: `rowsToColumns(length, x0,
    x1, y0, y1)` (the reference's `datacast_dbl2` followed by
    `eigen_vector_zeropad_y`; called from one thread), `padRows`,
    `padColumns` (`eigen_vector_zeropad_x/y`).
  - `LocalLayout`: `diagonalPeriod()` = lcm(rows, cols),
    `firstOwnDiagonal(from)`, and the static `firstDiagonal(rows, cols,
    row, col)` used by both. (The reference's `eigen_diag_loop_info` takes
    a start index, but is only correct for, and only called with, 1;
    `firstOwnDiagonal` works from any start.)
  Test `test_vector_redistribution` (in builds with and without the
  reference; CTest on 1, 2, 4 and 6 processes, both grid orders):
  `firstDiagonal` against a search for all grids up to 12 x 12; the own
  diagonal elements for n = 1 .. 300; `rowsToColumns` for lengths 1 .. 300
  and up to 10007 (values, zero padding, nothing written beyond it, padding
  of the input never read); `padRows`/`padColumns`. With the reference, bit
  for bit against `comm_datacast_dbl2` + `eigen_vector_zeropad_y`,
  `eigen_vector_zeropad_x/y` and `eigen_diag_loop_info` (new shim
  wrappers). Also run in the sandbox on 3, 5, 8, 10 and 12 processes
  (1 x 3, 1 x 5, 2 x 4, 2 x 5, 3 x 4).
- 4.2 *(done)* `PentadiagonalReduction` (`src/PentadiagonalReduction.hpp/.cpp`):
  workspace, panel enumeration, and the data movement around the panels.
  - Workspace: the panel buffer W (`m_panel`, leading dimension `ld()`,
    blockSize columns, blockSize capped at n), the vector buffers u_x, u_y,
    v_x, v_y (leading dimension nv = `CachePadding::leadingDimension(
    ceil(n / rows) + 2, 6, 64, 96)` as in `eigen_prd_stub`) and the diagonal
    buffer d_t. (u_t, v_t come with their users, 4.3 to 4.5.)
  - Panels: `panelCount()` = ceil((n - base_0) / blockSize), panel q
    starting at global column base_0 + q blockSize with base_0 = 2 + n mod 2
    (0-based: the reference's i_base), processed from the last to the
    first; the reference's i_block = q + 2.
  - `initialise` (`eigen_prd_init`), `loadPanel` (`eigen_prd_panel_load`),
    `storePanel` (`eigen_prd_panel_store`), `finalise` (`eigen_prd_final`;
    sums with `MPI_Allreduce` in place, D16, exact here since every value
    has a single owner and the others contribute 0; the broadcast of e(1)
    for even n kept, as the reference). The diagonal elements are found
    with `LocalLayout::firstOwnDiagonal` on every grid (the reference has a
    separate path for square grids).
  Test `test_pentadiagonal_reduction` (builds with the reference; CTest on
  1, 2, 4 processes with 1 and 2 threads, and on 6): the lockstep driver, a
  copy of `eigen_prd_body` in C++ (the same parallel region and barriers;
  the reference's parts called through new shim wrappers), runs the port's
  part before each reference part on copies of the same inputs and compares
  the outputs bit for bit: A (whole local array), d, e, W, d_t, u_x, u_y,
  v_x, v_y; also the panel sequence and nv. The driver's own result equals
  that of `eigen_prd` called as a whole. Block sizes 2, 4, 16, 48 for
  n = 1 .. 100, 48 and 64 for n = 127, 128, 200, 301, both grid orders. Also
  run in the sandbox on 3, 5, 8, 10, 12 processes and with 3 threads.
- 4.3 *(done)* The pair of reflectors (`compute_u`):
  `PentadiagonalReduction::computeReflectors(base, column, e, lde)` for
  the global columns column - 1 and column of the panel at `base`: the
  pair's panel columns broadcast along the grid row from their owners (two
  `MPI::bcast` over `rowComm`, the reference's `bcastw` with two columns);
  twice the Gram matrix on grid column 0 (local scaling by the local
  maxima, sum over `colComm` with `MPI_Allreduce` in place, D16), broadcast
  along the grid row, modified Cholesky, orthogonalisation; the Householder
  vectors; e and the scalars `m_c` = diag(1 / beta); u back into the panel
  and to the column distribution (`VectorRedistribution`, a member now).
  The arithmetic is the reference's operation by operation;
  `s22 = t22 - s12 t12` is written as two statements, so that release
  builds with FMA contraction keep its exact cancellation (D18, rule 4).
  Lockstep test: before each `compute_u` the port's part on copies of the
  reference's state; afterwards the panel buffer, the four vector buffers,
  the diagonal buffer, e and c compared. New cases with rank-deficient
  pairs (zero, banded, all ones; the masks' other branches). Comparisons
  treat any two NaNs as equal (`Checks::sameValues`): the reference itself
  produces NaNs for the all-ones matrix, and compilers differ in the sign
  of a computed NaN. Where the reference gets NaN from finite inputs, the
  port's outputs must be the reference's with D23 (agreed) applied, and
  finite. The 3 x 4 grid (3 processes per grid column) is also bit for
  bit equal (with GCC; with the reference's icpx reductions within a
  tolerance, see step 4.4, "Complete coverage").

- 4.4 *(done)* v := A u (`au`, the unrolled kernel and the sums over
  threads and the grid): `PentadiagonalReduction::multiplyMatrix(a, lda,
  base, width, column)`, for the pair of global columns column - 1, column
  and L = column - 1, v_k = A(0 .. L - 1, 0 .. L - 1) u_k, k = 0, 1, from
  the strictly upper triangle of A and the diagonal in `m_diagonal`
  (v = U u + U^T u + D u):
  - one parallel region (D24, proposed): before the panel's first pair,
    the rows just below the diagonal that the shares of columns read
    := 0 in A, as the reference; each thread's share of U u (by local row)
    and U^T u (by local column) into its own vectors (`accumulateProducts`,
    the kernel of `eigen_prd_au_body1`, loop for loop, in its Intel or
    generic variant (D20, revised in this step): row blocks (generic: 576;
    Intel: one), columns one by one up to a multiple of the share and then
    shares of 16 (Intel) or 4 (generic) columns in groups of 4, dealt
    round-robin to the threads, chunks of 160 or 96 rows, the split loops
    and the `0 +` that starts each row update); the threads' vectors summed
    in the reference's order (`sumOverThreads`, `eigen_prd_au_body2`);
  - on the calling thread: U^T u summed over the grid column, added, with
    D u, at the process's diagonal elements g < L (`eigen_prd_au_body3`),
    v summed over the grid row; both vectors in one message each time, of
    the reference's lengths (2 y_pos and 2 x_pos; D16).
  Differences that do not change the arithmetic: the row blocks matter
  (the split into single columns and groups depends on the block), the
  chunks do not (a column's dot product runs through them in order),
  but are kept; the threads' sums (`body2`) use all threads (`omp for`),
  where the reference leaves the master thread idle, and the diagonal step
  (`body3`) runs on the calling thread instead of thread 1 (both are
  element-wise, so the partition does not matter); the reductions also run
  on one process (identities), where the reference skips them; not ported
  (as D17): the Fujitsu, IBM and SX kernel variants (D20), the
  cache-alignment offsets of the per-thread vectors, the check `j > nv`
  in `body3` (never true). The per-thread vectors are members, sized for
  `omp_get_max_threads()` and enlarged if a later call has more threads
  (the reference allocates them in `eigen_prd_init`).

  *Finding: the reference's diagonal step touches one element too many on
  some grids.* `body3` loops over (i_3 - diag_0) / (rows / gcd) + 1 own
  diagonal elements, i_3 the local columns with global index <= L
  (1-based). If the first own diagonal element lies beyond L, the quotient
  is negative and Fortran truncates it towards zero: the count is 1 instead
  of 0 whenever rows / gcd(rows, cols) > 1, i.e. rows does not divide
  cols. The step then adds v_t + d_t u of a diagonal element g > L to v_x
  at g's local row, which is not part of the result. Simulating the index
  arithmetic (1 .. 64 processes, n < 120, the block sizes of the test):
  - 2 x 3: g lies within y_pos, where v_t and u are 0: zeros are added;
  - 2 x 5, 3 x 4, 2 x 7, 3 x 5 (and more processes): g can lie beyond y_pos, where
    v_t holds data of earlier calls (and u its padding), added to a local
    row beyond ceil(L / rows), which neither the reduction over the grid
    row nor anything later reads;
  - 4 x 5 (20 processes), and 28, 30, 35, 40, 42, 44, ... processes: also
    to a local row within ceil(L / rows) (a global row > L), which is
    summed over the grid row; `compute_v` zeroes it first thing
    (`eigen_vector_zeropad_x`).
  So the result is never affected. The port adds the diagonal for g < L
  only, and its v has zeros below the result up to ceil(L / rows) (the
  padding convention of `VectorRedistribution`).

  Lockstep test (`test_pentadiagonal_reduction`): before each `au`, the
  port's `multiplyMatrix` on copies of the reference's state; afterwards
  A (whole local array: the zeroing), v in the local rows of the global
  rows < L, and all other buffers compared bit for bit; below the result
  the port must have zeros up to ceil(L / rows) and v_x unchanged beyond,
  and the test counts the pairs where the reference's dead entries there
  differ. The driver was restructured for D24: its loop runs on the main
  thread, the reference's `compute_u`, `au`, `compute_v` and
  `common_2update` on all threads of a region of their own,
  `eigen_prd_init` in a region (it allocates the per-thread vectors for
  the team), the master-thread parts on the main thread; the driver's
  result still equals `eigen_prd` called as a whole. New CTest variant:
  1 process with 3 threads (an odd number of threads sums in another
  order). Passed in the sandbox (GCC 13, gfortran, Open MPI 4.1, OpenBLAS)
  on 1, 2, 4 and 6 processes with 1 thread, on 1 process with 2 and 3
  threads, on 2 processes with 2 and 3 threads, and on 3, 5, 8, 10, 12 and 20
  processes with 1 thread (grids 1 x 3, 1 x 5, 2 x 4, 2 x 5, 3 x 4,
  4 x 5): all 882 stages bit for bit. The reference's dead entries below
  the result differed from the port's in 1354 pairs (summed over the
  processes) on 2 x 5 and 27800 on 4 x 5, as the simulation predicted,
  and in none on the other grids.

  *The Intel variant (review of 4.4).* As first delivered, the port had
  the generic variant only; on Kon's Linux workstation (reference built
  with ifx) the lockstep test failed in every configuration (16322 failed
  checks on one process, all in `multiplyMatrix`: A, from the zeroing, and
  v). The cause: ifx defines `__INTEL_COMPILER`, so that reference runs
  the Intel variant (D20, revised). Reproduced in the sandbox by compiling
  the reference's `eigen_prd_t2.F` with `-D__INTEL_COMPILER=2021`
  (gfortran): the same 16322 failed checks. With both variants ported
  (`EIGENEXA_REDUCTION_KERNEL`), each variant is bit for bit equal to the
  reference compiled the same way, and fails against the other (the
  generic port against the Intel-variant reference: again 16322 failed
  checks). Sandbox runs of the Intel variant against that reference: the
  CTest set (1, 2, 4, 6 processes; 1, 2, 3 threads), 2 processes with 3
  threads and 12 processes (3 x 4) all pass, and so does the generic
  build's whole CTest suite. Timing in the sandbox (n = 2000 and 3000, one
  process, both compiled by GCC): the Intel variant takes 1.03 and 1.02
  times the reference's time. Both are about 1.6 times slower there than
  the generic variant (no row blocks; for gfortran-compiled code, which
  the Intel variant was not tuned for), so the variants' speeds are to be
  compared on Kon's workstation too.

  *The 2 x 3 grid with Intel compilers (review of 4.4, second round).* With
  both variants, only the 6-process CTest run still failed on Linux (38856
  failed checks): v differed at rounding level wherever the reference sums
  it over the grid row of 3 processes by hand, as D16 foresaw (see there).
  Reproduced in the sandbox (38850 failed checks, all in v, all at L < 32;
  the small difference in the count is presumably Intel MPI against Open
  MPI where the reference calls `MPI_Allreduce` for the long ones). The
  test now compares v there with a tolerance (`referenceSumsByHand`) and
  reports how often and the largest relative difference: 2.7e-15 on 2 x 3
  and 2.9e-14 on 3 x 4 in the sandbox.

  *`computeReflectors` (step 4.3) on grids with 3 or more grid rows, Intel
  builds.* On 3 x 4 (12 processes; sandbox, with the reference's icpx
  reduction path) the lockstep test also failed in `computeReflectors`
  (e, c, the panel buffer, u_x, u_y; 289610 failed checks, none in
  `multiplyMatrix`): its Gram matrices (5 to 8 values) are summed over the
  grid column, by hand in the reference when the column has 3 or more
  processes. The CTest grids then had at most 2 grid rows; it was not seen
  in step 4.3, whose 3 x 4 run used GCC. Resolved with the complete test
  coverage (below).

  *A sporadic hang (review of 4.4, third round).* About one run in 50 of
  the lockstep test hung on Linux: a heap overflow in the reference's
  `eigen_prd_stub` (its work buffer `v_t` is too small for small block
  sizes), fixed in the reference; section 6, "Other reference bugs".

  *Complete coverage (Kon, step 4.4 review).* CTest runs the lockstep test
  on 1, 2, 3, 4, 5, 6, 8, 10, 12 and 20 processes (grids 1 x 1, 1 x 2,
  1 x 3, 2 x 2, 1 x 5, 2 x 3, 2 x 4, 2 x 5, 3 x 4, 4 x 5), each with 1, 2
  and 3 threads: 30 runs, `pentadiagonal_reduction.np<p>.threads<t>`
  (passive OpenMP waiting; timeouts 600 s, 1800 s above 12 processors).
  With Open MPI the tests pass `--oversubscribe` to `mpiexec` (CMake
  option `EIGENEXA_TEST_OVERSUBSCRIBE`, ON when CMake finds Open MPI):
  without it, Open MPI refuses to start more processes than cores (10, 12
  and 20 on Kon's Mac); other MPI libraries oversubscribe anyway and would
  reject the flag.
  The grids with 3 or more grid rows (3 x 4, 4 x 5) need the tolerance
  for `computeReflectors` in Intel builds: where the reference sums the
  Gram matrices by hand (`referenceSumsByHand(8, rows)`), the pair's
  reflectors (panel buffer, u_x, u_y) and its entries of e are compared
  within 1e-13 relative to the largest of those entries of e (sigma_0,
  sigma_1, sigma_1 r12, A(L, column): the same on every process, and the
  entries of a Householder vector are at most 2 |sigma|), and c relative
  to itself. (A first try relative to the largest local value of each
  vector failed on processes that hold only one or two entries of a
  short reflector.) The test's helpers `referenceSumsByHand(length,
  processes)` and `compareWithTolerance` serve both parts. In the sandbox
  (reference emulating icpx, Intel kernel variant): 3 x 4 and 4 x 5 pass
  with 1 thread (largest relative differences 2.9e-14 and 4.0e-14), 3 x 4
  with 2 threads and 2 x 3 with 3 threads too; the generic build passes
  the 18 CTest runs on 1 to 6 processes (the sandbox has 2 cores, so the
  larger combinations ran there only as listed).

  Then on Kon's Linux workstation the three 4 x 5 runs failed in v
  ("v_x beyond the tolerance"): v's scale, like the reflectors' first
  one, was the largest |v| of the column on this process, which for the
  short vectors of the tolerance case (L < 32, 4 grid rows: a few local
  rows) can be far below the vector's size; the sandbox had passed by luck
  of rounding. Now the scale is the largest |v| of the column on all
  processes (`MPI_Allreduce` with `MPI_MAX`; the tolerance case is the same
  on every process, so the collective is safe), and a failure reports the
  values and their relative difference. Sandbox: largest relative
  difference 9.8e-16 on 2 x 3 and 7.4e-16 on 4 x 5 (before: 2.7e-15 and
  4.0e-14, inflated by the local scale).

  *Vectorisation.* The kernel's chunk loops are two static members with
  `__restrict` parameters (`accumulateColumn`, `accumulateGroup`): GCC 13
  vectorised the group loop only then (restrict on local pointers is not
  enough for it), as gfortran does with the reference's dummy arrays.
  Neither compiler reassociates the dot products: they are vectorised as
  in-order ("fold-left") sums, which keeps the results bit for bit; for
  GCC to pack two of them into one vector register, as gfortran does, the
  accumulators are local arrays rather than scalars. Before these two
  changes the port's calls took 1.5 and 1.15 times the reference's in the
  sandbox (n = 2000, one process); after them 1.04 at n = 2000, 0.98 at
  n = 3000, equal at n = 600. In a micro-benchmark of the group loop alone,
  GCC's code is now as fast as gfortran's. The Intel compilers may need
  other treatment: to be seen on Kon's workstation.

  Timing: the summary line gives the summed time of the port's and the
  reference's calls (each including the start of its parallel region;
  maximum over the processes). The test's matrices are small and the
  sandbox is oversubscribed, so its numbers say nothing; for a
  measurement, the test takes `--n N --block-size M` (one random matrix,
  grid order 'C'), e.g. on Kon's workstation `OMP_NUM_THREADS=2 mpiexec
  -n 4 test_pentadiagonal_reduction --n 4000 --block-size 48`. Caveat:
  the port's call follows the copy of A for its inputs, so its A may be
  warmer in the cache than the reference's; the stage benchmark of step
  4.7 is the real comparison.

  Measured on Kon's workstation (icpx, ifx, Intel MPI; n = 4000, block
  size 48, 2 x 2 grid, 2 threads; 1999 calls): Intel variant, port 1.517 s
  against the reference's 1.309 s (1.16 times); generic variant, port
  1.641 s against 1.313 s (1.25 times; its comparison fails there, as
  expected, since that reference runs the Intel variant). The array
  accumulators that made GCC's code as fast as gfortran's do not do the
  same for icpx. Accepted (Kon, step 4.4 review): the port stays bit for
  bit, with both variants and `EIGENEXA_REDUCTION_KERNEL`, and a little
  slower than the reference until phase 8, which rewrites this kernel
  without the reference's summation order (phase 8, "Without the
  reference").
- 4.5 *(done)* The corrections of v (`compute_v`) and of the panel
  (`local_2update`):
  - `PentadiagonalReduction::computeUpdateVectors(base, width, column)`
    (`eigen_prd_compute_v`): the vectors V of the rank-2 update
    A := A - U V^T - V U^T. The panel's pairs reach the trailing matrix
    only after the panel (4.6), so v = A_L u from `multiplyMatrix` still
    lacks the updates of the panel's previous pairs (the panel columns
    right of this pair). With u = [u_F u_S], v = [v_F v_S] (the pair's
    first and second column) and rows < L: v's padding := 0; the 2 x 2
    matrix G (g_FF = u_F^T v_F, g_SS = u_S^T v_S, g_FS = (u_F^T v_S +
    u_S^T v_F) / 2) and u_S^T u_F, and for each previous column l the four
    products of u_l, v_l with u_F, u_S, each summed over blocks of 1024
    rows (block sums added in order), then over the grid column (one
    `MPI_Allreduce` in place, of the reference's length: 5 values for the
    panel's first pair, else 4 (previous + 2)); G and v corrected for the
    previous pairs, v := v - (U V^T + V U^T) u, two previous columns at a
    time, one sum of four terms per pair and row (as the reference); with
    C = [c_F, -c_S c_F u_S^T u_F; 0, c_S] (c = 1 / beta from
    `computeReflectors`), S := C G C^T, halved on the diagonal and folded
    into its upper triangle, v := v C^T - U S; v to the column
    distribution (`VectorRedistribution`), padding := 0.
  - `PentadiagonalReduction::updatePanel(base, column)`
    (`eigen_prd_local_2update`): the panel's columns left of the pair
    (global base .. column - 2), rows < L: w := (((w - u_S v_S) - v_S u_S)
    - u_F v_F) - v_F u_F per element, u and v in the row distribution at
    the row and in the column distribution at the column.
  Findings, none of which changes the arithmetic:
  - `compute_v` names the pair's columns the other way round from
    `compute_u`: its "0" (`u0`, `v0`, `w0`) is the pair's second column
    (k_1), "1" the first (k_1 - 1); the port says F and S.
  - Its branch for a single previous column (`l_1 = k_1 + 1 .. l_4 - 1`)
    never runs: k_2 - k_1 = width minus the pair's position is always even,
    since the panel width is even (D22); the port handles the previous
    columns in pairs only, as the reference's other branch.
  - Neither part depends on the number of threads: each dot product is
    summed by one thread (blocks in order, separated by barriers), and the
    corrections are per row or per element. `local_2update` runs on the
    master thread in the reference; the port spreads its columns over the
    threads. Its unrolling by 6 columns and blocks of 64 rows, and
    `compute_v`'s blocks of 32 rows for the corrections, do not change the
    arithmetic and are not ported.
  Lockstep test: before each `compute_v` and `local_2update`, the port's
  part on copies of the reference's state (for `computeUpdateVectors` also
  the reference's c, which in the D23 pairs is not the port's); afterwards
  all buffers compared bit for bit. Where the reference sums the products
  over 3 or more processes by hand (icpx builds, 3 or more grid rows, fewer
  than 32 values: `referenceSumsByHand`), the pair's v_x and v_y within
  1e-13 of the reference's, relative to the largest |v| of the pair on all
  processes (D16).
  Results in the sandbox: the generic build passes the 18 CTest runs on 1
  to 6 processes (1, 2, 3 threads) bit for bit. With the reference
  emulating icpx (Intel kernel variant), 3 x 4 and 4 x 5 with 1 thread
  and 3 x 4 with 2 threads pass; the update vectors of 155472 (3 x 4) and
  259120 (4 x 5) pairs on all processes together were compared with the
  tolerance, largest relative difference 2.7e-14 with 1 thread (1.8e-15
  with 2), i.e. a margin of about 4 to 1e-13; larger than in v := A u (7.4e-16),
  probably because the corrections subtract the products over the
  previous columns from the pair's own (gFF - 2 cFF and so on), which
  amplifies rounding differences in the sums (not analysed further).
- 4.6 *(done)* The trailing update and the whole stage:
  `PentadiagonalReduction::updateTrailingMatrix(a, lda, base, width)`
  (`eigen_common_2update`, src/eigen_t1.F) and the public
  `PentadiagonalReduction::reduce(a, lda, d, e, lde)` (`eigen_prd`).
  - `updateTrailingMatrix`: after a panel, A := A - U V^T - V U^T on the
    columns left of it, with the panel's width reflectors and update
    vectors (u_x, v_x by row, u_y, v_y by column). By blocks as the
    reference's loop type 2 (its type 1 is compiled out): the local columns
    of the global columns < base in groups of 32 (`BLAS_CHUNK_N`), for
    each group the local rows of the global rows <= its last column in
    blocks of 96 (`BLAS_CHUNK_M`), and in each row block the group's
    columns from the first whose global index is >= that of the block's
    first row (the reference's `eigen_loop_start`, `_end` and
    `eigen_translate_l2g` translated to `localRowCount`, `localColCount`,
    `globalRow`, `globalCol`). The blocks cover the upper triangle and the
    diagonal, and some elements below the diagonal (dead values, but
    compared). Each block: two `dgemm` calls with k = width, A_b := A_b -
    U_b V_b^T, then A_b := A_b - V_b U_b^T, as the reference. The blocks
    are collected in the reference's order and dealt round-robin to the
    threads (`schedule(static, 1)`, the reference's `mod(ii_step,
    local_size) == local_rank`); each `dgemm` runs on one thread inside the
    region, as in the reference and the back-transformation (step 3.3).
    The arithmetic is the BLAS's: equal to the reference's only with the
    same BLAS and the same block shapes, hence the reference's blocks.
    Not ported: the Fujitsu chunk sizes (D17), the early return for
    `i_base <= 0` (base >= 2 always) and the unused
    `n = eigen_translate_g2l(i_base, 'Y')`.
  - `reduce`: `initialise`; for each panel from the last to the first,
    `loadPanel`, for each pair of columns from the right
    `computeReflectors`, `multiplyMatrix`, `computeUpdateVectors`,
    `updatePanel`, then `storePanel` and `updateTrailingMatrix`; finally
    `finalise`. Called from one thread outside parallel regions (D24).
    The reference's loop bounds simplify: k_3 = max(1, 3 (2 - i_block)) is
    always 1 (i_block >= 2), so every panel's pairs run down to its first
    two columns; the panels with m0 < 1 that the reference skips are not
    enumerated (`panelCount`, step 4.2).
  Test (`test_pentadiagonal_reduction`):
  - lockstep: after every panel, the port's `updateTrailingMatrix` on
    copies of the reference's state before `common_2update`; afterwards A
    (the whole local array) and all buffers compared bit for bit;
  - the whole stage: in every case, `reduce()` on the initial A, d, e
    against `eigen_prd` called as a whole: A (the whole local array), d,
    entries 0 .. n - 1 of both parts of e (the rest unchanged), bit for
    bit. Exceptions: where the reference sums short vectors by hand
    anywhere in the stage (icpx builds with 3 or more processes in a grid
    row or column, `stageSumsByHand`), the eigenvalues of the port's T
    within 1e-12 of those of the reference's T, relative to the largest
    |eigenvalue| (dense LAPACK `dsyevd` on rank 0, as the other tests'
    serial reference, `Verification::serialEigensystem`); where the
    reference turns finite inputs into NaN (the all-ones matrix; D23 makes
    the port's result differ), the port's d and e only finite. A first
    try compared d, e and A entry by entry within 1e-11 relative to the
    largest magnitude of each: on 3 x 4 (sandbox, reference emulating
    icpx) n = 1000 with block size 2 failed, d differing by 1.1e-11 in 32
    entries. The parts' rounding differences (at most 2.7e-14, step 4.5)
    grow along the 500 pairs of the stage: the entries of T and the
    reflectors can be ill-conditioned functions of A, the eigenvalues
    are not (both T are orthogonally similar to A up to the
    backward error of the reduction, about n eps ||A||_2).
    And in every case T must keep A's invariants under the orthogonal
    similarity: the trace (relative to sqrt(n) ||A||_F) and the squared
    Frobenius norm (relative to itself) within 1e-12. This is the first
    check that does not compare with the reference (for D23 the only one);
  - cases: besides those of the lockstep (whose whole stage is now also
    run through `reduce()`), the whole stage only for block sizes 2, 4,
    16, 48, 64, 128 with n = 101 .. 131 (every n mod 2 and n mod m for the
    smaller block sizes) and n = 255, 256, 257, 300, 383, 384, 385, 500,
    1000 (around the trailing update's blocks: 96 local rows, 32 local
    columns; 4 x 96 global rows on 4 x 5), both grid orders. The plan's
    n = 1 .. 1000 for every block size costs 31 minutes on one process in
    the sandbox (measured below; the stage is O(n^3), summed over n), and
    much more on 20 processes, for every one of the 30 CTest runs.
  Results in the sandbox: the generic build passes the 18 CTest runs on 1
  to 6 processes (1, 2, 3 threads): every lockstep check, and `reduce()`
  bit for bit equal to `eigen_prd` in all 1362 stages per run except the
  two all-ones cases where D23 applies (on the grids where the reference
  gets NaN there); invariants within 3.9e-14. The runs take about twice as
  long as before (2 x 3 with 3 threads: 512 s instead of 285 s, close to
  the CTest timeout of 600 s on this 2-core sandbox). With the reference
  emulating icpx (Intel kernel variant): 1 x 3, 3 x 4 and 4 x 5 with 1
  thread and 2 x 3 with 3 threads pass, all 1362 stages compared by the
  eigenvalues (on 1 x 3 except the two D23 cases), largest relative
  difference 1.5e-14 (on 3 x 4, 4 x 5 and 2 x 3 the reference's hand sums
  keep the all-ones matrix finite, so D23 does not apply there).
  Once, the plan's full set (n = 1 .. 1000, block sizes 2, 4, 16, 48, 64,
  128, both grid orders, the whole stage only): on 1 x 1 all 12000 stages
  bit for bit (31 minutes).
- 4.7 *(done)* Integration:
  `PentaSolver::solve` reduces with `PentadiagonalReduction::reduce` (an
  object per solve, in a scope of its own, so that its workspace is freed
  before the divide-and-conquer, as `eigen_prd_stub` frees its own).
  `FortranStages::reduction` and its wrapper in `FortranStages.f90` are
  gone; the tests that need the reference's `eigen_prd` as a whole
  (`test_pentadiagonal_reduction`, `test_back_transformation`) call it
  through the test shim (`eigenexa_reference_prd` in
  `tests/reference/ReferenceShim.f90`, declared in `Reference.hpp`), as the
  back-transformation's tests did after step 3.4.
  - Where the reference sums by hand (D16): the rule moved from
    `test_pentadiagonal_reduction` to the test support
    (`tests/support/ReferenceSums.hpp`: `byHand(length, processes)`, and
    `byHandInReduction(rows, cols)` for the stage as a whole, step 4.6), so
    that `test_penta_solver` uses the same rule. On those grids (icpx
    builds with 3 or more processes in a grid row or column)
    `test_penta_solver` cannot be bit for bit any more: it compares the
    eigenvalues within 1e-12 relative to the largest |eigenvalue| (as the
    spectra in step 4.6), and the eigenvectors only through the residual
    and the orthogonality (below 1e-12, checked for every solve). With the
    default `EIGENEXA_TEST_NPROCS` (1, 2, 4: at most 2 processes per grid
    dimension) this case does not occur, and every solve stays bit for bit.
  - Kon's run: all tests pass on Linux and macOS; `test_penta_solver` on
    1, 2 and 4 processes: 66 solves each bit for bit equal to `eigen_sx`,
    none by the eigenvalues.
  - Benchmark (Kon's workstation, as "After phase 3" in section 6:
    `benchmark_solver --impl penta|reference --n 10000 --repeat 2`, p = 4,
    `OMP_NUM_THREADS=2`, interleaved penta, reference, penta, reference).
    The plan's target was the reduction within the noise of 20.7 s.
    Expected instead: somewhat slower, since v := A u alone was 1.16 times
    the reference's time in the lockstep test (step 4.4; Kon accepted
    this until phase 8), and it is about half of the reduction's work
    (the other half, the trailing update, is the same `dgemm` calls as the
    reference's). Result (section 6, "After phase 4"): total 0.9 % faster
    than the reference (the back-transformation's gain of phase 3); the
    reduction 20.98-21.04 s, at most 1.6 % above the Fortran stage's
    20.7 s of the phase 3 session, probably about 0.5 %; peak memory
    43-51 MiB less per process.

**Phase 5: divide-and-conquer** *(complete: the D&C is C++, bit for bit equal to the reference's `eigen_dcx`, and the whole solver is C++; section 6, "After phase 5")*

T = Z_T diag(w) Z_T^T for the pentadiagonal T from phase 4; Z_T is then
transformed back by phase 3. About 14.9 s of 42.3 s at n = 10000
(section 6, "After phase 4"). The reference: `dcx.F` (driver `eigen_dcx`),
`my_pdsxedc.F`, `my_pdlaed0.F` .. `my_pdlaed3.F`, `my_pdlaedz.F`,
`my_pdlasrt.F`, `lapack_eigen.F` (leaves), `dc_redist1.F`, `dc_redist2.F`,
about 4000 lines of Fortran, modelled on ScaLAPACK's `pdstedc` and
extended from tridiagonal to banded T (half-bandwidth HBW = 2).

*The algorithm* (1-based, as in the reference; nb = min(64, n)):
1. `eigen_dcx`: workspace; Q := 0, a 2D block-cyclic n x n matrix (block
   nb) in the memory of Z (D25).
2. `my_pdsxedc`: d and e scaled by their largest magnitude (`dlanst('M')`,
   which sees only the first subdiagonal, see the findings); then
   `my_pdlaed0`, `my_pdlasrt`; the eigenvalues scaled back.
3. `my_pdlaed0`:
   - the subproblem tree: ceil(n / nb) leaves of nb rows (the last one
     shorter), halved recursively as in `pdlaed0`;
   - tearing: at every leaf boundary the HBW x HBW coupling block C of T
     (from e) is split by an SVD, C = U S V^T, and the rank-HBW
     corrections U S U^T and V S V^T are subtracted from the corners of
     the two diagonal blocks (d and e updated in place);
   - leaves: the owner of each diagonal block of Q builds the dense band
     block and solves it with `dsyevd` into Q (`lapack_eigen2`); the
     leaves' eigenvalues are gathered on all processes (a sum, only owners
     contribute);
   - merges, bottom-up: for each pair of neighbours the HBW rank-one
     updates (from the columns of [U; V]) one after the other: z (rows of
     Q at the boundary times the update vector, `my_pdlaedz`, summed over
     all processes), rho = |z|^2, z normalised (skipped if rho = 0);
     `my_pdlaed1`: deflation (`my_pdlaed2`), the secular equation and the
     eigenvectors of the rank-one problem (`my_pdlaed3`), Q := Q U
     (`pdgemm`, one or two calls), deflated columns copied.
4. `my_pdlaed2`: z scaled, the eigenvalues sorted (`dlapst`), deflation of
   small z entries and of close eigenvalues by Givens rotations (`drot`;
   the two columns of Q may live in different grid columns, then they are
   exchanged with send/receive along the grid row); the columns of Q
   permuted by type (first half, both, second half, deflated) into Q2;
   index tables for `my_pdlaed3` and the `pdgemm` ranges.
5. `my_pdlaed3`: the K non-deflated eigenvalues distributed over the
   processes, each solved by `dlaed4`; Loewner's z (a product of factors
   over all eigenvalues: per thread, then threads, then processes, D26,
   D27); the new eigenvalues gathered (sums over the grid column and the
   grid row); the eigenvectors of the rank-one problem into U (block
   cyclic), normalised.
6. `my_pdlasrt`: eigenvalues sorted ascending, the columns of Q permuted
   accordingly (sent along the grid row).
7. `eigen_dcx`: Q redistributed to the element-cyclic Z (`dc_redist1`,
   `dc_redist2`, D28), or copied on one process; d broadcast from rank 0.

*Dead or ineffective code* (not ported, as D17): `mx_pdlaed*`,
`mx_pdstedc`, `dc2.F`, `dc2_FS.F`, `bisect*.F` (other solvers),
`dc_redist1_r.F`, `dc_redist2_r.F`, the `pdgemr2d` path (`USE_MY_REDIST`
is fixed to true), the `#if 0` variant of the Loewner loop, the
`TIMER_PRINT` and flop counters (`eigen_dc_mod`), the workspace queries
and `PXERBLA` argument checks of internal routines (their arguments are
the port's own), the per-leaf workspace query and allocation of `dsyevd`
(one allocation instead; same arithmetic).

*Findings so far* (to be confirmed in the steps):
- The scaling norm ignores the second subdiagonal: `dlanst('M', n, d, e)`
  gets the first column of e only. It only scales, so the result is
  correct (barring overflow, which the solver's scaling of A rules out);
  kept for equality, noted for phase 8.
- The reduction of D&C quantities never takes the MPI path (D26), so even
  GCC builds of the reference sum and multiply by hand here; its Kahan
  sum is not reproducible by any plain order (step 5.3), so the port uses
  the same trees (D26, revised).
- The result depends on the number of threads (D27).

*Tests* (as in phase 4): a lockstep driver in the test, a C++ copy of
`eigen_dcx`, `my_pdsxedc`, `my_pdlaed0` and `my_pdlaed1` that calls the
reference's parts through new shim wrappers (`my_pdlaedz`, `my_pdlaed2`,
`my_pdlaed3`, `lapack_eigen2`, `my_pdlasrt`, `dc_redist1/2`); the port's
part runs before each reference part on copies of its inputs, and the
outputs are compared bit for bit (D26, revised: the same trees).
The driver's result must equal `eigen_dcx` as a whole. Inputs: the
pentadiagonal T is generated directly (no reduction needed): random d, e;
and matrices that take the D&C's other paths: tridiagonal (e2 = 0), split
(zero couplings: rho = 0), constant diagonal with tiny off-diagonals
(heavy deflation, rotations between grid columns), identity, repeated
eigenvalues (the testing strategy's "clustered/degenerate eigenvalues",
section 3, item 1); n around multiples of nb (63, 64, 65, 127, ... ) and
up to a few hundred; both grid orders; besides the comparison with the
reference, ||T Z - Z diag(w)|| and ||Z^T Z - I|| directly (D8). Kon runs
the suites (section 3, item 8).

*Steps:*
- 5.0 Harness and baseline: the shim wrappers, the lockstep driver
  (reference parts only) equal to `eigen_dcx`; the time of each part at
  n = 10000 on 2 x 2 with 2 threads (Kon), to know where the 14.9 s go
  (`pdgemm`, `dlaed4`, the redistribution, ...). Decisions D25 to D28
  settled.
  *(done)* The reference's
  parts callable from the tests (`tests/reference/ReferenceShim.f90`,
  declared in `Reference.hpp`): `eigenexa_reference_blacs_context`,
  `_pdlaedz`, `_pdlaed2`, `_pdlaed3`, `_lapack_eigen2`, `_pdlasrt`,
  `_dc_redist1`, `_dc_redist2`, and the reference's `comm_reduce_dbl`
  declared for direct use. The test `test_divide_and_conquer` (CTest:
  `divide_and_conquer.np<p>.threads<t>`, the same 30 runs as the
  reduction; the registration is now one CMake function,
  `eigenexa_add_lockstep_test`, for both): a C++ copy of `eigen_dcx`,
  `my_pdsxedc`, `my_pdlaed0` and `my_pdlaed1` (their own arithmetic
  repeated with the same library calls: `dlanst`, `dlascl`, the 2 x 2
  `dgesvd` and `dgemm` of the tearing, `dnrm2`, `dscal`, `pdlaset`,
  `pdgemm`, `dcopy`; the parts through the shim, `my_pdlaedz` and
  `my_pdlaed3` on all threads of a region of their own, `my_pdlaed3`'s
  info combined by maximum as the reference's `REDUCTION(MAX: INFO)`),
  whose eigenvalues, Z (the whole local array) and info must equal
  `eigen_dcx`'s bit for bit. Cases: six kinds of T generated directly
  (random, tridiagonal, split at the leaf boundaries, deflating,
  clustered, identity) and T from the reference's reduction of the test
  matrix with seed 1 ("reduced", added after the first baseline, below),
  n = 1 .. 10, 20, 63, 64, 65, 100, 127 .. 129, 191 .. 193, 256, 257,
  300, both grid orders. With `--n N [--kind K]` one case (reduced by
  default) with the time of every part of the driver and of `eigen_dcx`
  as a whole (the baseline). The routines the
  driver calls and the port will call (`infog1l`, `infog2l`, `pdlaset`,
  `dlanst`, `dlascl`, `dgesvd`, `dnrm2`, `dscal`, `dcopy`) are declared in
  `Lapack.hpp`. Smoke test (section 3, item 8): 1 process with 1 and 2
  threads, 288 stages equal (only the copy path of the redistribution;
  more processes are Kon's run). `cpp/Makefile.macos`: `quicktest`
  excludes the lockstep runs on 4 or more processes of both tests.
  Findings:
  - `mkl_set_dynamic` in `eigen_dcx` is dead code (D27).
  - For n = 2 the reference calls `dlascl` on the second subdiagonal with
    m = 0 and lda = 0, which LAPACK rejects ("parameter number 9 had an
    illegal value", printed, no other effect). The driver repeats it; the
    port will skip empty subdiagonals.
  - `my_pdsxedc` passes the same `INFO` to `my_pdlaed0` and then to
    `my_pdlasrt`, which resets it: a failure of `dlaed4` in a merge never
    reaches `eigen_dcx`'s caller (so `PentaSolver`'s check of the D&C's
    info cannot fire). Settled in step 5.7: D29.
  - Kon's run: all tests pass on macOS and Linux, except one segfault on
    rank 0 in `pentadiagonal_reduction.np20.threads1` (Linux), which did
    not reproduce in about 50 runs (the test and the code it runs are
    unchanged since step 4.7, where it passed). Left alone until it
    shows up again; probably another hidden problem of the reference
    (compare the heap overflow found in step 4.4).
  - Baseline (Kon, n = 10000, 2 x 2, 2 threads), first with a random T
    generated directly: driver total 1.31 s (deflation 0.23, `pdlaset`
    0.17, `pdgemm` 0.12, copies of deflated columns 0.21, sort 0.15,
    redistribution 0.16 s), far below the 14.9 s of the D&C in the
    solver. A random banded T has localised eigenvectors, so the
    rank-one updates deflate most of their columns and the `pdgemm`
    work nearly vanishes; the solver's T, reduced from a dense random
    matrix, deflates far less (n = 1000 on one process in the sandbox:
    `pdgemm` 0.110 s against 0.024 s, `dlaed4` 0.183 s against
    0.045 s). Hence the "reduced" kind, now the default of `--n`; the
    baseline is repeated with it:
    `mpiexec -n 4 -env OMP_NUM_THREADS 2 test_divide_and_conquer --n 10000`
    (the run also reduces A once with the reference, about 21 s).
  - Kon's run with the "reduced" kind: all tests pass, no crash. Baseline,
    the reduced T of the test matrix (seed 1), n = 10000, 2 x 2, 2
    threads (maximum over the processes):

    | part | time [s] | share |
    |------|----------|-------|
    | `pdgemm` (Q := Q2 U of the merges) | 13.100 | 88 % |
    | secular equation (`my_pdlaed3`, `dlaed4`) | 0.827 | 5.6 % |
    | deflation (`my_pdlaed2`) | 0.237 | 1.6 % |
    | `pdlaset` (U := I) | 0.172 | 1.2 % |
    | redistribution (`dc_redist1`, `dc_redist2`) | 0.156 | 1.0 % |
    | sort (`my_pdlasrt`) | 0.153 | 1.0 % |
    | copies of deflated columns | 0.028 | 0.2 % |
    | leaves (`dsyevd`), their sum, z, tearing, scaling, broadcast | 0.033 | 0.2 % |
    | driver total | 14.897 | |
    | `eigen_dcx` as a whole | 14.783 | |

    The driver takes the reference's time within 1 % (the D&C in the
    solver: 14.9 s, "After phase 4"), so the breakdown stands for the
    reference. The D&C is the merges' `pdgemm` calls: ScaLAPACK's, which
    the port keeps (D25), so the port's D&C should take the reference's
    time whatever its own code does; the code the port rewrites
    (orchestration, deflation, the secular equation's distribution, sort,
    redistribution) is about 1.6 s, the leaves and the tearing are
    negligible. Phase 8 candidates follow from it (below).
- 5.1 Skeleton: `DivideAndConquer` (workspace, Q's descriptor on the
  `ProcessGrid`'s BLACS context), the block-cyclic index class (D25),
  tested against ScaLAPACK's tools for many n, nb, grids.
  *(done)* `BlockCyclic` (src/BlockCyclic.hpp):
  one dimension of a block-cyclic distribution (block size, number of
  processes, source process) with 0-based `owner` (INDXG2P), `localIndex`
  (INDXG2L), `globalIndex` (INDXL2G) and `localCount` (NUMROC; also
  INFOG1L's local index of the first own index >= g, and INFOG2L is
  INFOG1L in both dimensions), in `Index` arithmetic. Test
  `test_block_cyclic` (CTest `block_cyclic`, no MPI): against ScaLAPACK's
  tools for block sizes 1, 2, 3, 7, 64, 1 .. 7 processes and every
  source, all indices up to 3 rounds of blocks, `globalIndex` as the
  inverse of `owner` and `localIndex`; beyond 32 bits against the
  definitions. `DivideAndConquer` (src/DivideAndConquer.hpp): the
  skeleton, constructed for n and the caller's ldz: Q's row and column
  distributions (block size min(64, n), source 0), its local rows and
  columns, leading dimension (`m_ldq`, the reference's lddz; padded since
  optimisation.md C9b, `src/QLayout.hpp`) and storage
  columns (lddw), its ScaLAPACK descriptor on the `ProcessGrid`'s BLACS
  context (D25), and the workspace with the reference's sizes (`m_work`,
  `m_iwork`; the integers as `Index`; the sizes may change with the
  steps, e.g. the redistribution of D28). `test_divide_and_conquer` now
  derives from `DivideAndConquer` and checks, in every case, these values
  against those of the driver's `eigen_dcx` (the descriptor without its
  context: the reference has its own BLACS context on the same grid,
  whose coordinates the test compares with the `ProcessGrid`'s). The
  declarations of INDXG2P, INDXG2L, INDXL2G (used by the test) are in
  `Lapack.hpp`. Smoke test (section 3, item 8): `test_block_cyclic`, and
  `test_divide_and_conquer` on 1 process with 1 and 2 threads. Kon's run:
  all tests pass on macOS and Linux, but for two crashes in the reference's
  `eigen_prd` (`pentadiagonal_reduction.np12.threads1`, `.np20.threads3`),
  whose core dumps led to the overflow of its work buffer `u_t`, fixed in
  the reference (section 6, "Other reference bugs").
- 5.2 Scaling, tearing and leaves (`my_pdsxedc`'s scaling, `my_pdlaed0`
  up to the leaves' eigenvalues).
  *(done)* New members of
  `DivideAndConquer`:
  - `scaleT` (`my_pdsxedc`): the norm of `dlanst('M')` over d and the
    first subdiagonal (NaN taken as 0), d and both subdiagonals scaled by
    `dlascl`. The empty second subdiagonal of n = 2 is skipped (the
    reference's call there is rejected by LAPACK, step 5.0).
  - `m_subproblemEnds` (constructor): the subproblem tree of `my_pdlaed0`,
    the reference's IWORK(1 .. SUBPBS) after its prefix sums.
  - `splitCoupling`, `tear` (`my_pdlaed0`): the 2 x 2 coupling block at
    each leaf boundary, its `dgesvd`, the scaled factors u = U sqrt(S),
    vt = sqrt(S) V^T, and the corrections U U^T, V V^T (`dgemm`, as the
    reference) subtracted from d and e in the reference's order.
    `splitCoupling` serves the merges too (5.6). The reference passes its
    big work array to `dgesvd` (lwork = 7 HBW); the port a local one of
    the same length.
  - `solveLeaves` (`my_pdlaed0`, `lapack_eigen2`): on the owner of each
    diagonal block of Q (`BlockCyclic::owner` of its first row and
    column), the dense band block of the torn T built in place and solved
    by `dsyevd('V', 'U')` with the workspace of a query per leaf, as the
    reference (the workspace size can change `dsyevd`'s blocking, so it is
    queried, not chosen); the leaves' eigenvalues summed over all processes
    with only the owners contributing (exact in any order), by
    `MPI::allreduceIdentical` (D26: `MPI_Reduce` to rank 0, `MPI_Bcast`;
    new in `MPI.hpp`, with `Typeless::reduce` and its large-count and
    chunked paths, tested in `test_mpi_wrappers`). `dsyevd`'s info is not
    checked, as in the reference (the errors of the stage: step 5.7).
  Lockstep test: before each of these parts the port's on copies of the
  driver's inputs, afterwards compared bit for bit: the norm, d and e
  (scaling); the tree; d and e (tearing); d and Q, the whole local array
  of Z (leaves). Smoke test: 1 process, 1 and 2 threads, 336 stages.
  Kon's run: all tests pass on macOS and Linux, and no more crashes of
  the reference after the fix of `u_t`.
- 5.3 The vector z of a rank-one update (`my_pdlaedz`, both stages) and
  its normalisation; the reduction helper of D26.
  *(done)* New members of `DivideAndConquer`:
  - `mergeVectors` (`my_pdlaed0`): a merge's coupling block split by
    `splitCoupling` (5.2) and arranged as the reference's V(2 HBW, HBW):
    the vectors of the merge's two rank-one updates.
  - `formZ` (`my_pdlaedz`): z = Q^T x over the merge's columns, x being v
    at the rows around the merge's boundary b: in the first update the
    rows b - 2, b - 1 (coefficients v[0], v[1]) for the first half's
    columns and b, b + 1 (v[2], v[3]) for the second half's; in the second
    update all four rows for all columns. Each process adds the terms of
    its rows of Q for its columns, in the reference's order (the first
    term assigned, the next ones added; a process without the first row
    of a sum starts from 0 + term, as the reference, which matters for the
    sign of zeros), then the sum over all processes by the reference's
    tree (`TreeReduction::sum`, D26 revised). An entry has at most two
    nonzero terms (from the grid rows of b - 1 and b). The reference's
    loop over its column blocks (with block positions computed from
    NUMROC and INFOG2L) is a loop over the local columns of the range
    with `BlockCyclic`; its OpenMP loop over the blocks is element-wise,
    so the port's loop is serial (O(n / cols) per update).
  - `normaliseZ` (`my_pdlaed0`): rho = `dnrm2`(z), z scaled by `dscal` with
    1 / rho, returns rho^2, or 0 (the update skipped) if rho = 0.
  Lockstep test, in every merge: V; and for each of its updates z (before
  normalising) and rho with the normalised z, bit for bit. Smoke test: 1
  process, 1 and 2 threads, 336 stages (only the local paths: on one
  process every row is local and the sum trivial).
  Kon's run of the first delivery (sum by `MPI::allreduceIdentical`):
  macOS passes; on Linux every run with two or more grid rows fails
  (np4, 6, 8, 10, 12, 20, all thread counts), each in z of second
  updates only, by one ulp in a few percent of the entries: the
  reference's Kahan tree (D26, revised). Fix (Kon's choice: exact match
  until phase 8): `TreeReduction` (src/TreeReduction.hpp), a translation
  of `ALLREDUCE_binary_sum` (the tree walk a private template, to carry
  the product of step 5.5 too), used by `formZ`; the leaves' sum stays
  `MPI::allreduceIdentical`. New test `test_tree_reduction` (np 1 to 8,
  12, 20): `TreeReduction::sum` against the reference's
  `comm_allreduce_binary_sum_dbl`, bit for bit and the same bits on every
  process, for lengths 0, 1, 7, 1000 and inputs where every process, two
  processes or terms of magnitudes 2^-60 to 2^60 (and signed zeros)
  contribute; it also prints how many sums differ from the rank-order sum
  (informative). Smoke test: 1 process (`test_tree_reduction`,
  `test_mpi_wrappers`, `test_divide_and_conquer`).
  Kon's run of the fix: all tests pass on macOS and Linux. On 4
  processes 101 of the 3024 tree sums of `test_tree_reduction` differ
  from the rank-order sum (3.3 %), so the test does exercise the
  compensation, and the port reproduces it bit for bit.
- 5.4 Deflation (`my_pdlaed2`), including the column exchanges between
  grid columns.
  *(done)* New members of `DivideAndConquer`:
  - `deflate` (`my_pdlaed2`), on a merged subproblem (its first row and
    column a multiple of the block size, so its distribution is Q's
    shifted to the owners of its first block, the reference's DROW,
    DCOL: a `BlockCyclic` with that source): z's second half negated if
    rho < 0 (never: rho = |z|^2 here, kept as the reference), z scaled by
    1 / sqrt 2, rho := |2 rho|, the tolerance 8 eps max(|d|, |z|)
    (`idamax`; eps from `dlamch('E')`: `pdlamch` adds only a maximum of
    equal values over the grid); k = 0 if rho |z|_max is below it.
    Otherwise the reference's loop over ascending d (`dlapst`): small z
    entries deflated; of two successive kept columns with close
    eigenvalues the first deflated after a Givens rotation (`dlapy2`,
    `drot` on Q's columns, d rotated with the same expressions, the
    deflated eigenvalue inserted into the ascending tail of the order);
    then the columns grouped by type per grid column into Q2, z := d, the
    deflated eigenvalues moved to their places in d, and the update's
    column ranges. All with the reference's library calls and order of
    operations. The tables (the reference's INDX, INDXC, INDXP, INDCOL,
    COLTYP, CTOT, PSM) live in `m_deflation`, 0-based (indices and
    types), sized in the constructor; the double arrays (dlamda, w, Q2)
    are the caller's, as in the reference (the merge's workspace comes in
    5.6).
  - `rotateColumns`: within one grid column `drot` directly; across two,
    the processes of a grid row swap their parts of the two columns
    (`MPI::isend`/`irecv` on the grid row's communicator, as the
    reference's on `y_COMM_WORLD`) and both rotate, each keeping its own.
  - `groupColumns`, `typeStarts`, `updateRanges`: the counts and
    positions per grid column and type, the placement of the columns in
    Q2 and its copy (an OpenMP loop over the columns, element-wise as the
    reference's), the first position of each type (PTT), the ranges
    (IB1, IB2, NN1, NN2, NN; as the reference, a range's minimum and
    maximum start from its first entry).
  The reference runs the rotation and the update of d in a parallel
  region (`MASTER` and `SINGLE`); both are serial work, so the port's
  are serial.
  Lockstep test, in every update: k, rho, z, d and the whole local array
  of Q (also for k = 0, where z is scaled), and for k > 0 dlamda, w, Q2
  (the subproblem's local rows), the seven index tables and the ranges,
  bit for bit. A deliberate change of the tolerance makes the comparisons
  fail (checked once, reverted). Smoke test: 1 process, 336 stages (only
  the local rotations: the exchanges need two or more grid columns).
  Kon's run: all tests pass on macOS and Linux (so ifx and icpx contract
  d_p c^2 + d_j s^2 alike).
- 5.5 Secular equation and the rank-one eigenvectors (`my_pdlaed3`), with
  the reference's thread partition (D27).
  *(done)* New members of `DivideAndConquer`:
  - `solveSecular` (`my_pdlaed3`, after `deflate`, k > 0): dlamda :=
    (dlamda + dlamda) - dlamda (the reference's `dlamc3` guard; exact,
    kept); the k roots dealt as the reference: the non-deflated columns
    of each grid column (CTOT) to its grid rows, the subproblem's first
    grid row taking the remainder, numbered from the subproblem's first
    grid column and row (MYKL, KLR, MYKLR, PDC, PDR); Loewner's z
    multiplied over the processes by the reference's product tree
    (`TreeReduction::product`, new; D26) and z := sign(w) sqrt(-z)
    (`std::copysign`: w is never zero here, so Fortran's SIGN of -0 does
    not arise); the new eigenvalues gathered along the grid column and
    then the grid row with the sum tree (one nonzero term per entry) and
    put at d[placed[i]]; the eigenvectors of the rank-one problem into U.
    Returns the reference's INFO: the largest failing root (1-based) of
    this process, 0 if none (the reference's per-thread INFO, reduced by
    MAX in `my_pdlaed1`'s parallel region, is the same).
  - `loewnerFactors`: the process's roots (`dlaed4`) in a parallel region
    with `schedule(static, 1)`, each thread multiplying its factors
    delta_j / (dlamda_j - dlamda_i) (delta_i for j = i) into its own
    vector, then the threads' vectors multiplied in thread order (D27).
  - `rankOneVectors`: for the roots whose column of U is local, `dlaed4`
    again, delta := z / delta, normalised by `dnrm2` (for k <= 2 delta
    itself), into the local rows; a parallel loop over the columns
    (element-wise; `dnrm2` inside a parallel region as in the reference,
    so MKL runs it on one thread in both).
  The reference's index tables of this routine (INDROW, INDXR, and INDXC
  reused) are local vectors here; its BUF is `m_secularWork` (3 n).
  `TreeReduction::product` is a second instance of the tree walk;
  `test_tree_reduction` now compares it with the reference's
  `comm_allreduce_binary_prod_dbl` as well (inputs near 1, a product of
  two contributors with the others 1, magnitudes spread so that the
  product stays finite).
  Lockstep test, in every update with k > 0: the port after the
  reference's `pdlaset` of U, on copies; info, d, dlamda, z and U (the
  subproblem's local rows) bit for bit. Changing the Loewner loop to
  `schedule(static)` makes z and U differ with 2 threads (checked once,
  reverted). Smoke test: 1 process with 2 threads (336 stages);
  `test_tree_reduction` on 1 process.
  Kon's run: all tests pass on macOS and Linux. On 4 processes 728 of the
  3024 tree products of `test_tree_reduction` differ from the rank-order
  product (24 %: the tree multiplies (p0 p1)(p2 p3), rank order
  ((p0 p1) p2) p3), against 101 sums (3.3 %): without the product tree
  the port would have needed a tolerance (D26, revised).
- 5.6 The merge (`my_pdlaed1`: `pdlaset`, `pdgemm`, deflated columns) and
  the merge loop of `my_pdlaed0`: the whole tree.
  *(done)* New members of `DivideAndConquer`:
  - `rankOneUpdate` (`my_pdlaed1`): `deflate`; if k > 0 the descriptors
    of Q2 and U (the subproblem's: its first block's owners as sources,
    leading dimension max(np, 1), the grid's BLACS context), U := I
    (`pdlaset`), `solveSecular`, then Q := Q2 U with the reference's
    `pdgemm` calls (stage 1: the first half's rows from columns IB1 ..
    of Q2, the second half's from IB2 ..; stage 2: all rows; the
    product's columns from min(IB1, IB2)), and the deflated columns
    copied back from Q2 (an OpenMP loop, element-wise as the
    reference's). dlamda, w, Q2 and U in `m_work` as the reference's
    WORK (z is the caller's: the reference copies it into WORK(IZ) only
    because it is destroyed). Returns `solveSecular`'s info.
  - `mergeSubproblems` (`my_pdlaed0`'s merge loop): the tree merged
    bottom-up with the reference's bookkeeping (a copy of
    `m_subproblemEnds` as its IWORK, including its quirks: a level's
    first pair takes the counts of its first two parts, a pair with an
    empty first part is skipped but still moves up), per merge
    `mergeVectors`, per update `formZ`, `normaliseZ` (rho = 0: skipped)
    and `rankOneUpdate`, z in `m_work[0 .. n)`. INFO as the reference:
    a merge's IINFO is dgesvd's (`splitCoupling` and `mergeVectors` now
    return it), overwritten by every update that runs; if nonzero after
    the merge, INFO = IINFO (n + 1) + first column (1-based), so the
    last such merge wins. (`my_pdlasrt` overwrites INFO afterwards:
    step 5.7, D29.)
  Lockstep test: in every update, the port's whole `rankOneUpdate` on
  copies of the update's inputs against the reference's `my_pdlaed1`
  (info, d and the whole local array of Q, on both of its returns); and
  the port's whole `mergeSubproblems` on copies of the leaves' results
  against the driver's merge loop (info, d, Q), bit for bit; the
  per-part checks of 5.3 to 5.5 stay. Leaving one deflated column out of
  the copy-back makes both fail (checked once, reverted). Smoke test: 1
  process with 2 threads, 336 stages.
  Kon's run: all tests pass on macOS and Linux; the whole Linux suite
  takes about 645 s, 10 s more than after step 5.5.
- 5.7 Sort (`my_pdlasrt`) and unscaling: the whole `my_pdsxedc`.
  *(done)* New members of `DivideAndConquer`:
  - `sortEigenpairs` (`my_pdlasrt`): `dlapst('I')`, d sorted (through
    `m_work`, as the reference) and the inverse permutation; then for
    each block of nb columns of Q in turn: its grid column packs the
    block's columns by destination grid column (in source order, one
    contiguous run per destination), copies its own into a new local
    array of Q in `m_work` and sends the others' runs along the grid row
    (`MPI::isend` on the grid row's communicator, the reference's
    `y_COMM_WORLD`, in the order mycol + 1, mycol + 2, ...); the other
    grid columns receive theirs (one `MPI::recv`) and place them; at the
    end Q := the new array (the reference's `dlacpy`). The copies are
    OpenMP loops (element-wise, as the reference's). The reference's
    argument checks (`CHK1MAT`, LWMIN, LIWMIN) are dropped (D17: the
    port's sizes are its own, checked against the reference's in 5.1).
  - `solveBlockCyclic` (`my_pdsxedc`): n = 1: Q(0, 0) := 1 on its owner;
    otherwise `scaleT`, `tear`, `solveLeaves`, `mergeSubproblems`,
    `sortEigenpairs`, and d scaled back by `dlascl` (if scaled). Returns
    the merges' info (D29). Q must be zero on entry (as
    `eigen_dcx` clears it; the caller's in step 5.8).
  Lockstep test: the port's `sortEigenpairs` on copies of the merges'
  results against `my_pdlasrt` (d and the whole local array of Q); the
  port's whole `solveBlockCyclic` on copies of `my_pdsxedc`'s inputs
  against the driver's `my_pdsxedc` (d, e, Q, on both returns), its info
  against the driver's after the merges (D29); bit for bit. Leaving the
  last local column out of the final copy makes both fail (checked once,
  reverted). Smoke test: 1 process with 2 threads, 336 stages (the sort's
  messages need two or more grid columns).
  Kon's run: all tests pass on macOS and Linux; D29 agreed.
- 5.8 Redistribution to the element-cyclic Z and the broadcast of d (D28):
  `DivideAndConquer::solve`, compared with `eigen_dcx` as a whole.
  *(done)* New members:
  - `DivideAndConquer::redistribute` (`eigen_dcx`'s redistribution,
    `dc_redist1` and `dc_redist2`): Q, in Z's memory, to the
    element-cyclic Z. Bit for bit includes Z's padding, so it writes
    exactly the entries the reference writes and leaves the others with
    what Q left there (the test compares the whole local array):
    - block size 1 (n = 1) or one process: the reference's copy path;
      Q's layout is already element-cyclic, so if lddz != ldz the first
      nxv = ceil(n / cols) local columns are re-laid with leading
      dimension ldz through `m_work` (min(lddz, ldz) rows each), and rows
      lddz .. ldz - 1 zeroed if lddz < ldz;
    - otherwise (D28): one `MPI::alltoallv` over the grid. Each process
      packs its entries of Q (rows and columns below n) by destination
      process (i mod rows, j mod cols), each destination's in the order
      of the local columns and rows; each receiver enumerates the same
      order for each source from index lists (its local rows and columns
      in Z that the source's local rows and columns map to) and unpacks.
      The reference also writes the rows below n of its local columns
      j < nxv whose global column is n or more, from Q's zero padding: 0
      here. `dc_redist2` writes only rows below n, so the other padding
      rows keep Q's data, as here. Send and receive buffers in `m_work`
      (lwork >= 2 np nq + ...: the receive buffer, about one local block,
      fits but for small odd cases, where a temporary vector takes it).
      Packing and unpacking are OpenMP loops over the columns.
  - `DivideAndConquer::solve` (`eigen_dcx`, public): Q := 0 in Z's
    memory (lddz lddw entries), `solveBlockCyclic`, `redistribute`, d
    broadcast from rank 0. Returns the merges' info (D29).
  - `MPI::alltoallv` (src/MPI.hpp) with the three paths of the other
    wrappers (D6): a classic `MPI_Alltoallv`, the MPI-4
    `MPI_Alltoallv_c`, or one chunked message to and from each process.
    Each process's buffer extents differ, so the path is agreed by a
    maximum over the processes (one `MPI_Allreduce` of an integer).
    CMake's large-count check now also requires `MPI_Alltoallv_c`.
    Tested in `test_mpi_wrappers` (pairwise counts max(n - |p - q|, 0),
    gaps in both buffers left untouched) in all three modes.
  Lockstep test: the port's `redistribute` on a copy of Q (in Z's memory)
  against the reference's redistribution (the whole local array of Z);
  the port's `solve` as a whole against `eigen_dcx` (eigenvalues, e, the
  whole local array of Z, padding and the marker beyond Q included; info
  against the merges' info, D29); bit for bit. Filling the copy path's
  zeroed rows with 1 makes both fail (checked once, reverted). The timing
  mode (`--n N`) now also reports the port's redistribution and the
  port's whole solve. Smoke tests: `test_divide_and_conquer` (1 process,
  2 threads, 336 stages: only the copy path; the `MPI::alltoallv` path
  needs two or more processes) and `test_mpi_wrappers` (1 process).
  Kon's run: all tests pass on macOS and Linux (the Linux suite a few
  seconds longer than after 5.7). Solver benchmark before the
  integration (Kon; n = 10000, 2 x 2, 2 threads, 3 solves, two
  interleaved rounds; `PentaSolver` still on the Fortran D&C):
  | | best of 3 [s] | reduction | D&C | back-transformation | peak RSS [MiB] |
  |---|---|---|---|---|---|
  | penta, round 1 | 42.386 | 20.993 | 14.936 | 6.446 | 942.4 |
  | reference, round 1 | 42.699 | | | | 998.6 |
  | penta, round 2 | 42.399 | 20.941 | 14.978 | 6.469 | 949.6 |
  | reference, round 2 | 42.762 | | | | 989.7 |
  The first solve of penta's round 2 took 50.55 s with every stage about
  20 % slower: system noise (best-of-3 is the figure to compare). This
  is the baseline of step 5.9's integration.
- 5.9 Integration: `PentaSolver` calls `DivideAndConquer`;
  `FortranStages::divideAndConquer` goes (then no Fortran stage is left;
  whether `FortranStages` with `init`/`free` goes now or in phase 7 is
  decided then). `test_penta_solver` bit for bit equal to `eigen_sx`
  (D26, revised). Benchmark on Kon's workstation, interleaved: D&C
  within the noise of the Fortran stage's 14.9 s.
  *(done)*
  - `PentaSolver::solve` constructs a `DivideAndConquer` per solve (its
    workspace, as `eigen_dcx` allocates its own per call) and calls
    `solve`; info != 0 (a merge's `dlaed4` failed, D29) ends the job
    through `Log::fail`, as before.
  - `FortranStages` goes now (D14, step 5.9 note): the library has no
    Fortran sources and no link to the reference; `PentaSolver`'s
    constructor and destructor no longer call `eigen_init` / `eigen_free`.
    The test shim gets `eigenexa_reference_dcx`; `test_divide_and_conquer`,
    `test_pentadiagonal_reduction` and `test_back_transformation` call the
    shim's `eigenexa_reference_init` / `_free` (as the other tests did
    already); the note on `eigen_free`'s leaks moved to the shim.
  - `test_penta_solver` (unchanged otherwise) now runs the port's D&C:
    bit for bit equal to `eigen_sx` where it was before (all but the hand-
    sum grids, D16, and the scaled magnitudes, D15); new case: an odd
    padding (ld + 5), accuracy only. The message of the unavailable
    `solve()` (builds without the reference) is reworded.
  Smoke tests (1 process, 1 thread): `test_penta_solver`,
  `test_divide_and_conquer`, `test_back_transformation`,
  `test_pentadiagonal_reduction`.
  Kon's run: all tests pass on macOS and Linux. Benchmark (n = 10000,
  2 x 2, 2 threads, best of 3, two interleaved rounds):
  | | best of 3 [s] | reduction | D&C | back-transformation | peak RSS [MiB] |
  |---|---|---|---|---|---|
  | penta, round 1 | 41.834 | 20.671 | 14.718 | 6.432 | 1339.9 |
  | reference, round 1 | 42.159 | | | | 1005.9 |
  | penta, round 2 | 41.906 | 20.712 | 14.742 | 6.438 | 1351.7 |
  | reference, round 2 | 42.432 | | | | 1008.5 |
  Time: the port 0.8 to 1.2 % faster than the reference, its D&C 14.72 to
  14.74 s against the Fortran stage's 14.94 to 14.98 s (step 5.8's
  baseline; the reduction, unchanged, also ran 1.3 % faster than then,
  so part of it is run-to-run variation). Memory: about 390 MiB per
  process more than with the Fortran D&C (942 to 950 MiB), 33 % above the
  reference. Cause: `m_work` (the reference's lwork, about 10^8 doubles
  here, whose largest term 2 np (nq + max(nq, nb)) is used only in part)
  was a `std::vector`, zero-filled, so every page was touched; the
  reference's ALLOCATE maps only the pages it writes (about 6 n + 2 np nq
  doubles in the top merge). Fix: `m_work` uninitialised
  (`std::unique_ptr<double[]>` with `new double[]`, size in
  `m_workSize`); every part writes its share before reading it. Smoke
  tests: `test_divide_and_conquer`, `test_penta_solver` (1 process).
  Kon's rerun: all tests pass; peak memory back below the reference's,
  the port 1.0 % faster in total, its D&C 2 % faster than the Fortran
  stage (section 6, "After phase 5"). Phase 5 complete.

**Phase 6: 64-bit end to end** *(done: 6.0 to 6.4)*

What is left of the roadmap's line after phase 5: the "size guard" was
`FortranStages`' check of every size against 32-bit Fortran integers,
gone with the bridge in step 5.9; what stays is `Lapack::toInt`, the
checked conversion of every value passed to BLAS, LAPACK and ScaLAPACK,
which in LP64 builds must keep failing loudly (D5). The limit of section 1
(4 n^2 / p + 6 n + 2 <= 2^31) was the reference's: its D&C workspace was
indexed with 32-bit integers. The port's is an `Index`-sized buffer never
passed to LAPACK as a length, so even LP64 builds run beyond it, up to
the limit that 6.0 found (Q's local block, which PBLAS addresses with
32-bit offsets in LP64); ILP64 removes the last 32-bit argument (goal 1). `solve()` is still gated off in
ILP64 builds (step 5.9). Kon runs both Linux series (LP64 and ILP64) all
along.

The target run (n = 575000 on 256 ranks) is out of the project's scope
(Kon): it needs the solver in his production pipeline and machine time on
the cluster. The phase is tested with synthetic runs on Kon's workstation
(125 GiB) or the cluster's test queue.

Steps:

- 6.0 64-bit audit (LP64, no change of behaviour): every narrowing in
  `src/` (unchecked `static_cast<Lapack::Int>`, `static_cast<int>`,
  `int` loops) and every product or offset that could exceed 2^31,
  including arithmetic done in `Lapack::Int` itself (which overflows in
  LP64 builds); each either documented as bounded (why) or made
  `Lapack::toInt`; real bugs fixed. Result: a list in this section.
  *(delivered; awaiting Kon's test run)* Result:
  - All offsets into local arrays are `Index` arithmetic (pointers are
    formed in C++ before any BLAS call), all buffer sizes `Index` or
    `std::size_t`, all MPI counts go through the wrappers (D6).
  - `static_cast<Lapack::Int>` (29): in `DivideAndConquer` every value is
    at most n or `m_ldq` (both checked in the constructor) or a constant
    (HBW, dsyevd's workspace for a 64-row leaf); in `BackTransformation`
    tile sizes (constants) or row counts at most the checked `rows`; in
    `PentadiagonalReduction` the 96 x 32 blocks of the trailing update;
    `ProcessGrid`'s BLACS context is an `MPI_Fint`. Arithmetic in
    `Lapack::Int`: only the D&C's `pdgemm` indices (sums at most n).
  - `static_cast<int>` and `int` variables: process, grid, thread, type
    and exponent quantities only (bounded by MPI's own `int`); in `MPI.cpp`
    the classic path is taken only when the count fits (D6).
  - One theoretical overflow: `ProcessGrid::rowsFor`'s `r * r <= nProcs`
    in `int` (for about 2^31 processes); now an `Index` loop variable
    (style as in section 2, Kon's review).
  - One unchecked limit, a finding: BLAS and LAPACK calls get pointers
    into a local array and compute only small offsets from them (blocks,
    tiles, 64-column leaves), but PBLAS (`pdgemm`, `pdlaset` in the D&C)
    gets Q's whole local array (and Q2's, U's) and addresses it as
    a + (i + j lld) in its own integer type: with LP64 libraries Q's local
    array (lddz lddw elements) must stay below 2^31. Now checked in the
    `DivideAndConquer` constructor (`Lapack::toInt` of `qSize()`), so an
    LP64 build fails loudly there (D5) instead of overflowing inside
    ScaLAPACK.
  So LP64 builds are limited by Q's local block (about n^2 / p elements,
  below 2^31 for n^2 / p < 2^31; the reference's limit was the workspace,
  4 n^2 / p), plus each scalar argument; ILP64 builds by memory only.
  Smoke tests: `test_process_grid`, `test_divide_and_conquer` (1
  process). Kon's review: the widening in `rowsFor` rewritten in his style
  (section 2). All three series pass (macOS, Linux LP64 and ILP64).
  *(done)*
- 6.1 `solve()` in every build: the gate in `PentaSolver` goes;
  `test_penta_solver` runs its cases in every build (residual and
  orthogonality), the comparison with `eigen_sx` where the reference is
  available; the NaN and log-timings tests everywhere, the "unavailable"
  test goes; D30 (the flag). The ILP64 build runs the C++ stages for the
  first time.
  *(delivered; awaiting Kon's test run)*
  - `PentaSolver::solve` has no gate any more; `EIGENEXA_HAVE_FORTRAN_STAGES`
    is gone from CMake and the public `Config.hpp` (D30), and so is
    `Config.hpp`'s include from `PentaSolver.cpp` and from the three tests
    that used it only for the flag. The tests that compare with the
    reference where it is available (`test_penta_solver`, `test_scaling`,
    `test_vector_redistribution`) test `EIGENEXA_TEST_WITH_REFERENCE`, a
    compile definition (1 or 0) that `eigenexa_test_support` passes on.
  - `test_penta_solver`: its case list (110 solves) runs in every build
    with the residual and orthogonality checks (`solveCases`); the
    comparison with `eigen_sx` moved into `compareWithReference`, compiled
    with the reference; the summary line counts the solves and the
    comparisons. `penta_solver_log_timings` and `penta_solver_nan` are
    registered in every build; the `--solve-unavailable` mode and its test
    are gone.
  - `PentaSolver.hpp` states the remaining limits (LP64: every size passed
    to the libraries, and the D&C's local block, step 6.0); README's
    description of `EIGENEXA_WITH_REFERENCE` updated.
  Built in the sandbox both with the reference and without it (LP64
  OpenBLAS, `-DEIGENEXA_WITH_REFERENCE=OFF`; the ILP64 build has the same
  shape). Smoke tests (1 process): `test_penta_solver` in both (110
  solves accurate; with the reference 66 of them bit for bit equal to
  `eigen_sx`, as before), and in the build without the reference
  `test_scaling`, `test_vector_redistribution` and the `--nan` mode.
  The solver benchmark is still built with the reference only; making its
  reference part optional comes with 6.2 (`--digest` in ILP64 builds).
  Kon's run: review fine, all three series pass. *(done)*
- 6.2 LP64 against ILP64, bit for bit: `benchmark_solver --digest`
  prints a hash of the eigenvalues and of all local Z arrays (combined in
  rank order); Kon runs the same cases in both builds (e.g. n = 1000 and
  10000 on 2 x 2, a 3 x 4 grid) and compares the lines. LP64 equals the
  reference, so equal digests make ILP64 equal too (instead of D3 item
  6's results saved to files). Expected (not known): MKL's ILP64 and LP64
  libraries give the same bits; if not, the accuracy checks and an
  eigenvalue tolerance, recorded.
  *(done)*
  - `Testing::Digest` (`tests/support/Digest.hpp`, new): FNV-1a with 64
    bits over the bytes of doubles (`ofBytes`, `ofDoubles`), a local
    column-major matrix without its padding (`ofLocalMatrix`), and the
    processes' digests in rank order (`overProcesses`, one
    `MPI_Allgather`). Not cryptographic: it detects any changed bit. Test
    `test_digest`: FNV-1a's published values ("", "a", "foobar"), digests
    in parts, the padding ignored, one flipped bit seen, the combination
    the same on every process and changed by any one.
  - `benchmark_solver` is built in every build (its `--impl reference`
    only with the reference; n below 2^31 only there), and so are its
    `penta_accuracy.*` tests. `--digest` adds `digest_w` (the eigenvalues)
    and `digest_z` (every process's local rows and columns of Z, combined
    in rank order) to the RESULT line, with the three build settings that
    decide the bits: `integers` (D5), `contract` (D18), `kernel` (D20).
  - Finding: a build without the reference differs from one with it not
    only in the integers. `EIGENEXA_FP_CONTRACT=AUTO` contracts without
    the reference (D18) and `EIGENEXA_REDUCTION_KERNEL=AUTO` takes the
    Intel variant without it but the reference's (gfortran: generic) with
    it (D20). In the sandbox (LP64 OpenBLAS, gfortran) a build without the
    reference gave other digests at n = 257; with `-DEIGENEXA_FP_CONTRACT=OFF
    -DEIGENEXA_REDUCTION_KERNEL=GENERIC` the same as the build with it (and
    `--impl penta` and `--impl reference` give equal digests there: the
    port equals `eigen_sx`). On Kon's Linux (ifx) the kernel is Intel in
    both, so an ILP64 build for the comparison needs only
    `-DEIGENEXA_FP_CONTRACT=OFF` (the normal ILP64 build keeps the default).
    README ("Benchmarks") says so.
  Procedure (Kon): in the LP64 build with the reference and in an ILP64
  build configured with `-DEIGENEXA_FP_CONTRACT=OFF`, the same runs, e.g.
  `OMP_NUM_THREADS=1 mpiexec -n 4 benchmark_solver --n 1000 --digest`,
  `OMP_NUM_THREADS=2 mpiexec -n 4 benchmark_solver --n 10000 --digest`,
  `OMP_NUM_THREADS=1 mpiexec -n 12 benchmark_solver --n 1000 --digest`
  (3 x 4), and with `--impl reference` in the LP64 build; then compare
  the `digest_w` / `digest_z` fields. Smoke tests: `test_digest` and
  `benchmark_solver --n 257 --digest` (1 process) in three sandbox builds.
  Kon's runs (all three test series pass; LP64 build with the reference,
  ILP64 build with `-DEIGENEXA_FP_CONTRACT=OFF`, both `kernel=intel`):
  | case | penta LP64 | penta ILP64 | reference LP64 |
  |---|---|---|---|
  | 2 x 2, n = 1000, 1 thread | afd7e5e3d81ac4fb / 933c03fe3724a5cb | the same | the same |
  | 2 x 2, n = 10000, 2 threads | cb57554fab737dcf / 1f25e41468774818 | the same | the same |
  | 3 x 4, n = 1000, 1 thread | c5aa52ff6761ac7f / 1c1e938c37772347 | the same | 3e9676c972757526 / bfde8b292cf56b77 |
  (`digest_w` / `digest_z`.) ILP64 equals LP64 bit for bit in every case
  (MKL's ILP64 and LP64 libraries give the same bits), so ILP64 equals
  the reference wherever LP64 does; the reference differs on 3 x 4, where
  its reduction sums by hand (icpx, D16). The reference's local leading
  dimension on 3 x 4 is 500 (the public `eigen_get_matdims` pads more than
  `eigen_sx` needs), the port's 352: no matter, the digests skip padding.
- 6.3 The huge-`lda` test (D3 item 7): small n (e.g. 1000) with lda =
  ldz such that lda times the local columns exceeds 2^31, the arrays
  allocated uninitialised (only touched pages cost memory); accuracy
  only; both builds, both platforms (the offsets are `Index` arithmetic
  even in LP64); in the normal suite if fast enough, otherwise under
  `EIGENEXA_LARGE_TESTS`. It also catches code that touches whole
  lda-sized arrays.
  *(done)*
  - Findings, all in D31: the reduction zeroed A's padding rows (in
    `initialise` and in `multiplyMatrix`'s first pair); the D&C's
    workspace had a term ldz ceil(n / cols); the back-transformation's V
    had the leading dimension optdim(lda). With the test's ld (1 x 2) the
    first touches 16 GiB per process, the second allocates 11.6 GiB and
    the third zero-fills 14.8 GiB (`std::bad_alloc` in the sandbox).
    Fixed as D31 says.
  - `test_large_leading_dimension` (new; CTest `large_leading_dimension.np1`,
    `.np2` and `.np4`, one thread, in every build): n = 200 (option `--n`),
    ld = max(layout.ld(), ceil(2^31 / (colCapacity - 1))), so that the
    last local column starts at or beyond 2^31 doubles (on 1 x 2: ld =
    14510025, two arrays of 16.1 GiB per process). A and Z are
    `Testing::LargeArray`s: anonymous mmap with `MAP_NORESERVE`, so Linux's
    default overcommit heuristic maps them too and only touched pages
    count. Checks: residual and orthogonality below 1e-12 (on compact
    copies: `Verification` uses PBLAS, whose LP64 offsets would overflow)
    and the peak resident memory below 1 GiB on every process (sandbox:
    24 MiB). Exit code 77, CTest "skipped", where the arrays cannot be
    mapped (e.g. `vm.overcommit_memory = 2`). Small n keeps the touched
    pages few even with transparent huge pages (at most one 2 MiB page per
    local column and array).
  - `Testing::ResidentMemory::peakMiB` (new, `tests/support`): the
    benchmark's peak RSS, moved there so both use one definition.
  - `test_pentadiagonal_reduction`: A's local part bit for bit, its
    padding unchanged (D31). `test_back_transformation`: V's leading
    dimension from the layout. `test_divide_and_conquer`: the workspace
    without the ldz term.
  Smoke runs (sandbox, one process unless said): the reduction, D&C,
  back-transformation and solver tests; the new test on 2 processes in
  the builds with and without the reference.
  Kon: review OK (line breaks corrected), all three test series pass;
  extensions 1 and 2 of D31 agreed. Follow-up (delivered): Z's padding
  too (D31), so the D&C's copy path (one process) no longer zeroes Z's
  padding rows; the new test also runs on one process (sandbox: 1 x 1,
  ld = 7304367, peak 25 MiB). Smoke runs: the D&C and solver tests on
  one process, the new test on 1 and 2 processes.
  Kon: review OK, all three test series pass (follow-up included).
- 6.4 A real run beyond the int32 limit (Kon's workstation), ILP64 build,
  with `--check`: 4 n^2 / p > 2^31, i.e. n^2 > 2^29 p, and the memory of
  a solve (about 4.3 local blocks, plus about 2 for the check) grows with
  n^2, so the smallest grid is the cheapest. Proposed: p = 2 (1 x 2, the
  alltoallv path), n = 33000 (4 n^2 / p = 2.18e9): about 37 GiB for the
  solve plus about 16 GiB for the check; time and peak memory recorded.
  (n = 50000 on 4 ranks would need about 120 GiB with the check; Kon also
  has a workstation with 1.5 TiB, so memory is not the limit.)
  Optionally the same in LP64 with `--digest`: Q's local block (about
  5.4e8 elements) is within LP64's limit (6.0), so LP64 should run it too.
  Beyond that limit (n^2 / p > 2^31, e.g. p = 1, n = 46500: about 74 GiB
  for the solve, about 109 GiB with the check) only ILP64 runs, and LP64
  must stop at the 6.0 check: optional, if the workstation can hold it.
  *(done)*
  - Preparation (library): an LP64 build stopped at the D&C's limit only
    when the D&C started, after the scaling and the reduction (at n =
    46500 on one process about half an hour of work), and at the
    leading dimensions only in the reduction. `PentaSolver::solve` now
    checks all limits of the linked integers before any work: lda and
    ldz, and `DivideAndConquer::checkIntegerLimits` (n, Q's leading
    dimension, Q's local array; the D&C's constructor calls the same
    function, so the check has one definition). The sizes of Q come from
    `DivideAndConquer::qLeadingDimension` and `qColumnCount`, also used by
    the constructor. New failure test `penta_solver_lp64_limit` (LP64
    builds only): n = 46400 on one process, A and Z mapped as
    `LargeArray`s (16 GiB each, untouched); CTest expects the D&C's
    message ("Q's local array (addressed by PBLAS) = 2152960000 does not
    fit ..."), 1.4 s in the sandbox.
  - Audit of the benchmark and the test support for these sizes: the
    local arrays are `std::vector`s of `Index`-computed size,
    `TestMatrix::fillLocal` and `Verification` index in `Index`;
    `Verification` hands the local arrays to PBLAS (LP64: below 2^31
    elements each, which holds wherever the solver's own check passes,
    since A's local block is smaller than Q's).
  - Sizes (doubles per process; `LocalLayout` and the D&C's formulas):
    | run | grid | A, Z each | D&C workspace (allocated, partly used) | Q's local array |
    |---|---|---|---|---|
    | n = 33000, p = 2 | 1 x 2 | 5.46e8 (4.1 GiB) | 2.18e9 (16.2 GiB) | 5.45e8 |
    | n = 46500, p = 1 | 1 x 1 | 2.17e9 (16.2 GiB) | 8.65e9 (64.4 GiB) | 2.17e9 (above LP64's limit) |
    So at n = 33000 on 2 processes only the D&C's workspace has more
    than 2^31 elements; A and Z cross 2^31 elements only on one process
    (n = 46500). Their offsets beyond 2^31 are already covered by step
    6.3's test (huge ld); the one-process run adds the internal buffers
    sized by the local block.
  - Estimates (from 42 s for n = 10000 with 4 processes x 2 threads,
    time ~ n^3, the same 8 cores): n = 33000 on 2 x 4 threads about 25
    minutes for the solve, peak about 4.3 local blocks, i.e. about 18 GiB
    per process; `--check` (two PDGEMMs) about twice the solve on top and
    about 2 more local blocks (wrong for the time: see the finding below). n = 46500 on 1 x 8 threads about 70 minutes
    for the solve, memory as estimated above (about 74 GiB, about 109 GiB
    with `--check`).
  - Finding (Kon's first run): the solve took about 1500 s as estimated,
    but `--check` did not finish in 2.5 hours. `Verification` multiplies
    with PDGEMM on descriptors with block size 1 (the element-cyclic
    layout), and ScaLAPACK is slow with such blocks; at n = 10000 on 2 x 2
    it was about twice the solve. Not worth speeding up: a sampled check
    is enough. `Verification::sampledResidual` and
    `sampledOrthogonalityError` (new): with k random vectors x (standard
    normal, the same on every process), E ||M x||^2 = ||M||_F^2, so
    (sum ||(A Z - Z diag(w)) x||^2 / k)^{1/2} / ||A||_F and
    (sum ||Z^T Z x - x||^2 / k)^{1/2} / n estimate the two measures (the
    squares without bias, relative standard deviation at most (2 / k)^{1/2};
    an error anywhere in Z shows with probability 1). The products are
    local loops (OpenMP) and one `MPI_Allreduce` of n k doubles each:
    O(k n^2 / p). `benchmark_solver --check --check-samples K` uses them;
    the line of the check names how the measures were obtained and its
    time. Sandbox, n = 3000, one process, 2 threads: computed 4.1e-15 /
    1.1e-16 in 5.1 s, estimated (k = 4) 5.2e-15 / 1.2e-16 in 0.2 s.
    Tests: `test_verification` also checks the estimates (k = 64): within
    a factor of 2 of the computed measures for arbitrary A, Z, w, and at
    rounding level for DSYEVD's eigensystem (n = 100: 1.83e-15 / 2.01e-16
    against 1.80e-15 / 1.95e-16); new CTest `penta_accuracy_sampled.n257`
    (every process count; `--check-samples 8`).
  Procedure (Kon), threads so that processes x threads = cores:
  1. ILP64, the build for comparisons (`-DEIGENEXA_FP_CONTRACT=OFF`, step
     6.2): `OMP_NUM_THREADS=4 mpiexec -n 2 benchmark_solver --n 33000
     --check --check-samples 8 --digest`.
  2. LP64 with the reference, the same command: the digests must equal
     those of run 1.
     (`--impl reference` cannot run this case: eigen_dcx's lwork, 2.18e9,
     does not fit its 32-bit integers.)
  3. Optional, ILP64 (either build): `OMP_NUM_THREADS=8 mpiexec -n 1
     benchmark_solver --n 46500 --check --check-samples 8`; about 74 GiB
     (the sampled check needs only vectors). In LP64 the same command now
     fails at once with the D&C's message.
  Recorded: the RESULT lines (time, stage times, peak RSS, residual,
  orthogonality, digests).
  Kon's runs (Linux workstation, ifx/icpx, MKL, Intel MPI; all three test
  series pass with the sampled check; builds `ilp64-no-con` = ILP64 with
  `-DEIGENEXA_FP_CONTRACT=OFF`, `lp64` = LP64 with the reference; both
  `kernel=intel`, `contract=off`):
  | run | build | p x threads | n | solve [s] | reduction / D&C / back-transf. [s] | peak RSS / process | residual | orthogonality | check |
  |---|---|---|---|---|---|---|---|---|---|
  | 1 | ilp64-no-con | 2 x 4 (1 x 2) | 33000 | 1465.2 | 760.5 / 491.2 / 213.4 | 17081 MiB | 1.013e-14 | 8.496e-17 | computed, 15473.6 s |
  | 2 | ilp64-no-con | 2 x 4 (1 x 2) | 33000 | 1463.7 | 759.0 / 490.9 / 213.6 | 17083 MiB | 1.106e-14 | 9.391e-17 | 8 random vectors, 2.7 s |
  | 3 | lp64 | 2 x 4 (1 x 2) | 33000 | 1464.4 | 759.6 / 491.5 / 213.1 | 17080 MiB | 1.106e-14 | 9.391e-17 | 8 random vectors, 2.7 s |
  | 4 | ilp64-no-con | 1 x 8 (1 x 1) | 46500 | 3232.7 | 2025.8 / 633.5 / 573.1 | 66555 MiB | 1.588e-14 | 9.519e-17 | 8 random vectors, 6.1 s |
  - Beyond the int32 limit, both builds solve correctly: residual about
    1e-14 and orthogonality about 1e-16, as at smaller n. In run 4 A, Z
    (2.17e9 elements each) and the D&C's workspace exceed 2^31 elements;
    LP64 cannot run it and now stops before the solve
    (`penta_solver_lp64_limit`).
  - LP64 and ILP64 give the same bits at n = 33000 (runs 1-3:
    `digest_w=538c2933397f9896`, `digest_z=a7b86a90f28754cb`), as in step
    6.2 at smaller n. With the computed check (run 1) the D&C's workspace
    beyond 2^31 elements is verified directly, not only by the equality.
  - The sampled check against the computed one at this size (runs 1 and
    2, the same solution): 1.106e-14 against 1.013e-14 (+9 %), 9.391e-17
    against 8.496e-17 (+11 %), in 2.7 s instead of 4.3 hours (10.6 times
    the solve).
  - Time and memory as estimated: run 1 took 1465 s (estimate about 25
    minutes), run 4 3233 s (estimate about 70 minutes; 1 x 8 threads gives
    103.7 nominal GFLOP/s against 81.8 for 2 x 4). Peak memory 4.1 local
    blocks per process at n = 33000 (local block 4.07 GiB) and 4.0 at n =
    46500 (16.2 GiB), as the estimate of 4.3.
  - For phase 8: the reduction takes 52 % of the solve at n = 33000 on
    2 x 4 and 63 % at n = 46500 on 1 x 8.


**Phase 7: a library to use** *(done: 7.0 to 7.4; the library is installed, linked and used by Kon's example on macOS and GNU/Linux)*
~~Remove the Fortran from the library build~~ (done in step 5.9; the
reference stays for the tests; the build flag `EIGENEXA_HAVE_FORTRAN_STAGES`
went in step 6.1, D30). The phase makes the port usable as a library in
Kon's projects: nothing left of the port's scaffolding, an install with a
documented link line, Kon's example program on the new interface, and
documentation for users. Kon's answers to the plan: his project builds
with plain Makefiles, so a documented link line suffices (no CMake package
config, no pkg-config for now); `benchmark_sorbus` moves to
`cpp/examples/` as `example`; the architecture flags and the FMA settings
go to phase 8; Doxygen comments in the headers suffice (no HTML for now).

- 7.0 Leftovers, no change of behaviour.
  *(done)*
  - `ReferenceLapackAliases.f90` moved from `src/fortran/` to
    `tests/reference/` (it serves only the reference; the README already
    said it was there); `src/` has no Fortran any more (Kon: `git rm` of
    the old file). `cmake/EigenExaReference.cmake` builds it from there.
  - Stale comments: "Needs the Fortran stages" in the lockstep tests of
    the back-transformation, the reduction and the D&C ("Built only with
    the reference"); the D&C test's "checks so far"; the option
    `EIGENEXA_WITH_REFERENCE` ("for the stages not ported yet"); the
    README on the stages' module files (the tests' shim needs them, not
    the library) and on ILP64 ("`solve` works only in LP64 builds").
  - D24 (the reduction's parts open their own parallel regions) is in
    the code since phase 4 and was still **Proposed**: agreed by Kon, with
    one region for the whole reduction as a candidate for phase 8.
  Kon: review OK, all three test series pass; `git rm` of the old file
  done; the documents moved to `cpp/doc/` (Kon).
- 7.1 Install and link line: CMake `install()` of the library and the
  public headers (with the generated `Config.hpp`), and the link line of
  a program built with a plain Makefile against the install, per
  platform (macOS: Open MPI, OpenBLAS, ScaLAPACK, libomp; Linux: Intel
  MPI and MKL, LP64 and ILP64), in the README. CMake knows the libraries
  of `EigenExa::PentaSolver`; the README gives them as compiler flags.
  *(done)*
  - `install()` (top-level `CMakeLists.txt`): `libEigenExaPenta.a` into
    `${CMAKE_INSTALL_LIBDIR}` (GNUInstallDirs: `lib`, `lib64` on some
    Linux distributions) and the public headers (`LocalLayout.hpp`,
    `Log.hpp`, `PentaSolver.hpp`, `Types.hpp`, `Version.hpp` and the
    generated `Config.hpp`) into `include/EigenExa/`; the list of headers
    is `EIGENEXA_PUBLIC_HEADERS`. The configure output shows the install
    prefix.
  - Test `install_tree` (new, `tests/install/CheckInstall.cmake`, run
    with `cmake -P`): `cmake --install` into `build/install-check`; the
    library and every public header are there; every installed header
    compiles on its own (`-fsyntax-only`) with only the installed include
    directory and MPI's on the include path. The headers also compile as
    C++17 (checked once in the sandbox; the README says C++17 or later).
  - README, new section 6 "Install and link": what is installed, the
    rules of a program's link line (the same MPI and compiler family, the
    OpenMP flag when linking, ScaLAPACK and BLAS/LAPACK after
    `-lEigenExaPenta`, the integer interface of the build), and Makefile
    lines for Linux with oneAPI and MKL (LP64; ILP64 by the library names),
    Linux with GCC, Open MPI, OpenBLAS and ScaLAPACK, and macOS with
    Homebrew. Checked in the sandbox: a small program (n = 300, the 1-2-1
    matrix) built against the installed tree with the Ubuntu line, run on
    2 processes, gives the exact extreme eigenvalues 2 - 2 cos(k pi / 301).
    The MKL and macOS lines are checked by Kon with the example's
    Makefile in step 7.2 (no MKL in the sandbox now).
  Kon: review OK, all three test series pass.
- 7.2 The example: `benchmark_sorbus/main.cpp` on `PentaSolver`, as
  `cpp/examples/example.cpp` (Kon: `git mv` / `git rm` of
  `benchmark_sorbus`): MPI, `PentaSolver solver(comm)`,
  `solver.layout(n)`, a symmetric test matrix filled through
  `LocalLayout`'s global indices (instead of `intDiv`), `solve()`, the
  time; with a plain Makefile against the install (7.1's link line), and
  also built by CMake in the tree, so that it compiles with every build.
  *(done)*
  - `examples/example.cpp` (class `Example`, public headers only): `n`
    from the command line (default 10000, as `benchmark_sorbus`),
    `MPI_Init_thread` with `MPI_THREAD_FUNNELED`, `PentaSolver solver(comm)`,
    `solver.layout(n)`, A, Z of `layout.localSize()`, A's local part from
    `globalRow` / `globalCol` (a symmetric matrix: a hash of the pair
    {i, j} in [0, 1), where `benchmark_sorbus` filled `rand()` values
    without symmetry), `solve()` between barriers, then the build
    (`Version::buildInfo()`), the grid, the threads, the time and the
    extreme eigenvalues. A check that needs no second solver: the sum of
    the eigenvalues against the trace and the sum of their squares
    against ||A||_F^2 (relative to n max |w| and n max |w|^2, tolerance
    1e-10; about 1e-17 in the sandbox); exit code 1 if it fails.
  - `examples/Makefile`: the README's link lines as targets (`linux`
    with `INTEGERS=lp64|ilp64`, `ubuntu`, `mac`), `run` (4 processes x 2
    threads, `N=10000`), `EIGENEXA=` the install prefix.
  - `examples/CMakeLists.txt`: the target `example`, built in every
    build (top-level `add_subdirectory(examples)`, outside the tests);
    CTest `example.np1/2/4` (n = 300, the check must say ok).
  - Checked in the sandbox: CTest `example.np*`, and the Makefile's
    `ubuntu` target against an install (`cmake --install`), run on 2
    processes with n = 1000. For Kon: the `linux` (LP64 and ILP64) and
    `mac` targets, which also check the README's link lines of step 7.1;
    `git rm -r benchmark_sorbus`.
  - Kon: targets renamed (`linux-mkl`, `linux-generic`, `macos`, binary
    `example.elf`), the default prefix in the repository (`lib`, installed
    by `make install` of `Makefile.linux` (ILP64) and `Makefile.macos`).
    The example runs on macOS; on Linux it crashed in
    `DivideAndConquer::deflate` even for n = 100: the installed library is
    ILP64, the Makefile linked LP64 MKL (`INTEGERS=lp64`). Hence D32.
  - Follow-up (delivered): `INTEGERS` defaults to `ilp64` (the library
    `Makefile.linux` installs); the example prints its build line before
    the solve; D32: `IntegerWidth` (new, `src/IntegerWidth.{hpp,cpp}`),
    called by `ProcessGrid`; `ilaver_` and `blacs_pinfo_` declared in
    `Lapack.hpp`. Test `test_integer_width` (new; CTest `integer_width.np*`):
    the three probes report `sizeof(Lapack::Int)` in a correctly linked
    build (a wrongly linked one cannot be built on purpose). Sandbox: 4
    bytes for all three with OpenBLAS and ScaLAPACK; the LAPACK probe on
    its own against Ubuntu's 64-bit OpenBLAS (`libopenblas64`) gives 8
    (major version 3 written as 8 bytes) and against the 32-bit one 4 (the
    upper 4 bytes keep the marker). For Kon: the example with
    `INTEGERS=lp64` against the ILP64 install must now stop with D32's
    message.
  Kon: the check stops the mismatched link with its message, the example
  runs with the default; all three test series pass.

- Style step after 7.2 (Kon): two conventions applied to the whole code
  base, recorded in D11: constructor initialiser lists with the colon at
  the end of the signature and one initialiser per line (12 lists), and
  `*` / `&` / `&&` with the name (`double *a`; 712 lines in 59 files).
  Namespaces and `std::` stay as they are (discussed; D11). Done with two
  scripts that change code only (not comments or strings); every moved
  symbol follows a type name (checked over all changes). Check: the
  disassembly of all 92 object files of the builds with and without the
  reference is identical before and after. The code lines of D9 follow.
  *(done; Kon: review OK, all three test series pass)*
- 7.3 User documentation: the README for users first (what the library
  is, requirements, build and install without the reference, usage with
  the example, the interface: `PentaSolver`, `Options`, `LocalLayout` and
  the distribution, what `solve()` destroys and returns, failures through
  `Log::fail`, the same number of threads everywhere, LP64 limits against
  ILP64; performance advice: processes times threads), the developer part
  (reference, bit-for-bit tests, benchmarks) second. Doxygen comments of
  the public headers reviewed (no HTML).
  *(done)*
  - README rewritten, users first. Sections 1-5 for users: requirements
    (C++20 compiler with OpenMP, MPI with at least `MPI_THREAD_FUNNELED`,
    MKL or OpenBLAS with ScaLAPACK, CMake; Python and the reference only
    for the tests), build and install without the reference and without
    the tests (`-DBUILD_TESTING=OFF`) for Linux with oneAPI (ILP64), Linux
    with GCC and OpenBLAS, macOS with Homebrew; usage: a complete program,
    the interface (`PentaSolver`, `layout`, `solve`'s arguments, `Options`,
    `lastTimings`, `Version::buildInfo`), the distribution (the grid shape,
    the element-cyclic layout, the local arrays), rules and failures (the
    collective calls, equal thread counts, the MPI thread level, the order
    against `MPI_Finalize`, the fatal errors and the log line), LP64 against
    ILP64 (the limit n^2 / p < 2^31 roughly; equal bits); linking a
    program (section 6 of 7.1, ILP64 MKL first); performance and memory
    (processes x threads, grid shapes, times of step 6.4, about 4-4.3
    local blocks per process, accuracy, compiler flags). Sections 6-10 for
    developers: the former sections 1-5 (the Fortran reference, build and
    test with it, benchmarks, CMake options with `CMAKE_INSTALL_PREFIX` and
    `BUILD_TESTING` added, tested configurations).
  - The MPI thread level: the solver calls MPI only from the calling
    thread, outside its parallel regions (D24; the D&C's and
    `checkThreads`' `omp single` blocks make no MPI calls), so
    `MPI_THREAD_FUNNELED` from the main thread suffices; the example and
    the benchmark already initialise with it.
  - Public headers: `PentaSolver.hpp`'s file comment for users (the
    requirements, the sizes with LP64 and ILP64, without the port's step
    history); the constructor's comment names the grid shape and its
    failures (options, D32), `solve`'s its failures, A's untouched padding
    (D31) and Z's use as workspace; `LocalLayout.hpp` says which members a
    program needs.
  - References to "README, section 6" (CMake comments, the example's
    `CMakeLists.txt` and `Makefile`) now point to section 4.
  - Checked in the sandbox: the README's program compiled (C++17,
    `-Wall -Wextra`) against an install from a build with
    `-DEIGENEXA_WITH_REFERENCE=OFF -DBUILD_TESTING=OFF` (which builds the
    library and the example only) and run on 2 processes.
  Kon: cosmetic edits of the README (math in backticks, "GNU/Linux",
  Debian 13 in the tested configurations); all three test series pass.
- 7.4 Closing: the tested configurations, "Work in progress" removed, a
  version number, a review of the public headers with Kon.
  *(done)*
  - README: "Work in progress" replaced by the status: version 1.0.0, all
    of `eigen_sx` for all eigenpairs ported, compared bit for bit with the
    reference in builds with it (with its floating-point settings, D18,
    D20) wherever it sums with `MPI_Allreduce` (D16), by the eigenvalues
    elsewhere; optimisations next (phase 8).
  - Version 1.0.0 (CMake `project(... VERSION)`, hence `Config.hpp` and
    `Version::string()`; the examples in `Version.hpp` and the README):
    the interface is complete and in use; phase 8 changes no interface.
    Proposed; 0.x is the alternative if the interface may still change.
  - Tested configurations: a column "What ran" (all tests, the example
    against the install, the runs of step 6.4) per configuration; the
    sandbox's MKL row marked as phases 0 and 1 only (MKL is not installed
    in the sandbox any more).
  - Review of the public headers with Kon: the points are in the
    delivery message of this step.
  Kon: version 1.0.0 kept; all three test series pass. The header review's
  points (`Log.hpp`, `LocalLayout`'s solver-only members, `Config.hpp`'s
  build macros, the references to this document) stay as they are for
  now: phase 9 (final cleanup after phase 8).

**Phase 8: optimisation**: changes that only make the port faster (or
leaner), each measured and agreed with Kon, once the whole solver is C++
and its bit-for-bit equality with the reference is established. They may
change the arithmetic at rounding level, so the comparison with the
reference moves to tolerances where they do. Candidates, collected as
they are found:
- back-transformation (from 3.5): reduce only the m x m triangle of S
  instead of the padded nsm x nsm (65542 values per block, about a tenth
  of the message for n = 10000 on 2 x 2, where W has 640000) and drop the
  6 timing slots; overlap the
  gather of the next block and the reduction with computation (a
  dedicated communication thread), which the reference only pretended to
  do;
- `CachePadding`: its cache parameters look tuned for Fujitsu processors
  (doc of `CachePadding.hpp`); measure on x86;
- release builds: architecture flags (`-march=native`, `-xHost`), which
  bring FMA and wider vectors, as a CMake option, measured, with the FMA
  contraction default reconsidered (D18, points 2 and 3; moved here from
  phase 7, Kon);
- MPI: Intel MPI's `MPI_Allreduce` for vectors above about 1M doubles on
  the workstation (D16; `I_MPI_ADJUST_ALLREDUCE`).
- reduction (D24, Kon in step 7.0): one OpenMP parallel region for the
  whole reduction, as the reference, instead of one per part, if the
  region starts are measurable;
- reduction, `compute_u` (from 4.3, D23; numerics rather than speed, but
  it also breaks the bitwise equality; *done as C12*, optimisation.md
  Q33, with the threshold 0.5 t22 of the second pass): a numerical-rank threshold instead
  of the exact tests, i.e. drop the second reflector when the final s22
  <= c eps t22 (t22 of the first pass, the squared norm of the column
  before orthogonalisation). Backward stable and the textbook test, but
  it changes results for nearly dependent pairs, and the constant c is a
  choice to justify (LAPACK's `dlarfg` keeps the exact test).
- D&C, the merges' `pdgemm` (from step 5.0: 13.1 of 14.9 s at
  n = 10000 on 2 x 2). The update Q := Q2 U of a merge multiplies by a U
  with known structure (identity on the deflated columns, zero blocks
  between the two halves by column type, the reason for the reference's
  `nn1`, `nn2` ranges), which a general `pdgemm` on the 2D block-cyclic
  layout (D25) exploits only partly; options: local `dgemm` on the
  blocks that are not zero, with the communication done once per merge;
  another layout for Q during the D&C; fewer, larger updates (both
  rank-one updates of a merge applied together).
- D&C memory (Kon, after step 5.9): the port's peak is 10-30 MiB above
  that with the Fortran D&C (section 6, "After phase 5"; the alltoallv's
  MPI buffers are a candidate); and the D&C workspace itself (section 1:
  about 4 local blocks allocated, about 2.3 touched), the largest array
  of the solver. Data point (step 6.2's runs, n = 10000, 2 x 2, 2
  threads, one solve each): the port 946.8 MiB, the reference 918.1 MiB,
  so in a single solve the port is about 29 MiB above the reference; with
  three solves per run the reference grows to 996-1008 MiB (its per-call
  allocations), the port to 960-980 MiB (section 6, "After phase 5").

*Without the reference* (Kon, step 4.4 review). Once the whole solver is
C++ and established against the reference, phase 8 drops the comparison
with the reference altogether: what counts is a library that is
mathematically correct and as fast as possible, not bitwise equality with
the Fortran. So:
- the tests check mathematics, with external tools and known answers:
  eigenvalues against NumPy (`numpy.linalg.eigh`) for small n, residual
  and orthogonality for any n (D8), and matrices with a prescribed
  spectrum, Q diag(lambda) Q^T, also with clustered and degenerate
  eigenvalues (section 3, item 1); per stage, invariants instead of the
  reference's intermediate values (e.g. the eigenvalues of T against those
  of A, and Q^T A Q = T through the back-transformation);
- reassociation comes back where it pays (D18: today never, so that the
  port can be bit for bit), with FMA contraction and architecture flags,
  and the summation orders copied from the reference (D20, D16's
  consequences, the per-thread sums) are free to change;
- consequently the kernel variants and `EIGENEXA_REDUCTION_KERNEL` go,
  and so do the lockstep tests' reference shims.

Candidates enabled by this, collected as they are found:
- reduction, v := A u (`multiplyMatrix`, from step 4.4). The port copies
  the reference's hand-unrolled kernel (groups of 4 columns, row blocks,
  single leading columns, per-thread partial vectors summed in a fixed
  order, the zeroing of rows below the diagonal that the groups read) in
  two compiler-dependent variants, and is 1.16 times slower than the
  reference on Kon's workstation. The product itself is simple: one pass
  over the local part of the strictly upper triangle U gives U u (by
  local row, with u in the column distribution) and U^T u (by local
  column, column dot products with u in the row distribution), for two
  vectors at once. Two ways to write it plainly, to be compared with a
  benchmark of the kernel alone (reference `au`, both ways; Kon's
  workstation), taking the simplest one that is at least as fast:
  1. Plain loops, the compiler vectorising: per local column, one loop
     over the rows above its diagonal doing both the row updates and the
     dot products, with `#pragma omp simd reduction(+: ...)` on the dot
     products (allows reassociation in exactly those sums, portable
     across GCC, icpx and Clang); cache blocking by rows kept. No zeroing
     below the diagonal needed (each column stops at its diagonal).
     Risk: the reference's groups of 4 columns also save a load and store
     of the row vectors per column (an unroll-and-jam that compilers rarely
     do by themselves), so this may be slower.
  2. BLAS on tiles: the local triangle cut into tiles of about 256 x 256,
     dealt to the threads; per tile two calls, `dgemm` with the two
     reflectors as right-hand sides for U u and the transposed product for
     U^T u, the second finding the tile still in cache. Diagonal tiles
     are computed whole, with zeros below the diagonal (the trailing
     update then must keep the lower triangle zero, or the diagonal tiles
     use a small loop), wasting less than half a tile each (about 5 % at
     realistic sizes). The least code of our own; MKL brings AVX-512 and
     FMA (already relied on in the back-transformation). Risk: the
     efficiency of `dgemm` with only two right-hand sides, to be measured.
  With tiles, the result can also be made independent of the number of
  threads: partial vectors per column tile instead of per thread, summed
  in tile order.
- reduction, the other parts (steps 4.5, 4.6: `compute_v`,
  `local_2update`, the trailing update): the same, written for clarity
  and speed rather than the reference's order (the trailing update is
  `dgemm` on tiles already).

**Phase 9: final cleanup** (after phase 8; Kon, review of step 7.4):
- public interface: `Log.hpp` installed though a program does not need it
  (move it to `src/`?); `LocalLayout`'s members that only the solver uses
  (its constructor, `localRowCount`, `localColCount`, `diagonalPeriod`,
  `firstDiagonal`, `firstOwnDiagonal`); the build-detail macros of
  `Config.hpp` (`EIGENEXA_FP_CONTRACT_ENABLED`,
  `EIGENEXA_REDUCTION_KERNEL_INTEL`, `EIGENEXA_HAVE_MPI_LARGE_COUNT`);
- the installed headers' references to `doc/C++PORT.md` and its decision
  numbers (the document is not installed);
- the README's status and tested configurations after phase 8.

Steps (agreed with Kon, 2026-12-21; each reviewed and tested on its own):
- *Rename (done)*: the short name "B&II" became "BI2" (D9).
- **P9a** *(done; Kon: tests pass on macOS and Varuna, whose MPI has the
  large-count functions)*: `Config.hpp` split. The installed
  `EigenExa/Config.hpp` keeps what a program may need: the version and
  `EIGENEXA_ILP64` (kept public, Kon: a program calling ScaLAPACK itself
  needs the same integers at compile time; `Version::ilp64()` tells it at
  run time). The build details, `EIGENEXA_HAVE_MPI_LARGE_COUNT`,
  `EIGENEXA_FP_CONTRACT_ENABLED` and `EIGENEXA_ARCH_NAME`, move to
  `BuildDetails.hpp`, generated from `src/BuildDetails.hpp.in` into the
  build directory's `src/`, not installed; the library sees it privately,
  the tests and benchmarks through `eigenexa_test_support`. Its users:
  `src/MPI.cpp` and `benchmark_solver`. `EIGENEXA_REDUCTION_KERNEL_INTEL`
  was already gone (optimisation.md C2); `PentadiagonalReduction.hpp`
  no longer includes `Config.hpp`, a leftover of it.
- **P9b** *(done)*: `Log.hpp` from `include/EigenExa/` to
  `src/`, not installed (no installed header included it). Its users (the
  library's sources, `test_log`, `test_divide_and_conquer`, both
  benchmarks) include `"Log.hpp"`. No finer control of the output (Kon):
  the library prints only with `Options::logTimings`, and a fatal error's
  message before `MPI_Abort`; a program that needs more replaces `Log`
  (said in `Log.hpp`).
- **P9c** *(done)*: `LocalLayout`'s solver-only members
  (`localRowCount`, `localColCount`, `diagonalPeriod`, `firstDiagonal`,
  `firstOwnDiagonal`) to `SolverLayout` (`src/SolverLayout.hpp/.cpp`), a
  class derived from `LocalLayout` with the same constructor: the
  reduction's and the back-transformation's `m_layout` are one, the vector
  redistribution and `test_vector_redistribution` use its static
  `firstDiagonal`; the call sites are unchanged. Every other user (the
  solver, the D&C, BI2, the tests and benchmarks) needs only the public
  members. `LocalLayout` keeps the mapping both ways (`globalRow`/`Col`,
  `rowOwner`/`colOwner`, `localRow`/`Col`) and its constructor, public
  (Kon), documented as the layout `solver.layout(n)` gives, for a grid
  the caller describes (to plan memory or input and output ahead).
- **P9d** *(done)*: the installed headers without references
  to this document, optimisation.md and their decision numbers (24 in
  `PentaSolver.hpp`, `Types.hpp`, `LocalLayout.hpp`, `Config.hpp.in`); each
  comment keeps its substance, said in place where it matters to a user:
  why the reduction block size is even (pairs of columns; D22), that the
  padding rows are not part of the matrix (D31), that the other integer
  width is a fatal error naming the library (D32), that BI2's unsupported
  inputs were not met in any test or run (Q26). Also `Log` out of the
  public comments (internal since P9b): "a fatal error", "writes ... to
  stderr", and `logTimings` says that without it the solver writes
  nothing but a fatal error's line. Comments only, ASCII only; the
  headers' code is unchanged. The internal headers in `src/` keep their
  references (the documents travel with the sources).
- **P9e** *(for Kon's review)*: the README after phase 8. The
  introduction: the three stages with BI2 the default and the D&C the
  option, the optimisations in short, the largest run (S13d), what the
  tests compare now (the reduction within rounding since C2, the rest bit
  for bit on the reference's inputs, the solver by eigenvalues, residual
  and orthogonality), and a link to optimisation.md. Section 3.4: BI2's
  unsupported inputs (Q26) among the failures; 3.5: the D&C's local
  block limits LP64 only with the D&C. Section 5 rewritten from S13b, S13c
  and S13d: processes and threads (at most a NUMA domain per process),
  time (bandwidth-bound reduction, the stages' shares, a table of four
  runs, about 2.5e-10 n^3 core-seconds, the workstation at 10000),
  memory (BI2 2.2 to 2.3 local blocks, the D&C 4.3; `--dryrun` with
  S13d's job), accuracy up to 575000. Section 10: a row for CfCA XD2000 (S13c,
  S13d), the sandbox's row as it runs now.

Phases 4, 5 and 8 are split into concrete steps when each phase starts, after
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

The accuracy check (`--check`) costs about twice the solve (two PDGEMMs)
at n = 10000 and far more for larger n; for large runs use it with
`--check-samples K` (step 6.4).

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
- **Odd reduction block sizes give wrong eigenpairs** (found while
  planning phase 4). `eigen_prd` pairs the columns of each panel from its
  right end; with an odd block size m the last pair of a panel includes a
  column left of the panel, which `compute_u` reads as column 0 of the
  panel buffer, i.e. from memory before that buffer. n = 200,
  `benchmark_solver --impl reference --check --mf M`, 1 and 4 processes:

  | M  | residual    | orthogonality |
  |----|-------------|---------------|
  | 48 | 2.0e-15     | 1.6e-16       |
  | 2  | 2.0e-15     | 1.8e-16       |
  | 47 | 2.2e-02     | 1.7e-16       |
  | 7  | 6.6e-02     | 1.7e-16       |
  | 1  | 1.9e-01     | 1.6e-16       |

  Nothing checks m. The vectors stay orthogonal, so only the residual
  shows the error. D22: `PentaSolver` rejects odd block sizes (step 4.0).
- **Back-transformation reads beyond a buffer** (found in step 3.3,
  `eigen_trbakwy_block_body1`): for block sizes not divisible by 16 the
  last tile of S = -V^T V is one row and column too large, so `gemm` reads
  the column after the block of reflectors, past the end of the buffer
  `v1` / `v2` / `v3` whenever nm m >= n. The extra entries of S are never
  used, so on Linux the results are right; on macOS the reference crashes
  there (segmentation fault in `dgemm`, Kon). With the default m = 128 it
  does not occur.
- **The reduction writes past its work buffer `v_t`** (found in step 4.4;
  **fixed in the reference**). `eigen_prd_stub` (`src/eigen_prd.F`)
  allocates `v_t` with `l_array_2 = max(max(m, 2) nz, nx + 4 m + 6)`
  elements (nx = ceil(n / rows), nz = ceil(nx / (cols / gcd))), plus a
  slack of `n_columns` = 65536, of which a cache-alignment offset
  (`offset6`, from the addresses of `v_t` and A, so different from run to
  run) takes up to all but one element. `eigen_prd_au` uses it as
  `v_t(1:nv, 1:2)`, up to nv + ceil(n / cols) elements in `body2` and
  2 x_pos in its reductions (`body3` reads there too). Where that exceeds
  `l_array_2`, the excess goes into the slack, and past the allocation
  when the offset leaves less slack than the excess: rarely, depending on
  the heap addresses. Affected: small block sizes (in the lockstep test:
  every case with m = 2, and m = 4 and 16 for small n; up to 188 doubles
  too many), and with the default m = 48 the 1 x p grids (a prime number
  of processes) from about p = 67 at large n (8393 doubles at p = 67,
  n = 575000); not the square grids of production.

  How it showed: the lockstep test hung about once in 50 runs on Kon's
  Linux workstation (`pentadiagonal_reduction.np2` or `.np4`, also before
  step 4.4). Stacks: three processes waiting in collectives of
  `eigen_prd`'s `compute_u`, the fourth inside `allocate` in
  `eigen_prd_stub`, spinning in tbbmalloc's large-object cache (ifx's
  runtime allocates through tbbmalloc), corrupted by earlier calls with
  m = 2. Confirmed in the sandbox: with the offsets forced to their
  maximum (a patched `CSTAB_round_offset`), valgrind (red zones of 4 KB)
  shows the writes past `v_t` (`eigen_prd_t2.F` lines 1033, 1275 and the
  reductions at 178 and 202) and reads (1331); `eigen_prd` called as a
  whole then differs from the lockstep driver (whose buffers have 1024
  spare elements), and on 4 processes glibc detects the corrupted heap at
  the `deallocate` (`eigen_prd.F:262`) and aborts, where Open MPI's
  backtrace handler deadlocks on the malloc lock: a hang again.

  Fix (Kon, step 4.4 review), one line in `eigen_prd_stub`:
  `l_array_2 = MAX(l_array_2, 2*nv)`. It only enlarges the buffer, so the
  arithmetic does not change. With it, under the same forced offsets,
  valgrind finds no access outside an allocation (1 and 2 processes, all
  cases of the lockstep test), and the test passes on 1, 2, 4 and 6
  processes. The reference must be rebuilt (`make -C src && make -C src
  install`).
- **The reduction also writes past its work buffer `u_t`** (found in step
  5.1; **fixed in the reference**). The same mechanism as `v_t`:
  `eigen_prd_stub` allocates `u_t` with `l_array_1 = max(max(m, 2) ny,
  nx + 4 m + 6)` elements (ny = nz max(rows, cols)) plus the slack of
  `n_columns`, shortened by a run-dependent alignment offset (`offset5`),
  and `eigen_prd_au_body2` writes `u_t(1:x_pos, 1:2)` with leading
  dimension nv (`eigen_prd_t2.F` around line 1005), up to nv + x_pos
  elements, x_pos <= nx. Exceeded for small block sizes on grids with 2 or
  more grid rows: on the CTest grids for n <= 1000 by up to 82 doubles
  (m = 2: 58 at n = 101 on 3 x 4, 65 at n = 114 on 4 x 5; m = 4 a few),
  computed from the sizes. The fix of `v_t` covered 1 and 2 processes,
  where valgrind had been run, and there `u_t` is large enough.

  How it showed: after step 4.6 (which runs the whole `eigen_prd` in every
  case of the lockstep test, including the new cases with m = 2 and
  n = 101 .. 131), rare segfaults on rank 0 on Kon's Linux workstation
  (`pentadiagonal_reduction.np20.threads1` once, then
  `.np12.threads1` and `.np20.threads3` in one run of the suite; not
  reproduced in about 50 runs in between). The core dumps: inside
  tbbmalloc's large-object cache, called from `allocate`
  (`eigen_prd.F:204`, n = 101, 3 x 4) and `deallocate` (`:267`, n = 114,
  4 x 5) in `eigen_prd_stub`, with garbage sizes: a heap corrupted by an
  earlier call. The lockstep part of the test cannot hit it (its `u_t`
  has 1024 spare elements).

  Fix (Kon, step 5.1 review), one line in `eigen_prd_stub`:
  `l_array_1 = MAX(l_array_1, 2*nv)` (nv + x_pos <= 2 nv). It only
  enlarges the buffer, so the arithmetic does not change. The reference
  must be rebuilt (`make -C src && make -C src install`).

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

### After phase 3 (C++ back-transformation)

Same configuration and procedure, Kon's workstation, n = 10000,
`--repeat 2`, interleaved:

| run | impl      | time [s] (best of 2) | reduction [s] | D&C [s] | back-transf. [s] | peak RSS / process |
|-----|-----------|----------------------|---------------|---------|------------------|--------------------|
| 1   | penta     | 41.664               | 20.70         | 14.60   | 6.35             | 957 MiB            |
| 2   | reference | 42.155               | -             | -       | -                | 1006 MiB           |
| 3   | penta     | 41.861               | 20.74         | 14.67   | 6.43             | 966 MiB            |
| 4   | reference | 42.312               | -             | -       | -                | 992 MiB            |

- The C++ back-transformation takes 6.35-6.43 s instead of 6.67-6.73 s
  (Fortran stage, "After phase 2"), about 4 % less. Likely the
  reference's C++ being built at `-O0` (D18): its own loops (copies,
  normalisation) are unoptimised, the BLAS calls are the same.
- Totals: the port is 0.45-0.49 s (1.1 %) faster than the reference in
  both pairs, including the pair where it runs first (the drift during a
  session makes later runs slower, "Baseline of the port"). The other
  stages are unchanged (reduction 20.70 s, D&C 14.60-14.67 s).
- Peak memory about 40 MiB less per process: one buffer for V and one for
  S / W instead of three each (3.3), and no work array for the
  reductions (D16).

### After phase 4 (C++ reduction)

Same configuration and procedure (step 4.7), Kon's workstation,
n = 10000, `--repeat 2`, interleaved:

| run | impl      | time [s] (best of 2) | mean [s] | reduction [s] | D&C [s] | back-transf. [s] | peak RSS / process |
|-----|-----------|----------------------|----------|---------------|---------|------------------|--------------------|
| 1   | penta     | 42.332               | 42.424   | 21.04         | 14.88   | 6.40             | 946 MiB            |
| 2   | reference | 42.716               | 43.151   | -             | -       | -                | 989 MiB            |
| 3   | penta     | 42.412               | 42.432   | 20.98         | 14.94   | 6.48             | 943 MiB            |
| 4   | reference | 42.753               | 42.759   | -             | -       | -                | 994 MiB            |

- Totals: the port is 0.34-0.38 s (0.9 %) faster than the reference in
  both pairs, also in run 3, which comes after a reference run and so has
  the session's drift against it. After phase 3 the margin was
  0.45-0.49 s.
- The C++ reduction takes 20.98-21.04 s, against 20.70-20.74 s for the
  Fortran stage in the phase 3 session: 0.24-0.34 s (1.2-1.6 %) more.
  But the unchanged Fortran D&C also takes 0.21-0.34 s more than in that
  session (14.88-14.94 s against 14.60-14.67 s), so part of it, maybe
  all, is the machine's state; the stage times of the reference are not
  measured within a session (the benchmark times only its whole
  `eigen_sx`). The margin on the totals, 0.1 s less than after phase 3,
  suggests a reduction about 0.1 s (0.5 %) slower than the reference's.
  Much less than the estimate of step 4.7 (v := A u 1.16 times slower in
  the lockstep test, step 4.4); a guess (not measured): at n = 10000 the
  matrix-vector kernel is bound by memory bandwidth, and the port's and
  the reference's loops load the same data.
- Peak memory 43-51 MiB less per process than the reference, as after
  phase 3 (the reduction's workspace is freed before the
  divide-and-conquer, as the reference's).

### After phase 5 (C++ divide-and-conquer: the whole solver is C++)

Same configuration, Kon's workstation, n = 10000, `--repeat 3`,
interleaved (step 5.9, after the fix of the D&C's workspace):

| run | impl      | time [s] (best of 3) | mean [s] | reduction [s] | D&C [s] | back-transf. [s] | peak RSS / process |
|-----|-----------|----------------------|----------|---------------|---------|------------------|--------------------|
| 1   | penta     | 41.697               | 41.763   | 20.75         | 14.57   | 6.37             | 960 MiB            |
| 2   | reference | 42.121               | 47.248   | -             | -       | -                | 1008 MiB           |
| 3   | penta     | 41.760               | 41.795   | 20.68         | 14.64   | 6.43             | 980 MiB            |
| 4   | reference | 42.174               | 42.199   | -             | -       | -                | 996 MiB            |

- Totals: the port is 0.41-0.42 s (1.0 %) faster than the reference in
  both pairs (after phase 4: 0.9 %). Run 2's mean is spoilt by two slow
  solves (53.9 and 45.7 s), system noise; best-of-3 compares.
- The C++ D&C takes 14.57-14.64 s, against 14.94-14.98 s for the Fortran
  stage just before the integration (step 5.8's runs, 2 % more) and
  14.88-14.94 s after phase 4; its parts are the reference's, with the
  same library calls, so the gain is probably mostly the redistribution
  (one `MPI_Alltoallv`, D28, instead of `dc_redist1`/`dc_redist2`'s
  pairwise rounds; not timed separately here).
- Peak memory 16-48 MiB less per process than the reference, about 10-30
  MiB more than with the Fortran D&C (942-950 MiB in step 5.8; the two
  penta runs here differ by 21 MiB themselves; the alltoallv's MPI
  buffers are a candidate). Before the fix of step 5.9 the zero-filled
  workspace cost about 390 MiB more.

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

### Reductions (step 3.0, D16)

`benchmark_reduction`, median microseconds per call, the fastest in
bold. Raw output: `cpp/experiments/` (workstation: `reduction_*.txt`;
cluster: `bench_7646279.out`). Kahan columns: the benchmark was built with
icpx's default `-fp-model=fast`, which evidently optimised the
compensation away (the Kahan sums are bit for bit the plain ones, unlike
with GCC in the sandbox; D18), so they show the cost of the extra memory
traffic only; real Kahan is slower still. Since D18 the benchmark is
built without reassociation, so later runs show real Kahan sums;
confirmed on the workstation (4 processes, n = 1000 and 65542): correctly
rounded 85.5 % with `gather_kahan` against 75.3 % with `gather`, 80.3 %
with `tree_kahan` against 74.8 % with `tree` and `MPI_Allreduce`.

Kon's workstation (Intel MPI 2021.18), the reference configuration: 4
processes, grid 2 x 2, `OMP_NUM_THREADS=2`, process columns (2 groups of
2, the back-transformation's communicator), called from the master thread
of an OpenMP region (`--comm col --omp-region`):

| n | allreduce | inplace | reduce_bcast | gather | gather_kahan | tree | tree_kahan |
|--:|--:|--:|--:|--:|--:|--:|--:|
| 5 | 0.62 | **0.61** | 1.02 | 0.89 | 0.86 | 0.84 | 0.83 |
| 32 | 0.58 | **0.53** | 0.78 | 0.64 | 0.64 | 0.63 | 0.63 |
| 1024 | 1.80 | **1.58** | 2.30 | 2.35 | 2.62 | 2.75 | 2.88 |
| 65542 | 111 | **88.6** | 134 | 187 | 249 | 282 | 223 |
| 225542 | 495 | **468** | 925 | 612 | 968 | 1383 | 1591 |
| 705542 | 3864 | 3294 | 4077 | **3196** | 4281 | 5234 | 5997 |
| 2097152 | 11705 | 10374 | 12798 | **10147** | 13140 | 16332 | 17908 |
| 4194304 | 23248 | 23503 | 26869 | **20068** | 25922 | 31790 | 35554 |

Workstation, all 8 processes (`--comm all`, 2 threads each):

| n | allreduce | inplace | reduce_bcast | gather | gather_kahan | tree | tree_kahan |
|--:|--:|--:|--:|--:|--:|--:|--:|
| 5 | 0.60 | **0.58** | 0.60 | 1.27 | 1.25 | 1.04 | 1.04 |
| 32 | 0.89 | 0.85 | **0.75** | 1.34 | 1.36 | 1.12 | 1.13 |
| 1024 | 4.09 | 3.73 | **3.46** | 8.31 | 8.87 | 5.46 | 5.82 |
| 65542 | 334 | **195** | 243 | 653 | 880 | 782 | 748 |
| 225542 | 2543 | **1760** | 1799 | 2311 | 3300 | 3996 | 4544 |
| 705542 | 8334 | 6314 | **5551** | 8977 | 11972 | 13170 | 16573 |
| 2097152 | 26077 | 19986 | **16563** | 26969 | 37414 | 39915 | 46343 |
| 4194304 | 52429 | 47477 | **36301** | 55654 | 74848 | 78499 | 89878 |

Cluster (Intel MPI 2021.14), 4 nodes, 8 processes per node, 8 cores per
process, all 32 processes (across the network):

| n | allreduce | inplace | reduce_bcast | gather | gather_kahan | tree | tree_kahan |
|--:|--:|--:|--:|--:|--:|--:|--:|
| 5 | 4.19 | **3.73** | 5.19 | 8.73 | 8.65 | 6.35 | 6.41 |
| 32 | 5.46 | **5.39** | 6.98 | 10.7 | 10.9 | 8.57 | 8.69 |
| 1024 | 16.8 | **16.2** | 18.3 | 41.2 | 43.5 | 24.2 | 25.2 |
| 65542 | 212 | **177** | 404 | 3406 | 4206 | 784 | 899 |
| 225542 | 893 | **777** | 1377 | 9670 | 11915 | 2702 | 3148 |
| 705542 | 3361 | **2296** | 4261 | 33653 | 41462 | 9445 | 19189 |
| 2097152 | 11473 | **7980** | 13788 | 100012 | 152434 | 36419 | 62410 |
| 4194304 | 23506 | **18729** | 28065 | 223494 | 367966 | 71627 | 93430 |

Cluster, process columns (8 groups of 4; with order C each column lies
within one node):

| n | allreduce | inplace | reduce_bcast | gather | gather_kahan | tree | tree_kahan |
|--:|--:|--:|--:|--:|--:|--:|--:|
| 5 | 1.28 | 1.23 | **1.12** | 1.48 | 1.46 | 1.59 | 1.59 |
| 32 | 1.26 | **1.24** | 1.30 | 1.64 | 1.65 | 1.60 | 1.61 |
| 1024 | 4.63 | **3.95** | 4.52 | 7.01 | 7.74 | 6.44 | 6.83 |
| 65542 | 131 | **103** | 163 | 356 | 465 | 343 | 391 |
| 225542 | 582 | **422** | 527 | 1365 | 1735 | 1424 | 1549 |
| 705542 | 2317 | **1236** | 2086 | 5609 | 7848 | 5792 | 9571 |
| 2097152 | 7967 | **4411** | 6780 | 19022 | 26654 | 20464 | 28670 |
| 4194304 | 14217 | **8725** | 11764 | 38320 | 55218 | 38630 | 47430 |

Further runs, same picture: workstation with 2, 4 processes and process
columns of 2 processes under 2, 4, 8 processes; `--cbwr` (workstation: no
change; cluster columns: +0.2 us on short vectors, long ones unchanged);
`--omp-region` on the cluster (no change). Accuracy: identical for all
algorithms within the noise of the summation order (largest error
2-6 eps sum|x| with 32 processes, 2-3 with 8; with 2 processes always the
correctly rounded sum). Conclusions: D16.

Claude's sandbox (2 cores, Open MPI 4.1.6, 2 processes on shared memory;
only indicative, and p = 2 is the least favourable case for a tree):

|       n | allreduce | inplace | reduce_bcast | gather | gather_kahan |  tree | tree_kahan |
|--------:|----------:|--------:|-------------:|-------:|-------------:|------:|-----------:|
|       5 |      0.78 |    0.74 |         1.30 |   1.29 |         1.30 |  1.30 |       1.29 |
|      32 |      1.13 |    1.07 |         1.70 |   1.65 |         1.67 |  1.62 |       1.65 |
|    1024 |      7.05 |    7.94 |         9.89 |   9.44 |        10.13 | 10.52 |      11.07 |
|   65542 |       143 |      89 |          185 |    193 |          247 |   298 |        333 |
|  225542 |       606 |     311 |          723 |    731 |          876 |  1076 |       1142 |
|  705542 |      2071 |    1057 |         2492 |   2740 |         3473 |  4435 |       4255 |
| 2097152 |      7489 |    3180 |         8278 |   8598 |        12469 | 16075 |      17190 |

With `--allocate` (work arrays allocated per call, as the reference's C++)
the tree takes about twice as long for long vectors (tree_kahan: 618 us at
65542, 8941 us at 705542). Accuracy: with p = 2 all algorithms give the
correctly rounded sum; with 8 processes (oversubscribed) 64 % of the
elements are correctly rounded with `MPI_Allreduce` or the plain tree,
60 % with the plain gather, 70-78 % with Kahan; the largest error is about
1-3 eps sum|x| for all.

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
- **Q10** The benchmark programs follow the coding style of the library and
  the tests (a class per program, shared parts in support classes; section
  2, coding style).
- **Q11** `protected` instead of `private` only where a test derives.
