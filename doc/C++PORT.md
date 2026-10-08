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
about 62 GB of memory (plus smaller workspaces of the other stages).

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

**Open (Q4):** plain functions per stage, or a runtime-polymorphic interface
for the pentadiagonal eigensolver right away? Proposal: plain functions now;
introduce an interface when a second algorithm actually appears.

### D5. Index types. **Proposed**

Two integer types, and nothing else for sizes and indices:

- `EigenExa::Index = std::int64_t` is used for **every** size, index and
  offset in our own code, including global indices (Kon: matrices with more
  than 2^31 rows are not excluded in the future).
- `EigenExa::LapackInt` is the integer type of the linked BLAS / LAPACK /
  ScaLAPACK / BLACS. It is `std::int64_t` with MKL ILP64 (Linux target) and
  `int` with LP64 libraries (macOS development builds). Chosen at build time.
- Every conversion `Index -> LapackInt` goes through one checked function
  that fails loudly if the value does not fit. So on macOS a too-large problem
  gives a clear error instead of silent overflow.

### D6. MPI. **Proposed**

- The solver works on the communicator given by the caller. Internally it
  duplicates it (`MPI_Comm_dup`, as the Fortran does) so that its messages
  never mix with the caller's.
- MPI counts are `int` in the classic API. All MPI calls go through a small
  set of wrappers that take `Index` counts. They use the MPI-4 large-count
  functions (`MPI_Bcast_c`, ...) when available, and split large messages into
  chunks otherwise.
- Index arrays are sent as `MPI_INT64_T`.
- The Fortran sets `I_MPI_CBWR=2` (Intel MPI reproducible collectives) on its
  communicator. The port keeps this for Intel MPI.

### D7. Dependencies: BLAS, LAPACK, ScaLAPACK, BLACS stay. **Agreed**

- Linux (target): Intel oneAPI MKL, ILP64 variants
  (`mkl_intel_ilp64`, `mkl_scalapack_ilp64`, `mkl_blacs_intelmpi_ilp64`).
- macOS (development, smoke tests): Accelerate + reference ScaLAPACK, LP64
  (`int32` mode, see D5).

Only the routines actually used are declared, in one header.

### D8. Accuracy. **Agreed**

- Initial tolerance: 1e-14 (relative), revisited as we learn the actual
  differences. Bit-for-bit equality with Fortran is not required (OpenMP
  reductions alone make it impractical).
- Metrics: eigenvalue differences (relative to `||A||`), residual
  `||A Z - Z diag(w)||_F / ||A||_F`, orthogonality `||Z^T Z - I||_F / n`.
  Eigenvectors are not compared element-wise (signs, degenerate subspaces).

### D9. Public interface. **Proposed**

RAII instead of `eigen_init` / `eigen_free`, and one object that owns all
the tuning parameters, so `layout()` and `solve()` can never disagree about
them (today `m_backward` must be passed identically to both calls).

```cpp
namespace EigenExa {

class PentaSolver {
public:
    struct Options {
        Index reductionBlockSize        = 48;    // was m_forward
        Index backTransformBlockSize    = 128;   // was m_backward
        GridOrder gridOrder             = GridOrder::ColumnMajor;  // was 'C'
    };

    explicit PentaSolver(MPI_Comm comm, Options options = {});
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

### D10. Language, build, layout of the code. **Proposed**

- C++20, OpenMP, MPI.
- CMake for the new library and tests (works on macOS and Linux, and can
  switch between LP64 and ILP64). The Fortran reference keeps its autotools
  build and is linked only into tests and benchmarks.
- **Open (Q1):** where the new code lives (proposal: top-level `cpp/` with
  `include/EigenExa/`, `src/`, `tests/`, `benchmarks/`).
- **Open (Q3):** test framework (proposal: plain test executables driven by
  CTest and `mpirun`; no external framework).

### D11. Code conventions. **Proposed**

- 0-based indices everywhere in C++. Conversions from the 1-based Fortran
  formulas are done once, carefully, and covered by tests.
- Column-major matrices are accessed through a tiny inlined view
  (`pointer + leading dimension`, `operator()(i, j)`), never by hand-written
  offset arithmetic.
- Descriptive names. A glossary (section 4) maps Fortran names to C++ names,
  so the Fortran can still be read side by side.
- Every function has a comment stating: what it computes (in math), the
  distribution of its inputs and outputs, and which Fortran routine (file and
  lines) it replaces.
- Performance-critical loops: `__restrict` where the Fortran relied on
  no-aliasing, same OpenMP structure as the Fortran, same BLAS calls.
- **Open (Q7):** error handling. Proposal: argument checks that all ranks
  evaluate identically throw an exception (no deadlock possible); internal
  failures call `MPI_Abort` with a message, as the Fortran does.

---

## 3. Testing strategy

1. **Deterministic symmetric test matrices.** Element `(i, j)` is a hash of
   `(seed, min(i,j), max(i,j))` (e.g. splitmix64). Any rank can compute its own
   elements without communication, and a short Python function produces the
   identical matrix for `numpy.linalg.eigh`. Later: matrices with a known
   spectrum (`Q diag(lambda) Q^T`) and with clustered/degenerate eigenvalues,
   which exercise deflation in D&C.
2. **Small n:** compare with `numpy.linalg.eigh`.
3. **Any n:** compare with the Fortran reference, and check residual and
   orthogonality (D8).
4. **Per stage:** while porting, the C++ stage and the Fortran stage get
   identical inputs and their outputs are compared. The rest of the pipeline
   stays Fortran (strangler approach, see section 5).
5. **Performance:** per-stage timings of C++ vs Fortran on the same machine,
   same `n`, same `p`, same threads.
6. **64-bit paths without huge memory:** pass a small matrix with a huge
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
| `SIGMA`                    | scaling factor                                    | `scale`                   |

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
- 0.2 CMake skeleton: finds MPI, OpenMP, BLAS/LAPACK/ScaLAPACK on macOS and
  Linux (LP64/ILP64 switch), imports the Fortran reference library, builds an
  empty library and one trivial MPI test.
- 0.3 Deterministic test-matrix generator (C++ and the identical Python).
- 0.4 Verification tools: residual, orthogonality, numpy comparison script.
- 0.5 Run the Fortran reference through the harness; record baseline accuracy
  and per-stage timings on macOS and on the cluster.

**Phase 1: foundations**

- 1.1 `Index`, `LapackInt`, checked narrowing; declarations of the used
  BLAS/LAPACK/ScaLAPACK/BLACS routines.
- 1.2 Process grid: communicator duplication, 2D grid, row/column
  communicators, BLACS context. Test: same grid as the Fortran.
- 1.3 `LocalLayout`: the `'O'` padding (`CSTAB_get_optdim`) and the cyclic
  mapping. Test: identical `nx`, `ny` to Fortran for a sweep of `n` and `p`.
- 1.4 MPI wrappers with 64-bit counts. Tests for each.
- 1.5 `PentaSolver` shell: constructor, destructor, `layout()`, and `solve()`
  calling the Fortran stages. Test: identical results to `eigen_sx`.

**Phase 2: scaling** (warm-up; one step)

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

## 6. Open questions

- **Q1** Location of the new code in the repository (D10).
- **Q2** CMake: OK?
- **Q3** Test framework (D10).
- **Q4** Stage abstraction: plain functions vs interface (D4).
- **Q5** Grid order: does production code rely on `'C'`? Keep `'R'` as an option?
- **Q6** Cluster MPI: Intel MPI (as in `benchmark_sorbus/Makefile`)? This
  decides the BLACS library (`mkl_blacs_intelmpi_ilp64`).
- **Q7** Error handling (D11).
- **Q8** Memory: is about 62 GB per rank at `n = 575000`, `p = 256` available
  on the cluster nodes? If not, reducing the D&C workspace (currently about 4
  local blocks) becomes a goal for a later phase.
