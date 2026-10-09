"""Comparison of computed eigenvalues with numpy (doc/C++PORT.md, D8).

The eigenvalues of the test matrix (see eigenexa_test_matrix.py) are
computed with numpy.linalg.eigvalsh and compared with a computed set w:

    error = max_i |w_i - lambda_i| / max_i |lambda_i|

w must be in ascending order, as the solver returns it; it is not sorted
here, so an ordering error shows up as a large error.

Default tolerance: n * eps (doc/C++PORT.md, D8). Two correct solvers differ
by a few tens of eps, growing with n (about 0.01 - 0.6 n eps measured).

Usage as a module:
    from eigenexa_check import eigenvalue_error
    err = eigenvalue_error(w, n=1000, seed=42)

Usage as a script:
    # compare a file of n raw little-endian doubles with numpy:
    python3 eigenexa_check.py eigenvalues --file w.bin --n 1000 --seed 42 [--tol T]
    # self-test against LAPACK DSYEVD (driven by CTest):
    python3 eigenexa_check.py selftest --exe <path to test_matrix_generator>
"""

import argparse
import os
import subprocess
import sys
import tempfile

import numpy as np

from eigenexa_test_matrix import test_matrix

def default_tolerance(n):
    """Default tolerance of the eigenvalue error: n * eps (D8)."""
    return n * np.finfo(np.float64).eps


def eigenvalue_error(w, n, seed):
    """Max-norm error of w relative to the largest |eigenvalue| (numpy as reference)."""
    w = np.asarray(w, dtype=np.float64)
    if w.shape != (n,):
        raise ValueError(f"expected {n} eigenvalues, got shape {w.shape}")
    reference = np.linalg.eigvalsh(test_matrix(n, seed))
    return float(np.max(np.abs(w - reference)) / np.max(np.abs(reference)))


def read_eigenvalues(path, n):
    """Reads n raw little-endian doubles."""
    return np.fromfile(path, dtype="<f8", count=n)


def _check_file(path, n, seed, tol):
    if tol is None:
        tol = default_tolerance(n)
    error = eigenvalue_error(read_eigenvalues(path, n), n, seed)
    ok = error <= tol
    print(f"n = {n:5d}, seed = {seed:3d}: eigenvalue error {error:.2e} "
          f"({'ok' if ok else 'ABOVE'} tolerance {tol:.1e})")
    return ok


def _selftest(exe, tol):
    cases = [(1, 0), (10, 3), (200, 42), (500, 7)]
    failures = 0
    with tempfile.TemporaryDirectory() as tmp:
        for n, seed in cases:
            path = os.path.join(tmp, f"w_{n}_{seed}.bin")
            subprocess.run([exe, "--eigenvalues", str(n), str(seed), path], check=True)
            failures += 0 if _check_file(path, n, seed, tol) else 1
    return failures


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    ev = sub.add_parser("eigenvalues", help="compare a file of eigenvalues with numpy")
    ev.add_argument("--file", required=True)
    ev.add_argument("--n", type=int, required=True)
    ev.add_argument("--seed", type=int, required=True)
    ev.add_argument("--tol", type=float, default=None, help="default: n * eps")
    st = sub.add_parser("selftest", help="check LAPACK DSYEVD eigenvalues against numpy")
    st.add_argument("--exe", required=True, help="path to test_matrix_generator")
    st.add_argument("--tol", type=float, default=None, help="default: n * eps")
    args = parser.parse_args()
    if args.command == "eigenvalues":
        return 0 if _check_file(args.file, args.n, args.seed, args.tol) else 1
    if args.command == "selftest":
        return 1 if _selftest(args.exe, args.tol) else 0
    return 2


if __name__ == "__main__":
    sys.exit(main())
