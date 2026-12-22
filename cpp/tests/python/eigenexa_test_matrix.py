"""Deterministic symmetric test matrices for EigenExa::PentaSolver.

Python twin of cpp/tests/support/TestMatrix.{hpp,cpp}. Both produce
bit-identical matrices (doc/C++PORT.md, section 3):

    A[i, j] = value(seed, min(i, j), max(i, j)),     i, j = 0 .. n-1

    h     = splitmix64(splitmix64(splitmix64(seed) ^ lo) ^ hi)
    value = ((h >> 11) - 2**52) * 2**-52                    in [-1, 1)

All operations are exact (64-bit integer arithmetic modulo 2**64, and a
53-bit integer scaled by a power of two), so no floating-point rounding is
involved and the result does not depend on the language or the compiler.

Usage as a module:
    from eigenexa_test_matrix import test_matrix
    a = test_matrix(n=1000, seed=42)          # numpy (n, n) float64 array

Usage as a script (driven by CTest, see cpp/tests/CMakeLists.txt):
    python3 eigenexa_test_matrix.py compare --exe <path to test_matrix_generator>
"""

import argparse
import os
import subprocess
import sys
import tempfile

import numpy as np

_GOLDEN_GAMMA = np.uint64(0x9E3779B97F4A7C15)
_MIX_1 = np.uint64(0xBF58476D1CE4E5B9)
_MIX_2 = np.uint64(0x94D049BB133111EB)


def splitmix64(x):
    """SplitMix64 finaliser (S. Vigna) applied elementwise to a uint64 array."""
    with np.errstate(over="ignore"):
        x = np.asarray(x, dtype=np.uint64) + _GOLDEN_GAMMA
        x = (x ^ (x >> np.uint64(30))) * _MIX_1
        x = (x ^ (x >> np.uint64(27))) * _MIX_2
        return x ^ (x >> np.uint64(31))


def element_values(seed, rows, cols):
    """Values of the test matrix at the given global (0-based) indices.

    rows, cols: integer arrays of equal shape; seed: non-negative integer.
    """
    rows = np.asarray(rows, dtype=np.uint64)
    cols = np.asarray(cols, dtype=np.uint64)
    lo = np.minimum(rows, cols)
    hi = np.maximum(rows, cols)
    h = splitmix64(splitmix64(splitmix64(np.uint64(seed)) ^ lo) ^ hi)
    mantissa = (h >> np.uint64(11)).astype(np.int64) - np.int64(1 << 52)
    return mantissa.astype(np.float64) * 2.0 ** -52


def test_matrix(n, seed):
    """The full n x n symmetric test matrix as a numpy float64 array."""
    i, j = np.indices((n, n), dtype=np.uint64)
    return element_values(seed, i, j)


def _compare_with_cpp(exe):
    """Checks that the C++ generator produces bit-identical matrices."""
    cases = [(1, 0), (2, 1), (7, 42), (33, 2026), (100, 12345678901234567890)]
    failures = 0
    with tempfile.TemporaryDirectory() as tmp:
        for n, seed in cases:
            path = os.path.join(tmp, f"a_{n}_{seed}.bin")
            subprocess.run([exe, "--dump", str(n), str(seed), path], check=True)
            from_cpp = np.fromfile(path, dtype="<f8").reshape((n, n), order="F")
            from_py = test_matrix(n, seed)
            same = np.array_equal(from_cpp.view(np.uint64), from_py.view(np.uint64))
            print(f"n = {n:4d}, seed = {seed:20d}: {'bit-identical' if same else 'DIFFERENT'}")
            failures += 0 if same else 1
    return failures


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    compare = sub.add_parser("compare", help="compare with the C++ generator")
    compare.add_argument("--exe", required=True, help="path to test_matrix_generator")
    args = parser.parse_args()
    if args.command == "compare":
        return 1 if _compare_with_cpp(args.exe) else 0
    return 2


if __name__ == "__main__":
    sys.exit(main())
