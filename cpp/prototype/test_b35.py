"""Step B3.5: the whole of route P, penta.eigensystem(): separated
eigenvalues by Rayleigh quotient iteration in double-double, groups of
numerically equal eigenvalues by block inverse iteration. Measures as in
test_b32.py, against numpy.linalg.eigh (D&C) on the same T; "groups": the
number of groups and the size of the largest one.
"""

import sys
import time

import numpy as np

import penta
from test_b32 import cases, measures


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    only = sys.argv[2] if len(sys.argv) > 2 else ""
    eps = np.finfo(np.float64).eps
    print(f"n = {n}; route P (2 Rayleigh quotient steps)")
    print(f"{'case':32s} {'groups':>9s} | {'pair':>8s} {'residual':>8s} {'|w-wD&C|':>8s} | {'pair':>8s} {'residual':>8s} | {'time':>5s}")
    print(f"{'':32s} {'no., max':>9s} | {'route P':>26s} | {'D&C':>17s} |")
    worst_pair = worst_residual = 0.0
    for name, (d, e, f) in cases(n):
        if only and only not in name:
            continue
        start = time.time()
        w, z, groups = penta.eigensystem(d, e, f)
        elapsed = time.time() - start
        residual, pair = measures(d, e, f, w, z)
        w_ref, z_ref = np.linalg.eigh(penta.dense_of(d, e, f))
        residual_ref, pair_ref = measures(d, e, f, w_ref, z_ref)
        norm = max(np.max(np.abs(w_ref)), np.finfo(float).tiny)
        difference = np.max(np.abs(w - w_ref)) / norm
        largest = max((b - a for a, b in groups), default=0)
        ascending = bool(np.all(np.diff(w) >= -8 * eps * norm))
        worst_pair = max(worst_pair, pair)
        worst_residual = max(worst_residual, residual)
        print(f"{name:32s} {len(groups):4d}{largest:5d} | {pair:8.1e} {residual:8.1e} {difference:8.1e} | {pair_ref:8.1e} {residual_ref:8.1e} | {elapsed:5.0f}"
              + ("" if ascending else "  NOT ASCENDING"), flush=True)
    print(f"worst pair {worst_pair:.1e}, worst residual {worst_residual:.1e}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
