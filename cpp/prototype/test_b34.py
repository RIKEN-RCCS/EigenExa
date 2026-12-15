"""Step B3.4: eigenvectors by Rayleigh quotient iteration in double-double
arithmetic, each vector on its own (no orthogonalisation), on the matrices
of step B3.2. Columns: the measures of test_b32.py for

    double   inverse iteration in double precision (step B3.2),
    dd       the same vectors after `steps` Rayleigh quotient steps in
             double-double, rounded to double,
    D&C      numpy.linalg.eigh on the same T.

"res. dd" is the largest residual |T z - w z| / |T| before rounding the
vectors to double: it shows what the double-double iteration reached.
"""

import sys
import time

import numpy as np

import penta
from test_b32 import cases, measures


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    steps = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    only = sys.argv[3] if len(sys.argv) > 3 else ""
    print(f"n = {n}; {steps} Rayleigh quotient steps in double-double, no orthogonalisation")
    print(f"{'case':32s} {'min gap/|T|':>11s} | {'pair':>8s} {'residual':>8s} | {'pair':>8s} {'residual':>8s} {'res. dd':>8s} | {'pair':>8s} {'residual':>8s} | {'time':>5s}")
    print(f"{'':32s} {'':11s} | {'double':>17s} | {'dd':>26s} | {'D&C':>17s} |")
    for name, (d, e, f) in cases(n):
        if only and only not in name:
            continue
        start = time.time()
        lower, upper = penta.bisect_all(d, e, f)
        w0 = 0.5 * (lower + upper)
        z0 = penta.inverse_iteration(d, e, f, w0, steps=2)
        residual0, pair0 = measures(d, e, f, w0, z0)

        w, z, residual_dd = penta.rayleigh_quotient_iteration(d, e, f, lower, upper, z0, steps)
        w = w.to_double()
        z = z.to_double()
        residual, pair = measures(d, e, f, w, z)

        w_ref, z_ref = np.linalg.eigh(penta.dense_of(d, e, f))
        residual_ref, pair_ref = measures(d, e, f, w_ref, z_ref)
        norm = max(np.max(np.abs(w_ref)), np.finfo(float).tiny)
        gap = np.min(np.diff(w_ref)) / norm if len(d) > 1 else 1.0
        print(f"{name:32s} {gap:11.1e} | {pair0:8.1e} {residual0:8.1e} | {pair:8.1e} {residual:8.1e} {np.max(residual_dd) / norm:8.1e} |"
              f" {pair_ref:8.1e} {residual_ref:8.1e} | {time.time() - start:5.0f}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
