"""Step B3.2: eigenvectors by inverse iteration in double precision, each
vector on its own, against numpy.linalg.eigh (LAPACK's divide and conquer)
on the same T. Measures (optimisation.md, 5.1, P1), with |T| = max |w|:

    residual  = max_i |T z_i - w_i z_i|_2 / |T|
    pair      = max_{i != j} |z_i^T z_j|
    predicted = eps |T| / (smallest gap between neighbouring eigenvalues)

This step is the baseline: it is expected to lose orthogonality as
"predicted" says, and completely where eigenvalues coincide.
"""

import sys

import numpy as np

import penta
from test_b31 import prescribed, random_symmetric


def glued_wilkinson(blocks, m, glue):
    """Pentadiagonal relative of the glued Wilkinson matrix: `blocks` copies
    of a (2m+1) x (2m+1) block with diagonal |m - i| and ones on both
    subdiagonals, coupled by `glue` between neighbouring blocks."""
    size = 2 * m + 1
    n = blocks * size
    d = np.tile(np.abs(np.arange(size) - m).astype(float), blocks)
    e = np.ones(n)
    f = np.ones(n)
    for b in range(1, blocks + 1):
        last = b * size - 1
        e[last] = glue if b < blocks else 0.0
        f[last] = glue if b < blocks else 0.0
        f[last - 1] = glue if b < blocks else 0.0
    return d, e, f


def cases(n):
    rng = np.random.default_rng(7)
    yield "random dense", penta.reduce_to_penta(random_symmetric(n, 1))
    yield "uniform spectrum", penta.reduce_to_penta(prescribed(np.linspace(-1, 1, n), 2))
    lam = np.sign(rng.uniform(-1, 1, n)) * 1e8 ** (-np.arange(n) / (n - 1))
    yield "geometric, kappa 1e8", penta.reduce_to_penta(prescribed(lam, 5))
    for delta in (1e-6, 1e-10, 1e-14):
        m = n // 10
        lam = np.concatenate([1.0 + delta * np.linspace(-1, 1, m), np.linspace(-1, 0.5, n - m)])
        yield f"cluster of n/10 within {delta:.0e}", penta.reduce_to_penta(prescribed(lam, 3))
    half = np.linspace(-1, 1, n // 2)
    lam = np.concatenate([half, half + 1e-12])
    yield "pairs, 1e-12 apart", penta.reduce_to_penta(prescribed(lam, 6))
    yield "double eigenvalues", penta.reduce_to_penta(prescribed(np.concatenate([half, half]), 9))
    m = n // 10
    lam = np.concatenate([1.0 + 1e-12 * np.linspace(-1, 1, m), np.linspace(-1, 0.5, n - m)])
    yield "cluster of n/10 within 1e-12", penta.reduce_to_penta(prescribed(lam, 3))
    lam = np.repeat([-1.0, 0.0, 1.0], n // 3 + 1)[:n]
    yield "degenerate -1 0 1", penta.reduce_to_penta(prescribed(lam, 4))
    lam = np.concatenate([np.linspace(1, 2, 5), np.zeros(n - 5)])
    yield "rank 5", penta.reduce_to_penta(prescribed(lam, 8))
    lam = np.cumsum(10.0 ** -np.random.default_rng(11).uniform(0, 18, n))
    yield "gaps at all scales 1 .. 1e-18", penta.reduce_to_penta(prescribed(lam / lam[-1], 10))
    d = rng.uniform(-1, 1, n); e = rng.uniform(-1, 1, n); f = rng.uniform(-1, 1, n)
    e[-1] = f[-1] = f[-2] = 0.0
    yield "random pentadiagonal", (d, e, f)
    yield "glued Wilkinson, glue 1e-8", glued_wilkinson(max(n // 21, 2), 10, 1e-8)
    yield "identity", (np.ones(n), np.zeros(n), np.zeros(n))


def measures(d, e, f, w, z):
    norm = max(np.max(np.abs(w)), np.finfo(float).tiny)
    residual = np.max(np.linalg.norm(penta.apply(d, e, f, z) - z * w, axis=0)) / norm
    gram = z.T @ z
    np.fill_diagonal(gram, 0.0)
    return residual, np.max(np.abs(gram))


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    eps = np.finfo(np.float64).eps
    print(f"n = {n}; inverse iteration: 3 steps, double precision, no orthogonalisation")
    print(f"{'case':32s} {'min gap/|T|':>11s} {'predicted':>9s} | {'pair':>8s} {'residual':>8s} | {'pair D&C':>8s} {'res. D&C':>8s}")
    for name, (d, e, f) in cases(n):
        size = len(d)
        lower, upper = penta.bisect_all(d, e, f)
        w = 0.5 * (lower + upper)
        z = penta.inverse_iteration(d, e, f, w)
        residual, pair = measures(d, e, f, w, z)

        w_ref, z_ref = np.linalg.eigh(penta.dense_of(d, e, f))
        residual_ref, pair_ref = measures(d, e, f, w_ref, z_ref)

        norm = max(np.max(np.abs(w_ref)), np.finfo(float).tiny)
        gap = np.min(np.diff(w_ref)) / norm if size > 1 else 1.0
        predicted = min(1.0, eps / gap) if gap > 0 else 1.0
        print(f"{name:32s} {gap:11.1e} {predicted:9.1e} | {pair:8.1e} {residual:8.1e} | {pair_ref:8.1e} {residual_ref:8.1e}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
