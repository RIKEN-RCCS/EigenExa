"""Step B3.1: the count and the bisection against numpy.linalg.eigvalsh."""

import sys
import time

import numpy as np

import penta


def random_symmetric(n, seed):
    rng = np.random.default_rng(seed)
    a = rng.uniform(-1.0, 1.0, (n, n))
    return np.triu(a) + np.triu(a, 1).T


def prescribed(lam, seed):
    """Q diag(lam) Q^T with a random orthogonal Q."""
    n = len(lam)
    rng = np.random.default_rng(seed)
    q, _ = np.linalg.qr(rng.standard_normal((n, n)))
    a = (q * lam) @ q.T
    return 0.5 * (a + a.T)


def cases(n):
    rng = np.random.default_rng(7)
    yield "random dense, reduced", penta.reduce_to_penta(random_symmetric(n, 1))
    yield "uniform spectrum, reduced", penta.reduce_to_penta(prescribed(np.linspace(-1, 1, n), 2))
    lam = np.concatenate([1.0 + 1e-10 * rng.uniform(-1, 1, n // 4), np.linspace(-1, 0.5, n - n // 4)])
    yield "cluster 1e-10, reduced", penta.reduce_to_penta(prescribed(lam, 3))
    lam = np.repeat([-1.0, 0.0, 1.0], n // 3 + 1)[:n]
    yield "degenerate -1 0 1, reduced", penta.reduce_to_penta(prescribed(lam, 4))
    d = rng.uniform(-1, 1, n); e = rng.uniform(-1, 1, n); f = rng.uniform(-1, 1, n)
    e[-1] = f[-1] = f[-2] = 0.0
    yield "random pentadiagonal", (d, e, f)
    yield "tridiagonal (f = 0)", (d, e, np.zeros(n))
    yield "identity", (np.ones(n), np.zeros(n), np.zeros(n))
    # zero diagonal: every leading minor of odd order of T - 0 I vanishes
    z = np.zeros(n); o = np.ones(n); o[-1] = 0.0; g = np.ones(n); g[-2:] = 0.0
    yield "zero diagonal, ones off", (z, o, g)


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 300
    eps = np.finfo(np.float64).eps
    ok = True
    print(f"n = {n}")
    print(f"{'case':30s} {'count errors':>12s} {'max |w - numpy| / (eps |T|)':>28s} {'max width / (eps |T|)':>22s} {'time [s]':>9s}")
    for name, (d, e, f) in cases(n):
        t = penta.dense_of(d, e, f)
        ref = np.linalg.eigvalsh(t)
        _, _, norm = penta.gershgorin(d, e, f)
        norm = max(norm, np.finfo(float).tiny)
        pivmin = eps * eps * norm

        # 1. The count at shifts between the eigenvalues, where it is unambiguous.
        gaps = np.diff(ref)
        clear = gaps > 1e3 * eps * norm * n
        shifts = (ref[:-1] + 0.5 * gaps)[clear]
        expected = (np.arange(1, n))[clear]
        shifts = np.concatenate([[ref[0] - 1.0], shifts, [ref[-1] + 1.0]])
        expected = np.concatenate([[0], expected, [n]])
        got = penta.count(d, e, f, shifts, pivmin)
        count_errors = int(np.sum(got != expected))

        # 2. Bisection.
        start = time.time()
        lower, upper = penta.bisect_all(d, e, f)
        elapsed = time.time() - start
        w = 0.5 * (lower + upper)
        err = np.max(np.abs(w - ref)) / (eps * norm)
        width = np.max(upper - lower) / (eps * norm)
        sorted_ok = bool(np.all(np.diff(w) >= 0))
        good = count_errors == 0 and err < 10 * n and sorted_ok
        ok = ok and good
        print(f"{name:30s} {count_errors:12d} {err:28.2f} {width:22.2f} {elapsed:9.2f}" + ("" if good else "   FAILED"))
    print("all passed" if ok else "FAILURES")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
