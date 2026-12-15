"""Step B3.3: the double-double type of dd.py against mpmath (200 bits)."""

import sys

import mpmath
import numpy as np

from dd import DD, absolute, sqrt, where

mpmath.mp.prec = 200
EPS_DD = 2.0 ** -105


def exact(x):
    """The elements of a DD (or array) as exact mpmath numbers."""
    x = DD.of(x)
    return [mpmath.mpf(float(h)) + mpmath.mpf(float(l)) for h, l in zip(x.hi.ravel(), x.lo.ravel())]


def random_dd(rng, count, exponents):
    """Random DDs with full 106-bit mantissas and magnitudes 2^+-exponents."""
    hi = rng.uniform(1.0, 2.0, count) * rng.choice([-1.0, 1.0], count) * 2.0 ** rng.integers(-exponents, exponents, count)
    lo = hi * rng.uniform(-1.0, 1.0, count) * 2.0 ** -53
    return DD(hi) + lo       # normalises: |lo| <= ulp(hi) / 2


def worst_error(result, reference):
    """Largest |result - reference| / |reference| in units of eps_dd."""
    worst = mpmath.mpf(0)
    for got, want in zip(exact(result), reference):
        if want == 0:
            error = abs(got)
        else:
            error = abs((got - want) / want)
        worst = max(worst, error)
    return float(worst / EPS_DD)


def main():
    rng = np.random.default_rng(1)
    count = 20000
    ok = True

    def check(name, value, bound):
        nonlocal ok
        good = value <= bound
        ok = ok and good
        print(f"{name:55s} {value:10.3f}  (bound {bound:g})" + ("" if good else "   FAILED"))

    a = random_dd(rng, count, 30)
    b = random_dd(rng, count, 30)
    ea, eb = exact(a), exact(b)
    print("relative errors in units of eps_dd = 2^-105:")
    check("a + b", worst_error(a + b, [x + y for x, y in zip(ea, eb)]), 2)
    check("a - b", worst_error(a - b, [x - y for x, y in zip(ea, eb)]), 2)
    check("a * b", worst_error(a * b, [x * y for x, y in zip(ea, eb)]), 8)
    check("a / b", worst_error(a / b, [x / y for x, y in zip(ea, eb)]), 16)
    check("sqrt(|a|)", worst_error(sqrt(absolute(a)), [mpmath.sqrt(abs(x)) for x in ea]), 8)

    # Cancellation: b = -a (1 + tiny); the sum must keep its relative accuracy.
    c = a * (1.0 + 2.0 ** -40) * -1.0
    ec = exact(c)
    check("a + c with c = -a (1 + 2^-40): cancellation", worst_error(a + c, [x + y for x, y in zip(ea, ec)]), 2)

    # Mixed with doubles and arrays.
    x = rng.uniform(-3.0, 3.0, count)
    ex = [mpmath.mpf(float(v)) for v in x]
    check("a + array", worst_error(a + x, [p + q for p, q in zip(ea, ex)]), 2)
    check("array - a", worst_error(x - a, [q - p for p, q in zip(ea, ex)]), 2)
    check("array * a", worst_error(x * a, [p * q for p, q in zip(ea, ex)]), 8)
    check("array / a", worst_error(x / a, [q / p for p, q in zip(ea, ex)]), 16)
    check("a * 3.0", worst_error(a * 3.0, [p * 3 for p in ea]), 8)

    # What double precision cannot do.
    tiny = (DD(np.array([1.0])) + 1e-20) - 1.0
    check("(1 + 1e-20) - 1 = 1e-20: |error| / 1e-20", abs(float(tiny.to_double()[0]) - 1e-20) / 1e-20, 1e-12)
    third = DD(np.array([1.0])) / 3.0
    check("3 * (1 / 3) - 1: |error| / eps_dd", abs(float((third * 3.0 - 1.0).to_double()[0])) / EPS_DD, 4)

    # Comparisons, where, absolute, items.
    less = np.array([x < y for x, y in zip(ea, eb)])
    check("a < b: wrong answers", float(np.sum((a < b) != less)), 0)
    check("a >= b: wrong answers", float(np.sum((a >= b) == less)), 0)
    close = a + a.hi * 2.0 ** -90          # differs from a in lo only
    check("a < a + 2^-90 |a| (differs in lo only): wrong", float(np.sum((a < close) != (a.hi > 0))), 0)
    check("a == a.copy(): wrong", float(np.sum(~(a == a.copy()))), 0)
    picked = where(a < b, a, b)
    check("where(a < b, a, b) = min: wrong", float(np.sum([p != min(x, y) for p, x, y in zip(exact(picked), ea, eb)])), 0)
    check("absolute(a): wrong", float(np.sum([p != abs(x) for p, x in zip(exact(absolute(a)), ea)])), 0)
    m = DD(np.zeros((3, 4)))
    m[1] = a[:4]
    m[2] = 7.0
    check("items: m[1] = a[:4], m[2] = 7", float(np.sum(~(m[1] == a[:4])) + np.sum(m[2].to_double() != 7.0) + np.sum(m[0].to_double() != 0.0)), 0)
    check("to_double(): |error| / eps", float(np.max(np.abs(a.to_double() - np.array([float(v) for v in ea])) / np.abs(a.hi))) / 2.0 ** -53, 1)

    print("all passed" if ok else "FAILURES")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
