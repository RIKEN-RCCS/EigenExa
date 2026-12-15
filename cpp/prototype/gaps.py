"""Step B3.7, step 1: how close are the eigenvalues of T really?

For every T, the eigenvalues that double precision cannot separate well
(neighbours closer than 1e3 eps ||B||) are computed to about 100 digits by
bisection with Martin and Wilkinson's count (the arrangement of
penta.eliminate) in 400-bit binary arithmetic (gmpy2/MPFR). The entries of
T are doubles, so they are exact in that arithmetic; the count is then exact
for a matrix within about 2^-400 ||B|| of T, and eigenvalues are resolved
down to about 1e-100 ||B||. The other eigenvalues keep their double values
(their gaps are known to within a few percent).

Then, for the unit roundoffs of double-double, triple-double and
quad-double, the eigenvalues whose gap to a neighbour is below the
precision's grouping gap (rule 1 scaled: 64 eps ||B|| * u / u_dd) are
chained into groups, as rule 1 does; also those equal to 100 digits.
Without splitting (B = T) and with splitting (T cut where the three
couplings across a cut are at most eps ||T||; each block B on its own,
thresholds relative to ||B||).

    python3 gaps.py DIR [DIR ...]      the files of test_band_eigensolver --export
    python3 gaps.py 'DIR/*rank_1*.bin'  some of them
    python3 gaps.py --extra            production-like and adversarial T
"""
import math
import sys
import time

import gmpy2
import numpy as np
from gmpy2 import mpfr
from scipy.linalg import eigvalsh_tridiagonal, eig_banded

import penta

gmpy2.get_context().precision = 400

EPS = 2.0 ** -52
GAP_DD = 64.0 * EPS
LEVELS = [("double-double", GAP_DD), ("triple-double", GAP_DD * 2.0 ** -53),
          ("quad-double", GAP_DD * 2.0 ** -106), ("equal, 100 digits", 1e-90)]
CANDIDATE = 1e3 * EPS   # gaps below this (relative) are recomputed in 400 bits
RESOLUTION = 1e-100     # bisection stops at this width (relative)


# ---- the count in 400 bits ----------------------------------------------------

def count(d, e, f, x, pivmin):
    """Number of eigenvalues < x (penta.eliminate, one shift, in MPFR)."""
    n = len(d)
    zero = mpfr(0)
    p1 = [zero] * 5
    p2 = [zero] * 5
    below = 0
    for r in range(n):
        row = [f[r - 2] if r >= 2 else zero, e[r - 1] if r >= 1 else zero, d[r] - x, e[r], f[r], zero, zero]
        negative = (p1[0] < 0) != (p2[0] < 0)
        for k, pivot in ((0, p2), (1, p1)):
            if r < 2 - k:
                continue
            if abs(row[k]) > abs(pivot[0]):
                for c in range(5):
                    row[k + c], pivot[c] = pivot[c], row[k + c]
                negative = not negative
            if pivot[0] != 0:
                m = row[k] / pivot[0]
                for c in range(1, 5):
                    row[k + c] = row[k + c] - m * pivot[c]
        if row[2] == 0:
            row[2] = pivmin
        negative ^= (p1[0] < 0) != (p2[0] < 0)
        negative ^= row[2] < 0
        below += negative
        p2 = p1
        p1 = row[2:7]
    return below


# ---- blocks -------------------------------------------------------------------

def gershgorin_norm(d, e, f):
    n = len(d)
    r = np.abs(e) + np.abs(f)
    r[1:] += np.abs(e[:n - 1])
    r[2:] += np.abs(f[:n - 2])
    return float(np.max(np.abs(d) + r)) if n else 0.0


def blocks(d, e, f, tau):
    """Cuts between i and i+1 where e[i], f[i], f[i-1] are all <= tau."""
    n = len(d)
    starts = [0]
    for i in range(n - 1):
        if abs(e[i]) <= tau and abs(f[i]) <= tau and (i == 0 or abs(f[i - 1]) <= tau):
            starts.append(i + 1)
    starts.append(n)
    result = []
    for a, b in zip(starts[:-1], starts[1:]):
        bd, be, bf = d[a:b].copy(), e[a:b].copy(), f[a:b].copy()
        be[-1] = 0.0
        bf[-1] = 0.0
        if b - a >= 2:
            bf[-2] = 0.0
        result.append((bd, be, bf))
    return result


def double_eigenvalues(d, e, f):
    n = len(d)
    if n == 1:
        return np.array([d[0]])
    if not np.any(f[:n - 2]):
        return eigvalsh_tridiagonal(d, e[:n - 1])
    ab = np.zeros((3, n))   # upper form for eig_banded: ab[2 + i - j, j] = T(i, j)
    ab[2, :] = d
    ab[1, 1:] = e[:n - 1]
    ab[0, 2:] = f[:n - 2]
    return eig_banded(ab, eigvals_only=True)


# ---- gaps of one block ----------------------------------------------------------

class Statistics:
    def __init__(self):
        self.counts = 0


def cluster_eigenvalues(md, me, mf, low, high, norm, pivmin, statistics):
    """The eigenvalues in [low, high) to RESOLUTION ||B||: a list of
    (value, multiplicity), ascending; values as mpfr."""
    resolution = mpfr(RESOLUTION) * mpfr(norm)
    c_low = count(md, me, mf, low, pivmin)
    c_high = count(md, me, mf, high, pivmin)
    statistics.counts += 2
    pending = [(low, high, c_low, c_high)]
    isolated = []
    multiple = []
    while pending:
        lo, hi, clo, chi = pending.pop()
        k = chi - clo
        if k == 0:
            continue
        if k == 1:
            isolated.append([lo, hi, clo])
            continue
        if hi - lo <= resolution:
            multiple.append((lo, hi, k))
            continue
        mid = lo + (hi - lo) / 2
        cm = count(md, me, mf, mid, pivmin)
        statistics.counts += 1
        pending.append((lo, mid, clo, cm))
        pending.append((mid, hi, cm, chi))
    # Refine the isolated ones until each is 1e-4 of its distance to the others.
    while True:
        intervals = sorted([(iv[0], iv[1], 1, iv) for iv in isolated] + [(lo, hi, k, None) for lo, hi, k in multiple],
                           key=lambda t: t[0])
        changed = False
        for j, (lo, hi, k, ref) in enumerate(intervals):
            if ref is None or hi - lo <= resolution:
                continue
            left = lo - intervals[j - 1][1] if j > 0 else None
            right = intervals[j + 1][0] - hi if j + 1 < len(intervals) else None
            distance = min(x for x in (left, right) if x is not None) if (left is not None or right is not None) \
                else hi - lo
            if hi - lo > distance * mpfr("1e-4"):
                mid = lo + (hi - lo) / 2
                cm = count(md, me, mf, mid, pivmin)
                statistics.counts += 1
                # The interval holds one eigenvalue: keep the half that has it.
                if cm > ref[2]:
                    ref[1] = mid
                else:
                    ref[0] = mid
                changed = True
        if not changed:
            break
    result = [((iv[0] + iv[1]) / 2, 1) for iv in isolated] + [((lo + hi) / 2, k) for lo, hi, k in multiple]
    result.sort(key=lambda t: t[0])
    return result


def block_gaps(d, e, f, statistics):
    """Relative gaps (to ||B||) between consecutive eigenvalues of the block,
    length n - 1, as floats (0 for eigenvalues equal to 100 digits)."""
    n = len(d)
    norm = gershgorin_norm(d, e, f)
    if n == 1:
        return np.zeros(0), norm
    if norm == 0.0:
        return np.zeros(n - 1), norm
    lam = np.sort(double_eigenvalues(d, e, f))
    gaps = np.diff(lam) / norm
    md = [mpfr(float(x)) for x in d]
    me = [mpfr(float(x)) for x in e]
    mf = [mpfr(float(x)) for x in f]
    pivmin = mpfr(norm) * mpfr(2) ** -1000
    # Chains of candidates.
    i = 0
    while i < n - 1:
        if gaps[i] >= CANDIDATE:
            i += 1
            continue
        a = i
        while i < n - 1 and gaps[i] < CANDIDATE:
            i += 1
        b = i   # eigenvalues a .. b form a chain
        # The double eigenvalues may be off by more than the padding (LAPACK's
        # error grows with n): let the counts decide. Widen the interval until
        # it holds eigenvalue a and b, and extend the chain to the indices it
        # holds, until both agree.
        pad_low = pad_high = 200.0 * EPS * norm
        while True:
            low = mpfr(float(lam[a])) - mpfr(pad_low)
            high = mpfr(float(lam[b])) + mpfr(pad_high)
            c_low = count(md, me, mf, low, pivmin)
            c_high = count(md, me, mf, high, pivmin)
            statistics.counts += 2
            if c_low == a and c_high == b + 1:
                break
            if c_low > a:
                pad_low *= 4.0
            elif c_low < a:
                a = c_low
            if c_high < b + 1:
                pad_high *= 4.0
            elif c_high > b + 1:
                b = c_high - 1
        i = max(i, b)
        values = cluster_eigenvalues(md, me, mf, low, high, norm, pivmin, statistics)
        total = sum(k for _, k in values)
        if total != b - a + 1:
            raise RuntimeError("cluster of %d by double, %d by the counts" % (b - a + 1, total))
        inner = []
        for j, (value, k) in enumerate(values):
            inner += [0.0] * (k - 1)
            if j + 1 < len(values):
                inner.append(float((values[j + 1][0] - value) / mpfr(norm)))
        gaps[a:b] = inner
    return gaps, norm


def groups(gaps, threshold):
    """Rule 1 with the given relative gap: (indices in groups, largest, groups)."""
    grouped = largest = number = 0
    run = 1
    for g in list(gaps) + [math.inf]:
        if g < threshold:
            run += 1
        else:
            if run > 1:
                grouped += run
                largest = max(largest, run)
                number += 1
            run = 1
    return grouped, largest, number


def analyse(name, d, e, f):
    started = time.time()
    statistics = Statistics()
    n = len(d)
    norm = gershgorin_norm(d, e, f)
    whole, _ = block_gaps(d, e, f, statistics)
    parts = blocks(d, e, f, EPS * norm)
    if len(parts) == 1:
        split = [whole]   # the same block: no need to compute it again
    else:
        split = [block_gaps(bd, be, bf, statistics)[0] for bd, be, bf in parts]
    row = {"name": name, "n": n, "blocks": len(parts), "largest block": max(len(p[0]) for p in parts),
           "smallest gap": float(np.min(whole)) if n > 1 else math.inf, "counts": statistics.counts,
           "seconds": time.time() - started}
    for label, threshold in LEVELS:
        row[("whole", label)] = groups(whole, threshold)
        totals = [groups(g, threshold) for g in split]
        row[("split", label)] = (sum(t[0] for t in totals), max([t[1] for t in totals] + [0]),
                                  sum(t[2] for t in totals))
    return row


def show(row):
    cells = []
    for where in ("whole", "split"):
        for label, _ in LEVELS:
            grouped, largest, _ = row[(where, label)]
            cells.append("%4d/%-4d" % (grouped, largest) if grouped else "    -    ")
    print("%-28s %4d %6d %5d  %s | %s  %9.1e %7d %6.0fs" % (
        row["name"], row["n"], row["blocks"], row["largest block"], " ".join(cells[:4]), " ".join(cells[4:]),
        row["smallest gap"], row["counts"], row["seconds"]), flush=True)


def header():
    print("in groups / largest group, for the grouping gaps of DD, TD, QD, and equal to 100 digits")
    print("%-28s %4s %6s %5s  %-39s | %-39s  %9s %7s %7s" % (
        "T", "n", "blocks", "large", "whole T: DD TD QD equal", "split: DD TD QD equal", "min gap", "counts",
        "time"), flush=True)


# ---- production-like and adversarial T -------------------------------------------

def from_spectrum(values, seed):
    rng = np.random.default_rng(seed)
    n = len(values)
    q, _ = np.linalg.qr(rng.standard_normal((n, n)))
    a = (q * values) @ q.T
    return penta.reduce_to_penta((a + a.T) / 2)


def wilkinson(size):
    m = (size - 1) // 2
    d = np.abs(np.arange(size) - m).astype(float)
    return d, np.ones(size) * np.r_[np.ones(size - 1), 0.0], np.zeros(size)


def extra():
    rng = np.random.default_rng(7)
    n = 300
    cases = []
    significant = np.sort(rng.uniform(1.0, 2.0, 30))
    cases.append(("30 in [1,2], 270 noise 1e-14", np.r_[significant, rng.uniform(-1e-14, 1e-14, n - 30)]))
    cases.append(("30 in [1,2], 270 exact zeros", np.r_[significant, np.zeros(n - 30)]))
    half = np.sort(rng.uniform(-1.0, 1.0, n // 2))
    cases.append(("150 in [-1,1], 150 noise 1e-14", np.r_[half, rng.uniform(-1e-14, 1e-14, n // 2)]))
    cases.append(("geometric 1e-16 .. 1, positive", 10.0 ** (-16.0 * np.arange(n) / (n - 1))))
    cases.append(("100 each at 0, 1, 2", np.repeat([0.0, 1.0, 2.0], n // 3)))
    rows = []
    for number, (name, values) in enumerate(cases):
        d, e, f = from_spectrum(values, number + 1)
        rows.append(analyse(name, d, e, f))
        show(rows[-1])
    for size in (21, 51, 101, 201):
        d, e, f = wilkinson(size)
        rows.append(analyse("Wilkinson W+ %d" % size, d, e, f))
        show(rows[-1])
    return rows


def main():
    header()
    if sys.argv[1:] == ["--extra"]:
        extra()
        return
    import glob
    import os
    for directory in sys.argv[1:]:
        pattern = directory if directory.endswith(".bin") else os.path.join(directory, "*.bin")
        for path in sorted(glob.glob(pattern)):
            d, e, f, _ = penta.load_band(path)
            show(analyse(os.path.basename(path)[:-4], d, e, f))


if __name__ == "__main__":
    main()
