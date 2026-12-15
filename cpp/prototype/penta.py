"""Prototype of route P (optimisation.md, section 6.2): eigenvalues of a
symmetric pentadiagonal matrix T by bisection (step B3.1), eigenvectors by
inverse iteration in double precision (B3.2) and by Rayleigh quotient
iteration in double-double (B3.4), groups of numerically equal eigenvalues
and the whole solver, eigensystem() (B3.5).

T is given by three arrays of length n (0-based):
    d[i] = T[i, i],  e[i] = T[i, i+1],  f[i] = T[i, i+2]
with e[n-1] = f[n-2] = f[n-1] = 0.

Everything that depends on a shift x runs over ALL shifts at once: x is an
array, and each recurrence is a Python loop over the rows of T whose body
works on arrays with one element per shift. So the loops are short in
Python terms (n iterations), and the code has the shape of a SIMD kernel
"several shifts per register".

Only eliminate() and solve() know how T - x I is factorised; the arithmetic
uses nothing but + - * /, absolute(), comparisons and where(), so the same
code runs on arrays of doubles and on double-double numbers (dd.py): the
type of the shift x decides (steps B3.3, B3.4).
"""

import numpy as np

from dd import DD, absolute, sqrt, where


# --------------------------------------------------------------------------
# Test matrices
# --------------------------------------------------------------------------

def reduce_to_penta(a):
    """Householder reduction of the symmetric matrix a to pentadiagonal form.

    Plain and unblocked, one column at a time (not EigenExa's algorithm, but
    the same class of result): T = Q^T A Q. Returns (d, e, f).
    """
    a = np.array(a, dtype=np.float64)
    n = a.shape[0]
    for k in range(n - 3):
        x = a[k + 2:, k].copy()          # keep x[0], zero x[1:]
        alpha = -np.copysign(np.linalg.norm(x), x[0])
        if alpha == 0.0:
            continue
        v = x
        v[0] -= alpha
        norm_v = np.linalg.norm(v)
        if norm_v == 0.0:
            continue
        v /= norm_v
        # A := H A H with H = I - 2 v v^T acting on rows/columns k+2 ..
        sub = a[k + 2:, k:]
        sub -= 2.0 * np.outer(v, v @ sub)
        sub = a[k:, k + 2:]
        sub -= 2.0 * np.outer(sub @ v, v)
    return band_of(a)


def band_of(t):
    """(d, e, f) of a (numerically) pentadiagonal dense matrix t."""
    n = t.shape[0]
    d = np.diag(t).copy()
    e = np.zeros(n)
    f = np.zeros(n)
    e[:n - 1] = np.diag(t, 1)
    f[:n - 2] = np.diag(t, 2)
    return d, e, f


def dense_of(d, e, f):
    """The dense symmetric matrix of (d, e, f)."""
    n = len(d)
    t = np.diag(d)
    if n > 1:
        t += np.diag(e[:n - 1], 1) + np.diag(e[:n - 1], -1)
    if n > 2:
        t += np.diag(f[:n - 2], 2) + np.diag(f[:n - 2], -2)
    return t


# --------------------------------------------------------------------------
# Elimination of T - x I: the count, and the factors for solving
# --------------------------------------------------------------------------

class Factors:
    """The elimination of T - x I for every shift x[s], kept for solve().

    Row r was eliminated against the pivotal rows r-2 and r-1, in this order:
        swapped[r][k]     where row r was exchanged with pivotal row r-2+k,
        multiplier[r][k]  the multiplier of that elimination (|m| <= 1),
        upper[r][c]       the final pivotal row r, columns r .. r+4.
    Each entry is an array with one element per shift.
    """

    def __init__(self):
        self.swapped = []
        self.multiplier = []
        self.upper = []


def eliminate(d, e, f, x, pivmin, keep=False):
    """Gaussian elimination of T - x I with row interchanges, for every
    shift x[s]; returns (below, factors).

    below[s] is the number of eigenvalues of T that are < x[s]: Sturm's
    theorem with the leading principal minors det_r of T - x I, the count
    being the number of sign changes in det_0 = 1, det_1, ..., det_n.

    The arrangement is Martin and Wilkinson's (bandet2): the rows are
    brought in one by one; row r is eliminated against the pivotal rows r-2
    and r-1, and before each elimination it is swapped with the pivotal row
    if its entry is the larger one. So all multipliers are <= 1 in
    magnitude, and only rows <= r have been touched when row r is done:
        det_r = (-1)^(number of swaps) * product of the pivots of rows 0..r,
        det_r / det_{r-1} = (-1)^(swaps of row r)
                            * (pivots of rows r-2, r-1, r after row r)
                            / (pivots of rows r-2, r-1 before row r).

    A pivotal row j holds columns j .. j+4 (interchanges widen the band
    from 2 to 4 superdiagonals). A zero pivot of a finished row is replaced
    by pivmin, so that the factors are never singular (inverse iteration at
    an exact eigenvalue then works, as in LAPACK's dstein).

    factors is None unless keep is set.
    """
    n = len(d)
    shape = x.shape
    zero = np.zeros(shape)
    p1 = [zero.copy() for _ in range(5)]   # pivotal row r-1
    p2 = [zero.copy() for _ in range(5)]   # pivotal row r-2
    below = np.zeros(shape, dtype=np.int64)
    factors = Factors() if keep else None

    for r in range(n):
        # Row r of T - x I, columns r-2 .. r+4 (the last two are fill-in).
        row = [
            zero + (float(f[r - 2]) if r >= 2 else 0.0),
            zero + (float(e[r - 1]) if r >= 1 else 0.0),
            float(d[r]) - x,
            zero + float(e[r]),
            zero + float(f[r]),
            zero.copy(),
            zero.copy(),
        ]
        # True where det_r / det_{r-1} < 0; starts with the old pivots' signs.
        ratio_negative = (p1[0] < 0.0) ^ (p2[0] < 0.0)
        swapped = [None, None]
        multiplier = [None, None]

        # Eliminate against pivotal row r-2 (its columns are row[0 .. 4]),
        # then against pivotal row r-1 (row[1 .. 5]).
        for k, pivot in ((0, p2), (1, p1)):
            if r < 2 - k:
                continue
            swap = absolute(row[k]) > absolute(pivot[0])
            for c in range(5):
                new_pivot = where(swap, row[k + c], pivot[c])
                row[k + c] = where(swap, pivot[c], row[k + c])
                pivot[c] = new_pivot
            ratio_negative ^= swap
            singular = pivot[0] == 0.0       # then row[k] is 0 too
            m = where(singular, 0.0, row[k] / where(singular, 1.0, pivot[0]))
            for c in range(1, 5):
                row[k + c] = row[k + c] - m * pivot[c]
            swapped[k] = swap
            multiplier[k] = m

        # Row r becomes the pivotal row r: its columns r .. r+4 are row[2 .. 6].
        row[2] = where(row[2] == 0.0, pivmin, row[2])
        ratio_negative ^= (p1[0] < 0.0) ^ (p2[0] < 0.0) ^ (row[2] < 0.0)
        below += ratio_negative

        p2 = p1
        p1 = row[2:7]
        if keep:
            factors.swapped.append(swapped)
            factors.multiplier.append(multiplier)
            factors.upper.append(p1)   # the list object; later swaps update it
    return below, factors


def count(d, e, f, x, pivmin):
    """Number of eigenvalues of T that are < x[s], for every shift x[s]."""
    return eliminate(d, e, f, x, pivmin)[0]


def solve(factors, b):
    """Solves (T - x[s] I) y[:, s] = b[:, s] for every shift s, in place in b
    (n rows, one column per shift), with the factors of eliminate()."""
    n = len(factors.upper)
    # The row operations of the elimination, in the same order.
    for r in range(n):
        for k in (0, 1):
            j = r - 2 + k
            if j < 0:
                continue
            swap = factors.swapped[r][k]
            b_j = where(swap, b[r], b[j])
            b[r] = where(swap, b[j], b[r])
            b[j] = b_j
            b[r] = b[r] - factors.multiplier[r][k] * b[j]
    # Back substitution with the pivotal rows.
    for r in range(n - 1, -1, -1):
        upper = factors.upper[r]
        t = b[r]
        for c in range(1, min(5, n - r)):
            t = t - upper[c] * b[r + c]
        b[r] = t / upper[0]
    return b


def apply(d, e, f, z):
    """T z for the columns of z (doubles or DD)."""
    n = len(d)
    y = z * d[:, None]
    y[:n - 1] += z[1:] * e[:n - 1, None]
    y[1:] += z[:n - 1] * e[:n - 1, None]
    y[:n - 2] += z[2:] * f[:n - 2, None]
    y[2:] += z[:n - 2] * f[:n - 2, None]
    return y


# --------------------------------------------------------------------------
# Inverse iteration
# --------------------------------------------------------------------------

def inverse_iteration(d, e, f, w, steps=3, seed=1):
    """One eigenvector per shift w[s] by inverse iteration with a fixed
    shift, every vector on its own (no orthogonalisation of any kind):
    random start, `steps` solves with the factors of T - w[s] I, each
    followed by a normalisation. Returns Z (n x len(w)), unit columns.
    """
    n = len(d)
    eps = np.finfo(np.float64).eps
    _, _, norm = gershgorin(d, e, f)
    pivmin = eps * max(norm, np.finfo(np.float64).tiny / eps)
    _, factors = eliminate(d, e, f, w, pivmin, keep=True)
    z = np.random.default_rng(seed).standard_normal((n, len(w)))
    z /= np.linalg.norm(z, axis=0)
    for _ in range(steps):
        solve(factors, z)
        z /= np.linalg.norm(z, axis=0)
    return z


# --------------------------------------------------------------------------
# Rayleigh quotient iteration in double-double
# --------------------------------------------------------------------------

EPS_DD = 2.0 ** -105


def column_dot(a, b):
    """a[:, s]^T b[:, s] for every column s, in the arithmetic of a and b."""
    total = a[0] * b[0]
    for r in range(1, len(a)):
        total = total + a[r] * b[r]
    return total


def normalise(z):
    """Scales every column of z to unit length, in place; returns z."""
    scale = 1.0 / sqrt(column_dot(z, z))
    for r in range(len(z)):
        z[r] = z[r] * scale
    return z


def rayleigh_quotient_iteration(d, e, f, lower, upper, z, steps=3):
    """Refines eigenvectors in double-double arithmetic.

    z (n x m, double) holds one approximate eigenvector per bracket
    (lower[s], upper[s]] of bisect_all(). Each step:
        rho := z^T T z                      (z has unit length)
        mu  := rho if it lies in the bracket (widened by its own width and
               2 eps |T|), otherwise the previous mu (at first the
               bracket's midpoint): the shift never leaves its eigenvalue;
        z   := (T - mu I)^-1 z, normalised.
    Returns (w, z, residual): the Rayleigh quotients and the vectors after
    the last step as DD, and |T z - w z|_2 per column (double).
    """
    n = len(d)
    eps = np.finfo(np.float64).eps
    _, _, norm = gershgorin(d, e, f)
    norm = max(norm, np.finfo(np.float64).tiny / EPS_DD)
    pivmin = EPS_DD * norm
    slack = (upper - lower) + 2.0 * eps * norm
    z = normalise(DD(z.copy()))
    mu = DD(0.5 * (lower + upper))
    for _ in range(steps):
        rho = column_dot(z, apply(d, e, f, z))
        inside = (rho > lower - slack) & (rho < upper + slack)
        mu = where(inside, rho, mu)
        _, factors = eliminate(d, e, f, mu, pivmin, keep=True)
        solve(factors, z)
        normalise(z)
    tz = apply(d, e, f, z)
    w = column_dot(z, tz)
    for r in range(n):
        tz[r] = tz[r] - w * z[r]
    residual = sqrt(column_dot(tz, tz)).to_double()
    return w, z, residual


# --------------------------------------------------------------------------
# Bisection
# --------------------------------------------------------------------------

def gershgorin(d, e, f):
    """An interval that contains all eigenvalues of T, and a norm of T."""
    n = len(d)
    radius = np.abs(e) + np.abs(f)
    radius[1:] += np.abs(e[:n - 1])
    radius[2:] += np.abs(f[:n - 2])
    lo = np.min(d - radius)
    hi = np.max(d + radius)
    return lo, hi, max(abs(lo), abs(hi))


def bisect_all(d, e, f, steps=None):
    """All eigenvalues of T, ascending, by bisection in double precision.

    Returns (lower, upper): eigenvalue i (0-based) lies in
    (lower[i], upper[i]], certified by count(lower[i]) <= i < count(upper[i]).
    """
    n = len(d)
    eps = np.finfo(np.float64).eps
    lo0, hi0, norm = gershgorin(d, e, f)
    pivmin = eps * eps * max(norm, np.finfo(np.float64).tiny / (eps * eps))
    margin = 2.0 * eps * norm * n + pivmin
    lower = np.full(n, lo0 - margin)
    upper = np.full(n, hi0 + margin)
    index = np.arange(n)
    if steps is None:
        steps = 64
    for _ in range(steps):
        mid = lower + 0.5 * (upper - lower)
        active = (mid > lower) & (mid < upper)
        if not active.any():
            break
        below = count(d, e, f, mid, pivmin)
        go_up = below <= index          # eigenvalue i is >= mid
        lower = np.where(active & go_up, mid, lower)
        upper = np.where(active & ~go_up, mid, upper)
    return lower, upper


# --------------------------------------------------------------------------
# Groups of numerically equal eigenvalues, and the whole solver (step B3.5)
# --------------------------------------------------------------------------

GROUP_GAP = 64.0          # in units of eps |T|: closer neighbours form a group
GROUP_SEPARATION = 1000.0  # a group's distance to the rest, in units of its shift distance


def shift_distance(low, high, norm):
    """How far below a group [low, high] its shift is placed: beyond the
    group's width, and beyond the uncertainty of the brackets."""
    return max(4.0 * (high - low), 16.0 * np.finfo(np.float64).eps * norm)


def find_groups(lower, upper, norm):
    """Splits the eigenvalue indices into runs (first, last + 1).

    1. Neighbours i, i+1 belong to the same run if their brackets are
       closer than GROUP_GAP eps |T|: such eigenvalues are too close for
       independent vectors to be orthogonal.
    2. A run of two or more (a group) must be well separated for the block
       iteration of group_eigenvectors(): while a neighbouring run is
       closer than GROUP_SEPARATION times the group's shift distance, the
       group absorbs it. Clusters inside clusters thus end up as one group.
    Runs of one index are the separated eigenvalues.
    """
    eps = np.finfo(np.float64).eps
    n = len(lower)
    close = (lower[1:] - upper[:-1]) <= GROUP_GAP * eps * norm
    starts = np.concatenate([[0], np.where(~close)[0] + 1, [n]])
    runs = [[int(a), int(b)] for a, b in zip(starts[:-1], starts[1:])]
    k = 0
    while k < len(runs):
        a, b = runs[k]
        if b - a > 1:
            need = GROUP_SEPARATION * shift_distance(lower[a], upper[b - 1], norm)
            if k > 0 and lower[a] - upper[a - 1] < need:
                runs[k - 1][1] = b            # absorb the left neighbour ...
                del runs[k]
                k -= 1                        # ... and look at the larger group again
                continue
            if k + 1 < len(runs) and lower[b] - upper[b - 1] < need:
                runs[k][1] = runs[k + 1][1]
                del runs[k + 1]
                continue
        k += 1
    return [(a, b) for a, b in runs]


def group_eigenvectors(d, e, f, low, high, size, gap, norm, seed=1):
    """An orthonormal basis of the invariant subspace of the `size`
    eigenvalues in [low, high] (a group: a cluster whose distance `gap` to
    the rest of the spectrum is large against its width; find_groups), and
    their eigenvalues.

    Block inverse iteration with ONE shift mu for the whole group, placed
    below the group at the distance delta = shift_distance(): all
    eigenvalues of the group are then amplified by nearly the same factor
    1 / delta, so the vectors stay well conditioned, and the rest of the
    spectrum by at most 1 / (gap - delta). Each step: solve in
    double-double, round to double, orthonormalise (Householder QR in
    double precision); a step reduces the part of the vectors outside the
    subspace by rho = (delta + width) / (gap - delta), so the number of
    steps follows from rho (plus one, since the first QR sees badly scaled
    columns).
    Finally Rayleigh-Ritz inside the group: H = V^T (T - mu I) V, with
    (T - mu I) V formed in double-double (its entries are small
    differences), and V := V Y for the eigenvectors Y of H.
    """
    n = len(d)
    delta = shift_distance(low, high, norm)
    rho = (delta + (high - low)) / (gap - delta)
    steps = min(12, max(2, int(np.ceil(np.log(1e-18) / np.log(rho)))) + 1)
    mu = DD(np.array([low - delta]))
    _, factors = eliminate(d, e, f, mu, EPS_DD * norm, keep=True)   # one factorisation
    v = np.random.default_rng(seed).standard_normal((n, size))
    for _ in range(steps):
        x = solve(factors, DD(v))
        v, _ = np.linalg.qr(normalise(x).to_double())
    r = apply(d, e, f, DD(v))
    for row in range(n):
        r[row] = r[row] - mu * v[row]
    h = v.T @ r.to_double()
    theta, y = np.linalg.eigh(0.5 * (h + h.T))
    return (mu + theta).to_double(), v @ y


def eigensystem(d, e, f, steps=2):
    """All eigenvalues (ascending) and eigenvectors of T: route P.

    Bisection in double precision; separated eigenvalues by Rayleigh
    quotient iteration in double-double, every vector on its own; groups by
    group_eigenvectors(). Returns (w, z, groups), w and z in double
    precision, groups the list of (first, last + 1) of the groups found.
    """
    n = len(d)
    _, _, norm = gershgorin(d, e, f)
    norm = max(norm, np.finfo(np.float64).tiny / EPS_DD)
    lower, upper = bisect_all(d, e, f)
    runs = find_groups(lower, upper, norm)
    single = np.array([a for a, b in runs if b - a == 1], dtype=np.int64)
    groups = [(a, b) for a, b in runs if b - a > 1]

    w = np.empty(n)
    z = np.empty((n, n))
    if len(single) > 0:
        w0 = 0.5 * (lower[single] + upper[single])
        z0 = inverse_iteration(d, e, f, w0, steps=2)
        w_dd, z_dd, _ = rayleigh_quotient_iteration(d, e, f, lower[single], upper[single], z0, steps)
        w[single] = w_dd.to_double()
        z[:, single] = z_dd.to_double()
    for number, (a, b) in enumerate(groups):
        gap = min(lower[a] - upper[a - 1] if a > 0 else np.inf, lower[b] - upper[b - 1] if b < n else np.inf)
        gap = min(gap, 4.0 * norm)   # a group that is the whole spectrum
        w[a:b], z[:, a:b] = group_eigenvectors(d, e, f, lower[a], upper[b - 1], b - a, gap, norm, seed=number + 1)
    return w, z, groups


# --------------------------------------------------------------------------
# Matrices exported by the library's test (step A0.1e)
# --------------------------------------------------------------------------

def load_band(path):
    """T and its reference eigenvalues from a file written by
    `test_band_eigensolver --n N --export DIR`: 4 n raw doubles, d,
    e[i] = T(i, i+1), f[i] = T(i, i+2) (both zero-padded to n) and the
    eigenvalues (ascending). Returns (d, e, f, lam)."""
    x = np.fromfile(path, dtype=np.float64)
    n = len(x) // 4
    return x[:n].copy(), x[n:2 * n].copy(), x[2 * n:3 * n].copy(), x[3 * n:].copy()
