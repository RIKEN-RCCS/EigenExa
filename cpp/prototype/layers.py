"""Step B3.7, 1b: route P with the three layers of B3.7 (optimisation.md).

1. Splitting: T is cut where all couplings across a cut are at most
   eps ||T||; every block B is a problem of its own, with thresholds
   relative to ||B|| (its Gershgorin norm).
2. Inside a block: bisection in double precision (penta.bisect_all), then
   rule 1 alone (neighbours closer than 64 eps ||B|| form a group; no
   rule 2):
   - separated eigenvalues: as B3.4/B3.5, inverse iteration in double
     precision, then Rayleigh quotient iteration in double-double;
   - a group that is well separated (B3.5's convergence factor rho <= 1e-3)
     and either at most RR_CAP large (step 1c) or narrow (width <= NARROW
     ||B||): B3.5's block inverse iteration with one shift, QR in double
     precision, and the Rayleigh-Ritz rotation for the former (memory c^2,
     bounded by the cap), none for the latter (L8); the eigenvalues are the
     brackets' midpoints;
   - every other group: each vector on its own in 212-bit arithmetic (the
     precision of quad-double; MPFR via gmpy2 stands in for it here):
     the group's eigenvalues are isolated by bisection with counts in that
     precision (neighbours sharing the tree), each interval narrowed to a
     hundredth of its distance to the others, then one step of inverse
     iteration at its midpoint and Rayleigh quotient steps kept inside it,
     until the residual is at the level of quad-double.
3. Safety net: neighbours closer than quad-double can separate (the
   grouping gap of 64 eps ||B|| u_qd / u_dd = 1.8e-46 ||B||) form a
   sub-group, computed together in 212 bits: one shift below it, block
   inverse iteration, Gram-Schmidt.

eigensystem(d, e, f) returns (w, z, statistics); w ascending.
"""
import math

import gmpy2
import numpy as np
from gmpy2 import mpfr

import gaps
import penta
from dd import DD

EPS = 2.0 ** -52
BITS = 212                          # quad-double
GAP_DD = 64.0 * EPS                 # rule 1 (L12), relative to ||B||
GAP_QD = 64.0 * EPS * 2.0 ** -106   # the same for quad-double: 1.8e-46
NARROW = 4.0 * EPS                  # L8: no rotation needed below this width (1c: up to 64 eps tried)
BLOCK_RHO = 1e-3                    # B3.5's block iteration only where it converges fast
RR_CAP = 0                          # 1c: groups up to this size take the block path with Rayleigh-Ritz, any width
NARROWING = 1e-2                    # an isolated interval: 1/100 of its distance to the others
MAX_STEPS = 10                      # steps in 212 bits per vector, at most
RESIDUAL = 2.0 ** -205              # ... until ||T z - rho z|| <= RESIDUAL ||B||
# Step 1d (lever b): cheaper vectors in groups; the defaults keep 1b.
STOP_GAP = False                    # stop at ||T z - rho z|| <= STOP_ANGLE x distance to the neighbours
STOP_ANGLE = 2.0 ** -58             # (an angle of about 3.5e-18 to the eigenvector)
ISOLATION_BITS = BITS               # 106: isolation with double-double counts, 212 only where they cannot separate
LIMIT_106 = 2.0 ** -88              # ... neighbours closer than LIMIT_106 ||B|| are isolated again in 212 bits
REFINE = False                      # residual inverse iteration: factorisation in 106 bits, residual in 212
NET_BLOCK = 0                       # Q24: the net in blocks of this many vectors (0: all at once)
CHECK_NETS = True                   # Q24 (c): check each net's vectors against the rest of its group
REFINE_GAP = 2.0 ** -80             # ... only at distances above REFINE_GAP ||B|| (closer: qd_vector)
REFINE_NARROWING = 2.0 ** -20       # ... after narrowing the interval with 106-bit counts to this x distance


def context():
    return gmpy2.context(gmpy2.get_context(), precision=BITS)


# ---- kernels in 212 bits (scalar ports of penta.eliminate, solve, apply) ------

def factorise(md, me, mf, x, pivmin):
    """penta.eliminate with keep=True, one shift, in MPFR. Returns the factors
    (swapped, multiplier, upper); upper[r] is the list object of pivotal row r,
    which later interchanges update, as in penta.eliminate."""
    n = len(md)
    zero = mpfr(0)
    p1 = [zero] * 5
    p2 = [zero] * 5
    swapped, multiplier, upper = [], [], []
    for r in range(n):
        row = [mf[r - 2] if r >= 2 else zero, me[r - 1] if r >= 1 else zero, md[r] - x, me[r], mf[r], zero, zero]
        sw = [False, False]
        mu = [zero, zero]
        for k, pivot in ((0, p2), (1, p1)):
            if r < 2 - k:
                continue
            swap = abs(row[k]) > abs(pivot[0])
            if swap:
                for c in range(5):
                    row[k + c], pivot[c] = pivot[c], row[k + c]
            m = zero if pivot[0] == 0 else row[k] / pivot[0]
            for c in range(1, 5):
                row[k + c] = row[k + c] - m * pivot[c]
            sw[k] = swap
            mu[k] = m
        if row[2] == 0:
            row[2] = pivmin
        p2 = p1
        p1 = row[2:7]
        swapped.append(sw)
        multiplier.append(mu)
        upper.append(p1)
    return swapped, multiplier, upper


def solve(factors, b):
    """penta.solve for one right-hand side (a list of mpfr), in place."""
    swapped, multiplier, upper = factors
    n = len(upper)
    for r in range(n):
        for k in (0, 1):
            j = r - 2 + k
            if j < 0:
                continue
            if swapped[r][k]:
                b[r], b[j] = b[j], b[r]
            b[r] = b[r] - multiplier[r][k] * b[j]
    for r in range(n - 1, -1, -1):
        row = upper[r]
        t = b[r]
        for c in range(1, min(5, n - r)):
            t = t - row[c] * b[r + c]
        b[r] = t / row[0]
    return b


def apply(md, me, mf, z):
    n = len(md)
    y = [md[r] * z[r] for r in range(n)]
    for r in range(n - 1):
        y[r] = y[r] + me[r] * z[r + 1]
        y[r + 1] = y[r + 1] + me[r] * z[r]
    for r in range(n - 2):
        y[r] = y[r] + mf[r] * z[r + 2]
        y[r + 2] = y[r + 2] + mf[r] * z[r]
    return y


def dot(a, b):
    total = mpfr(0)
    for x, y in zip(a, b):
        total = total + x * y
    return total


def normalise(z):
    scale = 1 / gmpy2.sqrt(dot(z, z))
    return [x * scale for x in z]


def start_vector(n, seed):
    v = np.random.default_rng(seed).standard_normal(n)
    return [mpfr(float(x)) for x in v]


# ---- the layers ----------------------------------------------------------------

class Statistics:
    def __init__(self):
        self.blocks = 0
        self.singles = 0
        self.block_groups = []     # sizes of groups done by B3.5's block iteration
        self.qd_groups = []        # sizes of groups done vector by vector in 212 bits
        self.net_groups = []       # sizes of sub-groups of the safety net
        self.qd_counts = 0         # counts in 212 bits
        self.qd_factorisations = 0  # factorisations in 212 bits (each with a solve)
        self.qd_vectors = 0
        self.unconverged = 0       # vectors in 212 bits that did not reach RESIDUAL within MAX_STEPS
        self.counts_106 = 0        # 1d: counts in 106 bits (isolation with double-double counts)
        self.factorisations_106 = 0  # 1d: factorisations in 106 bits (residual inverse iteration)
        self.solves_106 = 0        # 1d: solves with them
        self.products_212 = 0      # 1d: products T z with residual in 212 bits (residual inverse iteration)
        self.net_merges = 0        # Q24: neighbours absorbed by a net for its margin
        self.net_steps = []        # Q24: steps of each net
        self.net_check = 0.0       # Q24 (c): largest |z^T y| of a net's vector z and another vector y of its group


def split(d, e, f, tau):
    """The blocks [a, b) of T: cuts where e[i], f[i], f[i-1] are all <= tau."""
    n = len(d)
    starts = [0]
    for i in range(n - 1):
        if abs(e[i]) <= tau and abs(f[i]) <= tau and (i == 0 or abs(f[i - 1]) <= tau):
            starts.append(i + 1)
    starts.append(n)
    return list(zip(starts[:-1], starts[1:]))


def isolate(md, me, mf, low, high, norm, statistics, bits=BITS):
    """The eigenvalues in [low, high) (mpfr ends), each in an interval of its
    own narrowed to NARROWING of its distance to the others, or in a multiplet
    narrower than GAP_QD ||B||. Returns [(lo, hi, multiplicity)], ascending.
    With bits = 106 (step 1d) the counts are in double-double precision, and
    neighbours they cannot separate safely (closer than LIMIT_106 ||B||) are
    isolated again with counts in 212 bits."""
    double_double = bits < BITS
    pivmin = mpfr(norm) * mpfr(2) ** (-2 * BITS)
    limit = mpfr((LIMIT_106 if double_double else GAP_QD) * norm)
    resolution = limit / 4

    def counted(x):
        with gmpy2.context(gmpy2.get_context(), precision=bits):
            below = gaps.count(md, me, mf, x, pivmin)
        if double_double:
            statistics.counts_106 += 1
        else:
            statistics.qd_counts += 1
        return below

    c_low = counted(low)
    c_high = counted(high)
    pending = [(low, high, c_low, c_high)]
    done = []   # [lo, hi, k, count(lo)]
    while pending:
        lo, hi, clo, chi = pending.pop()
        k = chi - clo
        if k == 0:
            continue
        if k == 1 or hi - lo <= resolution:
            done.append([lo, hi, k, clo])
            continue
        mid = lo + (hi - lo) / 2
        cm = counted(mid)
        pending.append((lo, mid, clo, cm))
        pending.append((mid, hi, cm, chi))
    done.sort(key=lambda t: t[0])
    # Narrow the isolated ones.
    while True:
        changed = False
        for j, item in enumerate(done):
            lo, hi, k, clo = item
            if k > 1 or hi - lo <= resolution:
                continue
            distances = []
            if j > 0:
                distances.append(lo - done[j - 1][1])
            if j + 1 < len(done):
                distances.append(done[j + 1][0] - hi)
            if not distances or hi - lo <= mpfr(NARROWING) * min(distances):
                continue
            mid = lo + (hi - lo) / 2
            cm = counted(mid)
            if cm > clo:
                item[1] = mid
            else:
                item[0] = mid
                item[3] = cm
            changed = True
        if not changed:
            break
    # Neighbours closer than the precision can separate form a sub-group (of
    # the safety net in 212 bits; to be isolated again in 212 bits after
    # counts in 106), even where the counts happened to split them: what
    # decides is their distance (bounded above by hi of the next minus lo of
    # the last one), not whether the bisection separated them.
    merged = []   # [lo, hi, k, lo of its last member]
    for lo, hi, k, _ in done:
        if merged and hi - merged[-1][3] <= limit:
            merged[-1][1] = hi
            merged[-1][2] += k
            merged[-1][3] = lo
        else:
            merged.append([lo, hi, k, lo])
    if not double_double:
        return [(lo, hi, k) for lo, hi, k, _ in merged]
    result = []
    for lo, hi, k, _ in merged:
        if k == 1:
            result.append((lo, hi, 1))
        else:
            result.extend(isolate(md, me, mf, lo, hi, norm, statistics, bits=BITS))
    return result


def safeguard(lo, hi, distance):
    """How far outside [lo, hi) a Rayleigh quotient may lie and still become
    the shift: the interval's width, but at most a quarter of the distance
    to the neighbouring eigenvalues, so that an accepted shift is always
    nearer to this eigenvalue than to any other. (With narrowing to 1/100,
    as in 1b, this is the width; with 1/2 the width alone let the shift
    jump towards a neighbour: step 1d.)"""
    slack = hi - lo
    if distance is not None:
        slack = min(slack, distance / 4)
    return slack


def target_residual(norm, distance):
    """When a vector is accurate enough: RESIDUAL ||B||, or with STOP_GAP (1d)
    STOP_ANGLE times its distance to the neighbouring eigenvalues (not below
    the former)."""
    target = mpfr(RESIDUAL * norm)
    if STOP_GAP:
        target = max(target, mpfr(STOP_ANGLE) * distance)
    return target


def qd_vector(md, me, mf, lo, hi, norm, seed, statistics, distance=None):
    """The eigenvector of the one eigenvalue in [lo, hi): inverse iteration
    from its midpoint, the shift replaced by the Rayleigh quotient whenever
    that lies inside the interval (widened by safeguard()), until the residual
    ||T z - rho z|| is at most RESIDUAL ||B|| (at most MAX_STEPS steps; a
    random start almost orthogonal to the eigenvector needs a few more).
    Returns (eigenvalue, vector) as doubles."""
    pivmin = mpfr(norm) * mpfr(2) ** (-BITS)
    target = target_residual(norm, distance)
    mu = lo + (hi - lo) / 2
    slack = safeguard(lo, hi, distance)
    z = normalise(start_vector(len(md), seed))
    for step in range(MAX_STEPS):
        z = normalise(solve(factorise(md, me, mf, mu, pivmin), z))
        statistics.qd_factorisations += 1
        tz = apply(md, me, mf, z)
        rho = dot(z, tz)
        if lo - slack < rho < hi + slack:
            mu = rho
        residual = gmpy2.sqrt(sum((a - rho * b) ** 2 for a, b in zip(tz, z)))
        if residual <= target:
            break
    else:
        statistics.unconverged += 1
    statistics.qd_vectors += 1
    return float(mu), np.array([float(x) for x in z])


def refined_vector(md, me, mf, lo, hi, norm, seed, statistics, distance, index):
    """Step 1d: as qd_vector, by residual inverse iteration (Neumaier):
        x := x - M^-1 (T x - rho x),   M = T - sigma I factorised in 106 bits,
    with T x, rho and the residual in 212 bits. The shift sigma is fixed:
    the midpoint of [lo, hi) after narrowing it with counts in 106 bits to
    REFINE_NARROWING x distance (index: the eigenvalue's index in the block,
    so that one count per halving decides). The first step is plain inverse
    iteration; then each step contracts the error by about
    (|lambda - sigma| + c u_dd ||B||) / distance, and the residual in 212 bits
    keeps the fixed point exact. A shift that follows the Rayleigh quotient
    (the first version of this function) is not safe: from a wide interval
    it can settle nearer to a neighbour than to the eigenvalue (step 1d).
    Distances below REFINE_GAP ||B|| go to qd_vector: there the u_dd ||B||
    term no longer contracts."""
    if distance < mpfr(REFINE_GAP * norm):
        return qd_vector(md, me, mf, lo, hi, norm, seed, statistics, distance)
    pivmin = mpfr(norm) * mpfr(2) ** (-106)
    target = target_residual(norm, distance)
    with gmpy2.context(gmpy2.get_context(), precision=106):
        floor = mpfr(norm) * mpfr(2) ** (-100)
        while hi - lo > max(mpfr(REFINE_NARROWING) * distance, floor):
            mid = lo + (hi - lo) / 2
            statistics.counts_106 += 1
            if gaps.count(md, me, mf, mid, pivmin) > index:
                hi = mid
            else:
                lo = mid
        sigma = gmpy2.mpfr(lo + (hi - lo) / 2, 106)
        factors = factorise(md, me, mf, sigma, pivmin)
        statistics.factorisations_106 += 1
    x = normalise(start_vector(len(md), seed))
    for step in range(MAX_STEPS + 1):
        tx = apply(md, me, mf, x)
        statistics.products_212 += 1
        rho = dot(x, tx)
        r = [a - rho * b for a, b in zip(tx, x)]
        if gmpy2.sqrt(dot(r, r)) <= target:
            break
        if step == MAX_STEPS:
            statistics.unconverged += 1
            break
        with gmpy2.context(gmpy2.get_context(), precision=106):
            delta = solve(factors, [gmpy2.mpfr(v, 106) for v in r])
            statistics.solves_106 += 1
        x = normalise([a - b for a, b in zip(x, delta)])
    statistics.qd_vectors += 1
    return float(rho), np.array([float(v) for v in x])


def net_shift(lo, hi, norm):
    """The safety net's shift distance below its sub-group [lo, hi)."""
    return max(4 * (hi - lo), mpfr(16) * mpfr(2.0 ** -BITS) * mpfr(norm))


def net_rho(lo, hi, below, above, norm):
    """B3.5's damping per step of the net's block iteration: the shift lies
    net_shift() below lo; the nearest other eigenvalues are `below` under lo
    and `above` over hi."""
    delta = net_shift(lo, hi, norm)
    if below <= delta:
        return mpfr("inf")
    return max((delta + (hi - lo)) / (below - delta), (delta + (hi - lo)) / (above + (hi - lo) + delta))


def with_margins(intervals, norm, outside, statistics):
    """Q24 (a): rule 2 at the level of the safety net. Each sub-group of the
    net (an interval with k > 1) must be far from the other intervals
    compared with its width and its shift distance: net_rho() <= BLOCK_RHO,
    as B3.5's groups. Otherwise it absorbs its nearer neighbour (a single or
    another sub-group), and looks again. Stops at the ends of the group
    (beyond them: rule 1's gap, `outside`); net_group() then takes as many
    steps as the damping needs."""
    items = [list(t) for t in intervals]
    j = 0
    while j < len(items):
        lo, hi, k = items[j]
        below = lo - items[j - 1][1] if j > 0 else outside
        above = items[j + 1][0] - hi if j + 1 < len(items) else outside
        if k == 1 or net_rho(lo, hi, below, above, norm) <= BLOCK_RHO or len(items) == 1:
            j += 1
            continue
        if j + 1 == len(items) or (j > 0 and below <= above):
            j -= 1   # absorb the neighbour below: merge items j - 1 and j
        items[j] = [items[j][0], items[j + 1][1], items[j][2] + items[j + 1][2]]
        del items[j + 1]
        statistics.net_merges += 1
        if j == 0 and len(items) == 1:
            break
        j = max(j - 1, 0)   # the merged item's neighbours look again
    return [tuple(t) for t in items]


def net_group(md, me, mf, lo, hi, size, norm, seed, statistics, rho):
    """The safety net: a sub-group closer than quad-double can separate; one
    shift below it, block inverse iteration, Gram-Schmidt, all in 212 bits.
    Q24: as many steps as the damping rho needs (to 2^-60, at least 2); in
    blocks of NET_BLOCK vectors (0: all at once), each block orthogonalised
    against the blocks before it in every step."""
    pivmin = mpfr(norm) * mpfr(2) ** (-BITS)
    delta = net_shift(lo, hi, norm)
    factors = factorise(md, me, mf, lo - delta, pivmin)
    statistics.qd_factorisations += 1
    if rho <= 0:
        steps = 2
    elif rho >= 1:
        # Only if the sub-group spans its whole group and is several eps ||B|| wide (rule 1's gap to the
        # outside then is not large against its width): not seen; open point of Q24.
        raise RuntimeError("safety net without margin: rho %.2e" % float(rho))
    else:
        steps = max(2, int(math.ceil(60 * math.log(2) / -math.log(float(rho)))))
    statistics.net_steps.append(steps)
    block = NET_BLOCK if NET_BLOCK > 0 else size
    finished = []
    for first in range(0, size, block):
        vectors = [start_vector(len(md), seed + j) for j in range(first, min(first + block, size))]
        for _ in range(steps):
            new = []
            for v in vectors:
                v = solve(factors, list(v))
                for _ in range(2):   # Gram-Schmidt, twice: against earlier blocks and this one
                    for u in finished + new:
                        c = dot(u, v)
                        v = [x - c * y for x, y in zip(v, u)]
                new.append(normalise(v))
            vectors = new
        finished += vectors
    middle = float(lo + (hi - lo) / 2)
    return [middle] * size, [np.array([float(x) for x in v]) for v in finished]


def block_group(d, e, f, low, high, size, gap, norm, seed, rotate=False):
    """B3.5's group_eigenvectors; the Rayleigh-Ritz rotation only if rotate."""
    if rotate:
        _, v = penta.group_eigenvectors(d, e, f, low, high, size, gap, norm, seed=seed)
        return v, None
    n = len(d)
    delta = penta.shift_distance(low, high, norm)
    rho = (delta + (high - low)) / (gap - delta)
    steps = min(12, max(2, int(np.ceil(np.log(1e-18) / np.log(rho)))) + 1)
    mu = DD(np.array([low - delta]))
    _, factors = penta.eliminate(d, e, f, mu, penta.EPS_DD * norm, keep=True)
    v = np.random.default_rng(seed).standard_normal((n, size))
    for _ in range(steps):
        x = penta.solve(factors, DD(v))
        v, _ = np.linalg.qr(penta.normalise(x).to_double())
    return v, steps


def solve_block(d, e, f, statistics, seed):
    """All eigenvalues and eigenvectors of one block (doubles d, e, f)."""
    n = len(d)
    norm = gaps.gershgorin_norm(d, e, f)
    if n == 1:
        return np.array([d[0]]), np.ones((1, 1))
    if norm == 0.0:
        return np.zeros(n), np.eye(n)
    lower, upper = penta.bisect_all(d, e, f)
    # Rule 1 alone.
    runs = []
    first = 0
    for i in range(1, n + 1):
        if i == n or not (lower[i] - upper[i - 1] <= GAP_DD * norm):
            runs.append((first, i))
            first = i
    w = np.empty(n)
    z = np.zeros((n, n))
    singles = [a for a, b in runs if b - a == 1]
    statistics.singles += len(singles)
    if singles:
        single = np.array(singles)
        w0 = 0.5 * (lower[single] + upper[single])
        z0 = penta.inverse_iteration(d, e, f, w0, steps=2, seed=seed)
        w_dd, z_dd, _ = penta.rayleigh_quotient_iteration(d, e, f, lower[single], upper[single], z0, 2)
        w[single] = w_dd.to_double()
        z[:, single] = z_dd.to_double()
    md = me = mf = None
    for number, (a, b) in enumerate([run for run in runs if run[1] - run[0] > 1]):
        width = upper[b - 1] - lower[a]
        gap = min(lower[a] - upper[a - 1] if a > 0 else np.inf, lower[b] - upper[b - 1] if b < n else np.inf)
        gap = min(gap, 4.0 * norm)
        delta = penta.shift_distance(lower[a], upper[b - 1], norm)
        rho = (delta + width) / (gap - delta) if gap > delta else np.inf
        rotate = b - a <= RR_CAP
        if rho <= BLOCK_RHO and (rotate or width <= NARROW * norm):
            z[:, a:b], _ = block_group(d, e, f, lower[a], upper[b - 1], b - a, gap, norm, seed + 1000 + number,
                                       rotate)
            w[a:b] = 0.5 * (lower[a:b] + upper[a:b])
            statistics.block_groups.append(b - a)
            continue
        # Vector by vector in 212 bits.
        statistics.qd_groups.append(b - a)
        with context():
            if md is None:
                md = [mpfr(float(x)) for x in d]
                me = [mpfr(float(x)) for x in e]
                mf = [mpfr(float(x)) for x in f]
            pad = mpfr(4.0 * EPS * norm)
            intervals = isolate(md, me, mf, mpfr(float(lower[a])) - pad, mpfr(float(upper[b - 1])) + pad, norm,
                                statistics, bits=ISOLATION_BITS)
            if sum(k for _, _, k in intervals) != b - a:
                raise RuntimeError("group of %d by the brackets, %d by the counts" % (b - a, sum(k for _, _, k in intervals)))
            index = a
            outside = mpfr(GAP_DD * norm)   # the group's neighbours are farther than this (rule 1)
            intervals = with_margins(intervals, norm, outside, statistics)
            nets = []
            for j, (lo, hi, k) in enumerate(intervals):
                if k == 1:
                    distance = min(lo - intervals[j - 1][1] if j > 0 else outside,
                                   intervals[j + 1][0] - hi if j + 1 < len(intervals) else outside)
                    if REFINE:
                        w[index], z[:, index] = refined_vector(md, me, mf, lo, hi, norm, seed + 7 * index,
                                                               statistics, distance, index)
                    else:
                        w[index], z[:, index] = qd_vector(md, me, mf, lo, hi, norm, seed + 7 * index, statistics,
                                                          distance)
                else:
                    statistics.net_groups.append(k)
                    below = lo - intervals[j - 1][1] if j > 0 else outside
                    above = intervals[j + 1][0] - hi if j + 1 < len(intervals) else outside
                    values, vectors = net_group(md, me, mf, lo, hi, k, norm, seed + 7 * index, statistics,
                                                net_rho(lo, hi, below, above, norm))
                    for i in range(k):
                        w[index + i] = values[i]
                        z[:, index + i] = vectors[i]
                    nets.append((index, k))
                index += k
            if CHECK_NETS:   # Q24 (c): in the library, a check of debug builds
                for first, k in nets:
                    products = np.abs(z[:, first:first + k].T @ z[:, a:b])
                    products[:, first - a:first - a + k] -= np.eye(k)
                    statistics.net_check = max(statistics.net_check, float(np.max(np.abs(products))))
    return w, z


def eigensystem(d, e, f, seed=1):
    n = len(d)
    statistics = Statistics()
    norm = gaps.gershgorin_norm(d, e, f)
    w = np.empty(n)
    z = np.zeros((n, n))
    blocks = split(d, e, f, EPS * norm)
    statistics.blocks = len(blocks)
    for number, (a, b) in enumerate(blocks):
        bd, be, bf = d[a:b].copy(), e[a:b].copy(), f[a:b].copy()
        be[-1] = 0.0
        bf[-1] = 0.0
        if b - a >= 2:
            bf[-2] = 0.0
        w[a:b], z[a:b, a:b] = solve_block(bd, be, bf, statistics, seed + 100 * number)
    order = np.argsort(w, kind="stable")
    return w[order], z[:, order], statistics
