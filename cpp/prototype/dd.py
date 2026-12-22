"""Double-double numbers on NumPy arrays (step B3.3).

A double-double number is an unevaluated sum hi + lo of two doubles with
|lo| <= ulp(hi) / 2: about 106 bits, eps_dd = 2^-105 = 2.5e-32. The
operations are built from error-free transformations (Dekker, Knuth) and
follow the "accurate" variants of the QD library of Hida, Li and Bailey.

Without a fused multiply-add (NumPy has none) the exact product of two
doubles is obtained by Veltkamp's splitting, which overflows for operands
above about 2^996; no such numbers occur in the prototype. The C++ version
would use std::fma instead.

DD wraps two arrays of the same shape and supports + - * / (also with
plain floats and arrays), negation, comparisons, indexing and assignment
to items. where(), absolute() and sqrt() are functions of this module.
Not handled: infinities and NaNs, division by zero.
"""

import numpy as np

_SPLITTER = 134217729.0   # 2^27 + 1


def _two_sum(a, b):
    """s + err = a + b exactly, s = fl(a + b) (Knuth)."""
    s = a + b
    v = s - a
    return s, (a - (s - v)) + (b - v)


def _quick_two_sum(a, b):
    """The same for |a| >= |b| (Dekker)."""
    s = a + b
    return s, b - (s - a)


def _split(a):
    """a = high + low exactly, both with at most 26 significant bits (Veltkamp)."""
    t = _SPLITTER * a
    high = t - (t - a)
    return high, a - high


def _two_prod(a, b):
    """p + err = a * b exactly, p = fl(a * b) (Dekker)."""
    p = a * b
    a_high, a_low = _split(a)
    b_high, b_low = _split(b)
    return p, ((a_high * b_high - p) + a_high * b_low + a_low * b_high) + a_low * b_low


class DD:
    """An array of double-double numbers."""

    __array_priority__ = 1000   # ndarray + DD calls DD.__radd__

    def __init__(self, hi, lo=None):
        self.hi = np.asarray(hi, dtype=np.float64)
        self.lo = np.zeros_like(self.hi) if lo is None else np.asarray(lo, dtype=np.float64)

    @staticmethod
    def of(x):
        """x as a DD (a DD is returned as it is)."""
        return x if isinstance(x, DD) else DD(x)

    @property
    def shape(self):
        return self.hi.shape

    def copy(self):
        return DD(self.hi.copy(), self.lo.copy())

    def to_double(self):
        """Rounded to double precision."""
        return self.hi + self.lo

    def __getitem__(self, key):
        return DD(self.hi[key], self.lo[key])

    def __setitem__(self, key, value):
        value = DD.of(value)
        self.hi[key] = value.hi
        self.lo[key] = value.lo

    def __len__(self):
        return len(self.hi)

    # --- arithmetic -------------------------------------------------------

    def __neg__(self):
        return DD(-self.hi, -self.lo)

    def __add__(self, other):
        other = DD.of(other)
        s, e = _two_sum(self.hi, other.hi)
        t, f = _two_sum(self.lo, other.lo)
        s, e = _quick_two_sum(s, e + t)
        s, e = _quick_two_sum(s, e + f)
        return DD(s, e)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-DD.of(other))

    def __rsub__(self, other):
        return DD.of(other) + (-self)

    def __mul__(self, other):
        other = DD.of(other)
        p, e = _two_prod(self.hi, other.hi)
        e = e + (self.hi * other.lo + self.lo * other.hi)
        p, e = _quick_two_sum(p, e)
        return DD(p, e)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = DD.of(other)
        q1 = self.hi / other.hi
        r = self - other * q1
        q2 = r.hi / other.hi
        r = r - other * q2
        q3 = r.hi / other.hi
        q1, q2 = _quick_two_sum(q1, q2)
        return DD(q1, q2) + q3

    def __rtruediv__(self, other):
        return DD.of(other) / self

    # --- comparisons (arrays of bool) -------------------------------------

    def __lt__(self, other):
        other = DD.of(other)
        return (self.hi < other.hi) | ((self.hi == other.hi) & (self.lo < other.lo))

    def __gt__(self, other):
        return DD.of(other) < self

    def __le__(self, other):
        return ~(self > other)

    def __ge__(self, other):
        return ~(self < other)

    def __eq__(self, other):
        other = DD.of(other)
        return (self.hi == other.hi) & (self.lo == other.lo)

    def __ne__(self, other):
        return ~(self == other)

    __hash__ = None


def where(condition, a, b):
    """a where condition holds, b elsewhere; a DD if a or b is one."""
    if isinstance(a, DD) or isinstance(b, DD):
        a = DD.of(a)
        b = DD.of(b)
        return DD(np.where(condition, a.hi, b.hi), np.where(condition, a.lo, b.lo))
    return np.where(condition, a, b)


def absolute(a):
    """|a|, for a DD or an array."""
    if isinstance(a, DD):
        return where(a < 0.0, -a, a)
    return np.abs(a)


def sqrt(a):
    """Square root of a DD >= 0 (Karp and Markstein), or of an array."""
    if not isinstance(a, DD):
        return np.sqrt(a)
    positive = a.hi > 0.0
    x = 1.0 / np.sqrt(np.where(positive, a.hi, 1.0))
    ax = a.hi * x
    p, e = _two_prod(ax, ax)
    result = DD(ax) + (a - DD(p, e)).hi * (x * 0.5)
    return where(positive, result, 0.0)
