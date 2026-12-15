"""Step B3.7, 1e: inputs built to defeat the 212-bit path (prototype).

sawtooth(m, k): Wilkinson's W+ repeated: the diagonal rises from 0 to m
and falls back, k times (n = 2 m k + 1), couplings e = 1 (and f, if
given). Each interior peak holds eigenvectors localised there; neighbouring
peaks see each other only through a valley of length 2m, about
1 / (m!)^2, so the k - 1 interior peaks give clusters of k - 1
eigenvalues, about 1 / (m!)^2 apart: beyond quad-double for m >= 25
(1 / (25!)^2 = 2.5e-51)."""
import numpy as np


def sawtooth(m, k, f=0.0):
    n = 2 * m * k + 1
    i = np.arange(n)
    d = np.abs(i % (2 * m) - m).astype(float)
    d = m - d          # peaks (m) at i = m, 3m, ...: the ends are valleys (0)
    e = np.r_[np.ones(n - 1), 0.0]
    ff = np.r_[np.full(n - 2, f), 0.0, 0.0]
    return d, e, ff


def dimerised(peak, valleys, bottoms, end=None):
    """Peaks of height `peak` separated by valleys: valley j has half-length
    valleys[j] (the diagonal falls by 1 per row to peak - valleys[j]) and its
    bottom raised by bottoms[j] (to tune the tunnelling between its two
    peaks). The ends fall to 0. Couplings e = 1, f = 0. With alternating
    short and long valleys the peaks pair up: a level's eigenvalues form two
    bands (an SSH chain), whose distance and widths follow from the two
    tunnelling amplitudes."""
    end = peak if end is None else end
    d = list(range(peak - end, peak))          # rising end
    for h, b in zip(valleys, bottoms):
        d.append(peak)
        down = [peak - t for t in range(1, h + 1)]
        down[-1] += b
        d += down + [peak - t for t in range(h - 1, 0, -1)]
    d.append(peak)
    d += [peak - t for t in range(1, end + 1)]  # falling end
    d = np.array(d, dtype=float)
    n = len(d)
    return d, np.r_[np.ones(n - 1), 0.0], np.zeros(n)


def cases():
    """The inputs of step 1e (n = 481 and 1073)."""
    yield "sawtooth 30 x 8", sawtooth(30, 8)
    # 24 peaks of 30, valleys of half-length 22, every other one with its
    # bottom raised by 10: the top level is two bands of 12 eigenvalues,
    # gaps 1.5e-45 .. 6.3e-45 inside a band (quad-double's grouping gap
    # 1.75e-46 ||B|| = 5.6e-45), 4.3e-44 between the bands.
    yield "dimerised 24 peaks", dimerised(30, [22] * 23, [10.0 if j % 2 == 0 else 0.0 for j in range(23)])
