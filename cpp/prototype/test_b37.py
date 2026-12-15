"""Step B3.7, 1b: accuracy of the three layers (layers.py) against the D&C
(numpy.linalg.eigh) on the same T. Measures as in test_b32.py: "pair" the
largest |z_i^T z_j|, i != j; "residual" the largest ||T z_j - w_j z_j|| / ||T||.

Columns: blocks after splitting; singles (double-double path); groups done by
the block iteration (number/largest); groups done vector by vector in 212 bits
(number/largest); sub-groups of the safety net (number/largest); counts and
factorisations in 212 bits per such vector.

    python3 test_b37.py DIR [pattern]   the files of test_band_eigensolver --export
    python3 test_b37.py --extra         production-like and adversarial T (n = 300; Wilkinson 21 .. 101)
    python3 test_b37.py --adversary     step 1e: Wilkinson's W+ repeated (adversary.py; n = 481, 1073)
Options before these (step 1c): --narrow X (layers.NARROW = X eps), --cap C (layers.RR_CAP = C);
(step 1d) --stop-gap, --narrowing X (layers.NARROWING), --isolation 106, --refine.
The configuration of 1e: --cap 1000 --narrow 16 --stop-gap --narrowing 0.5 --isolation 106 --refine;
with --cap 0 --narrow 0 instead, every group goes to the 212-bit path (and its safety net): as a group
above the cap would at large n.

Step 1d's columns, per vector done in 212 bits: c212 and c106 counts in 212 and 106 bits; f212
factorisations in 212 bits (each with a solve and a product); f106/s106 factorisations and solves in
106 bits; p212 products T z with residual in 212 bits; ns: the cost per row of T, with the kernels Kon
measured on Varuna (g++, n = 500000; B3.7 1a and 1d): count 1462 (212) / 126 (106), factorise + solve
+ product 2750 (212), factorise 130 and solve 94 + update 34 (106; the update x := x - delta in 212
bits, pass C), product with residual in 212 bits 512 (passes A + B). 212v: the share of the vectors
that took the 212-bit path.
"""
import glob
import os
import sys
import time

import numpy as np

import gaps
import layers
import penta
from test_b32 import measures


def notes(s):
    """Remarks after a line: unconverged vectors; the safety net (Q24): neighbours absorbed, steps,
    and its check (c)."""
    text = ""
    if s.unconverged:
        text += "  (%d vectors not converged)" % s.unconverged
    if s.net_groups:
        text += "  (net: %d absorbed, steps %d..%d, check %.1e)" % (s.net_merges, min(s.net_steps),
                                                                   max(s.net_steps), s.net_check)
    return text


def run(name, d, e, f):
    start = time.time()
    w, z, s = layers.eigensystem(d, e, f)
    elapsed = time.time() - start
    residual, pair = measures(d, e, f, w, z)
    w_ref, z_ref = np.linalg.eigh(penta.dense_of(d, e, f))
    residual_ref, pair_ref = measures(d, e, f, w_ref, z_ref)
    norm = max(np.max(np.abs(w_ref)), np.finfo(float).tiny)
    difference = np.max(np.abs(w - w_ref)) / norm

    def groups(sizes):
        return "%3d/%-4d" % (len(sizes), max(sizes)) if sizes else "   -    "

    v = max(s.qd_vectors, 1)
    per = [s.qd_counts / v, s.counts_106 / v, s.qd_factorisations / v, s.factorisations_106 / v,
           s.solves_106 / v, s.products_212 / v]
    ns = (per[0] * 1462.3 + per[1] * 125.7 + per[2] * (1428.1 + 862.6 + 458.9) + per[3] * 129.7
          + per[4] * (94.4 + 33.7) + per[5] * 511.5)
    print("%-32s %4d %5d %s %s %s %3.0f%% %5.1f %5.1f %4.1f %3.1f/%3.1f %4.1f %6.0f | %8.1e %8.1e %8.1e | %8.1e %8.1e | %5.0f%s" % (
        name, len(d), s.singles, groups(s.block_groups), groups(s.qd_groups), groups(s.net_groups),
        100.0 * s.qd_vectors / len(d), *per, ns,
        pair, residual, difference, pair_ref, residual_ref, elapsed,
        notes(s)), flush=True)
    return pair, residual


def header():
    print("%-32s %4s %5s %-8s %-8s %-8s %4s %5s %5s %4s %7s %4s %6s | %8s %8s %8s | %8s %8s | %5s" % (
        "T", "n", "singl", "block", "212 bits", "net", "212v", "c212", "c106", "f212", "f/s106", "p212", "ns",
        "pair", "residual", "|w-wDC|", "pair DC", "res. DC", "time"), flush=True)


def extra_cases():
    rng = np.random.default_rng(7)
    n = 300
    significant = np.sort(rng.uniform(1.0, 2.0, 30))
    spectra = [
        ("30 in [1,2], 270 noise 1e-14", np.r_[significant, rng.uniform(-1e-14, 1e-14, n - 30)]),
        ("30 in [1,2], 270 exact zeros", np.r_[significant, np.zeros(n - 30)]),
        ("150 in [-1,1], 150 noise 1e-14", np.r_[np.sort(rng.uniform(-1.0, 1.0, n // 2)), rng.uniform(-1e-14, 1e-14, n // 2)]),
        ("geometric 1e-16 .. 1, positive", 10.0 ** (-16.0 * np.arange(n) / (n - 1))),
        ("100 each at 0, 1, 2", np.repeat([0.0, 1.0, 2.0], n // 3)),
    ]
    for number, (name, values) in enumerate(spectra):
        yield name, gaps.from_spectrum(values, number + 1)
    for size in (21, 51, 101):
        yield "Wilkinson W+ %d" % size, gaps.wilkinson(size)


def main():
    arguments = sys.argv[1:]
    while arguments and arguments[0] in ("--narrow", "--cap", "--stop-gap", "--narrowing", "--isolation", "--refine"):
        option = arguments.pop(0)
        if option == "--narrow":
            layers.NARROW = float(arguments.pop(0)) * layers.EPS
        elif option == "--cap":
            layers.RR_CAP = int(arguments.pop(0))
        elif option == "--stop-gap":
            layers.STOP_GAP = True
        elif option == "--narrowing":
            layers.NARROWING = float(arguments.pop(0))
        elif option == "--isolation":
            layers.ISOLATION_BITS = int(arguments.pop(0))
        elif option == "--refine":
            layers.REFINE = True
    sys.argv[1:] = arguments
    print("NARROW = %g eps ||B||, RR_CAP = %d; STOP_GAP %s, NARROWING %g, ISOLATION_BITS %d, REFINE %s" % (
        layers.NARROW / layers.EPS, layers.RR_CAP, layers.STOP_GAP, layers.NARROWING, layers.ISOLATION_BITS,
        layers.REFINE))
    header()
    worst_pair = worst_residual = 0.0
    if sys.argv[1:2] == ["--extra"]:
        cases = extra_cases()
    elif sys.argv[1:2] == ["--adversary"]:
        import adversary
        cases = adversary.cases()
    else:
        pattern = sys.argv[2] if len(sys.argv) > 2 else "*"
        paths = sorted(glob.glob(os.path.join(sys.argv[1], pattern + ".bin")))
        cases = ((os.path.basename(p)[:-4], penta.load_band(p)[:3]) for p in paths)
    for name, (d, e, f) in cases:
        pair, residual = run(name, d, e, f)
        worst_pair = max(worst_pair, pair)
        worst_residual = max(worst_residual, residual)
    print("worst pair %.1e, worst residual %.1e" % (worst_pair, worst_residual))


if __name__ == "__main__":
    main()
