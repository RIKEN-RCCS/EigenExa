#!/usr/bin/env python3
"""C9: a sweep of the solve time over n, looking for outliers of the padding.

The local arrays' leading dimension ld (CachePadding) is an odd multiple of
32 doubles; on x86 (L1 set stride 4 KiB = 512 doubles) the columns k apart
alias in L1 only for k a multiple of 16, and ld mod 512 takes 8 values (the
L1 classes 32, 96, ..., 480). On a 2 x 2 grid ld grows by 64 every 128 n, so
n = 6000 .. 7039 covers every class once (ld = 3040 .. 3552), 16 values of
n per ld with step 8.

    run      calls benchmark_solver once per n and appends its output to a log
    analyse  leaves out the disturbed runs (a process slowed from outside,
             seen as waiting in red_comm), fits every time key of the RESULT
             lines by a power of n and reports, per ld, the median deviation
             from the fit, and every n whose deviation is an outlier

Not part of the library; stdlib only. Examples (Varuna):

    python3 padding_sweep.py run --benchmark ./build-ilp64/benchmarks/benchmark_solver \\
        --np 4 --threads 2 --first 6000 --last 7039 --step 8 --log sweep_bi2.log \\
        -- --penta-eigensolver bi2
    python3 padding_sweep.py analyse sweep_bi2.log
"""

import argparse
import math
import os
import re
import statistics
import subprocess
import sys

# The keys analysed, if present (seconds); the rest of the RESULT line is ignored.
TIME_KEYS = [
    "time", "reduction", "red_multiply", "red_trailing", "red_panel", "red_comm",
    "penta_eigenproblem", "bi2_bisection", "bi2_vectors", "dc_pdgemm", "dc_secular", "dc_deflation",
    "backtransform", "bt_products", "bt_update", "bt_gather",
]

# Deviations from the fit below this are never outliers (run-to-run noise on one node).
MIN_OUTLIER = 0.03
# Robust outlier threshold, in units of the scaled median absolute deviation.
MAD_FACTOR = 4.0
# Parts shorter than this (seconds, at the largest n) are too short to judge.
MIN_SECONDS = 0.5
# A run is disturbed if the reduction's communication (which includes the waiting for the slowest
# process) exceeds this multiple of its median: some process was slowed from outside the solver.
DISTURBED_FACTOR = 2.0


def run(args):
    if args.step <= 0 or args.last < args.first:
        sys.exit("padding_sweep: need first <= last and step > 0")
    env = dict(os.environ, OMP_NUM_THREADS=str(args.threads))
    ns = list(range(args.first, args.last + 1, args.step))
    with open(args.log, "a") as log:
        for i, n in enumerate(ns):
            command = [args.mpiexec, "-n", str(args.np), args.benchmark, "--n", str(n), "--log-timings"] + args.extra
            result = subprocess.run(command, env=env, capture_output=True, text=True)
            log.write(f"### n={n} exit={result.returncode} command={' '.join(command)}\n")
            log.write(result.stdout)
            if result.stderr:
                log.write(result.stderr)
            log.flush()
            line = next((l for l in result.stdout.splitlines() if l.startswith("RESULT ")), None)
            total = re.search(r" time=([0-9.eE+-]+)", line).group(1) if line else "failed"
            print(f"[{i + 1}/{len(ns)}] n = {n}: {total} s", flush=True)
            if result.returncode != 0:
                print(result.stdout[-2000:], result.stderr[-2000:], sep="\n", file=sys.stderr)
                sys.exit(f"padding_sweep: the benchmark failed at n = {n}")


def parse(path):
    """Per run: n, ld and the time keys of its RESULT line (bii_* of logs from before the rename as bi2_*)."""
    runs = []
    ld = None
    with open(path) as log:
        for line in log:
            if line.startswith("### "):
                ld = None
            match = re.search(r"\bld = (\d+), column capacity", line)
            if match:
                ld = int(match.group(1))
            if line.startswith("RESULT "):
                fields = dict(f.split("=", 1) for f in line.replace(" bii_", " bi2_").split()[1:] if "=" in f)
                run = {"n": int(fields["n"]), "ld": ld}
                for key in TIME_KEYS:
                    if key in fields:
                        run[key] = float(fields[key])
                runs.append(run)
    return runs


def fit(ns, ts):
    """log t = a + b log n by least squares, once more without the points beyond 3 sigma."""
    points = [(math.log(n), math.log(t)) for n, t in zip(ns, ts) if t > 0]
    for _ in range(2):
        mx = statistics.fmean(x for x, _ in points)
        my = statistics.fmean(y for _, y in points)
        sxx = sum((x - mx) ** 2 for x, _ in points)
        b = sum((x - mx) * (y - my) for x, y in points) / sxx if sxx > 0 else 0.0
        a = my - b * mx
        residuals = [y - a - b * x for x, y in points]
        sigma = statistics.pstdev(residuals) or 1.0
        kept = [p for p, r in zip(points, residuals) if abs(r) <= 3 * sigma]
        if len(kept) < 3 or len(kept) == len(points):
            break
        points = kept
    return a, b


def analyse(args):
    runs = parse(args.log)
    if len(runs) < 4:
        sys.exit("padding_sweep: fewer than 4 runs in the log")
    runs.sort(key=lambda r: r["n"])
    if all("red_comm" in r for r in runs):
        median = statistics.median(r["red_comm"] for r in runs)
        disturbed = [r for r in runs if r["red_comm"] > DISTURBED_FACTOR * median]
        if disturbed:
            print(f"{len(disturbed)} disturbed runs left out (red_comm > {DISTURBED_FACTOR:.0f} x its median, "
                  "a process slowed from outside): n = " + ", ".join(str(r["n"]) for r in disturbed))
            runs = [r for r in runs if r not in disturbed]
    lds = sorted({r["ld"] for r in runs})
    print(f"{len(runs)} runs, n = {runs[0]['n']} .. {runs[-1]['n']}, ld = "
          + ", ".join(f"{ld} ({ld % 512})" for ld in lds) + "   [ld (ld mod 512)]")
    print()
    header = f"{'key':20s} {'n^b':>6s} {'worst':>8s} {'spread':>7s}  " + " ".join(f"{ld:>7d}" for ld in lds)
    print("Deviation from the fit, in per cent: worst |run|, robust spread (1.48 MAD), median per ld")
    print(header)
    outliers = []
    for key in TIME_KEYS:
        rows = [r for r in runs if key in r]
        if len(rows) < 4 or max(r[key] for r in rows) < MIN_SECONDS:
            continue
        a, b = fit([r["n"] for r in rows], [r[key] for r in rows])
        deviations = [(r, r[key] / math.exp(a + b * math.log(r["n"])) - 1.0) for r in rows]
        values = [d for _, d in deviations]
        median = statistics.median(values)
        spread = 1.4826 * statistics.median(abs(d - median) for d in values)
        worst = max(values, key=abs)
        perLd = []
        for ld in lds:
            group = [d for r, d in deviations if r["ld"] == ld]
            perLd.append(f"{100 * statistics.median(group):7.1f}" if group else f"{'-':>7s}")
        print(f"{key:20s} {b:6.2f} {100 * worst:8.1f} {100 * spread:7.1f}  " + " ".join(perLd))
        threshold = max(MIN_OUTLIER, MAD_FACTOR * spread)
        for r, d in deviations:
            if abs(d - median) > threshold:
                outliers.append((key, r["n"], r["ld"], r[key], d))
    print()
    if not outliers:
        print(f"No outliers (beyond max({100 * MIN_OUTLIER:.0f} %, {MAD_FACTOR:.0f} x spread) from the fit).")
        return
    print(f"Outliers (beyond max({100 * MIN_OUTLIER:.0f} %, {MAD_FACTOR:.0f} x spread) from the fit):")
    for key, n, ld, t, d in outliers:
        print(f"  {key:20s} n = {n:6d}  ld = {ld} ({ld % 512:3d})  {t:9.3f} s  {100 * d:+6.1f} %")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("run", help="run the sweep")
    p.add_argument("--benchmark", required=True, help="path of benchmark_solver")
    p.add_argument("--mpiexec", default="mpiexec")
    p.add_argument("--np", type=int, default=4, help="processes (default 4)")
    p.add_argument("--threads", type=int, default=2, help="OpenMP threads per process (default 2)")
    p.add_argument("--first", type=int, required=True)
    p.add_argument("--last", type=int, required=True)
    p.add_argument("--step", type=int, default=8)
    p.add_argument("--log", required=True, help="log file (appended to)")
    p.add_argument("extra", nargs="*", help="further arguments of benchmark_solver, after --")
    p = sub.add_parser("analyse", help="analyse a log")
    p.add_argument("log")
    args = parser.parse_args()
    if args.command == "run":
        run(args)
    else:
        analyse(args)


if __name__ == "__main__":
    main()
