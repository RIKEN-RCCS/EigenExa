#!/usr/bin/env python3
"""S13b: the crossover of the two methods for T at small n.

For the documentation of the choice (optimisation.md, S13b; Q36: BI2 is the
default, the D&C the user's choice, no automatic switch): both methods on
the same matrices, n = 1000 .. 10000, the test matrix and five spectra
(benchmark_solver --spectrum):
    cluster_1e-10, rank_5   the D&C deflates much, BI2 takes its cheap path
                            (separated eigenvalues; rank_5 splits T)
    cluster_1e-14           a tenth of the vectors on BI2's 212-bit path
    double                  every vector a pair of BI2's block path
    degenerate              BI2's worst case: every vector on the 212-bit
                            path, while the D&C deflates almost everything
The plan's shorter sweep (about 20 minutes): --matrices test cluster_1e-10 rank_5.

    run      calls benchmark_solver for every n, matrix and method (in this
             order, so that both methods of a pair run close in time) and
             appends the output to a log; a log that already has a run is
             continued after it (a sweep can be stopped and resumed); a
             failed accuracy check does not stop it (analyse marks the run)
    analyse  one table per matrix: the times of both methods (total and
             the stage of T), their ratio, accuracy, peak memory and BI2's
             paths; then the crossover: the smallest n from which BI2 is
             faster at every larger n of the sweep

Not part of the library; stdlib only. Example (Varuna, pinned as in N2):

    I_MPI_PIN_CELL=core KMP_AFFINITY=compact,0,1 python3 crossover.py run \\
        --benchmark ./build-ilp64/benchmarks/benchmark_solver --np 4 --threads 2 --log crossover.log
    python3 crossover.py analyse crossover.log
"""

import argparse
import os
import re
import subprocess
import sys

MATRICES = ["test", "cluster_1e-10", "rank_5", "cluster_1e-14", "double", "degenerate"]
METHODS = ["dc", "bi2"]

# Below this n every solve is repeated (the time is the fastest repeat): the solves take well under a second there.
REPEAT_BELOW = 5000
REPEATS = 3

# benchmark_solver's tolerance of the residual and the orthogonality (--check).
CHECK_TOLERANCE = 1e-12


def runs_wanted(args):
    for n in range(args.first, args.last + 1, args.step):
        for matrix in args.matrices:
            for method in METHODS:
                yield n, matrix, method


def done_runs(path):
    """The (n, matrix, method) of the RESULT lines already in the log."""
    done = set()
    if os.path.exists(path):
        for result in parse(path):
            done.add((result["n"], result["matrix"], result["penta_eigensolver"]))
    return done


def run(args):
    if args.step <= 0 or args.last < args.first:
        sys.exit("crossover: need first <= last and step > 0")
    env = dict(os.environ, OMP_NUM_THREADS=str(args.threads))
    done = done_runs(args.log)
    todo = [r for r in runs_wanted(args) if r not in done]
    with open(args.log, "a") as log:
        for i, (n, matrix, method) in enumerate(todo):
            command = [args.mpiexec, "-n", str(args.np), args.benchmark, "--n", str(n), "--log-timings",
                       "--penta-eigensolver", method, "--check", "--check-samples", "16"]
            if matrix != "test":
                command += ["--spectrum", matrix]
            if n < REPEAT_BELOW:
                command += ["--repeat", str(REPEATS)]
            command += args.extra
            result = subprocess.run(command, env=env, capture_output=True, text=True)
            log.write(f"### n={n} matrix={matrix} method={method} exit={result.returncode} "
                      f"command={' '.join(command)}\n")
            log.write(result.stdout)
            if result.stderr:
                log.write(result.stderr)
            log.flush()
            line = next((l for l in result.stdout.splitlines() if l.startswith("RESULT ")), None)
            total = re.search(r" time=([0-9.eE+-]+)", line).group(1) if line else "failed"
            print(f"[{i + 1}/{len(todo)}] n = {n} {matrix} {method}: {total} s", flush=True)
            if line is None:
                print(result.stdout[-2000:], result.stderr[-2000:], sep="\n", file=sys.stderr)
                sys.exit(f"crossover: the benchmark failed at n = {n}, {matrix}, {method}")
            if result.returncode != 0:
                # A failed accuracy check: the times still count; analyse marks the run.
                print(f"    the accuracy check failed (exit code {result.returncode}); see the log", flush=True)


def parse(path):
    """The RESULT lines as dicts (numbers converted), with BI2's paths from the INFO lines of the same run
    (Log writes to stderr, which the log holds after stdout). Logs from before the rename (B&II, bii) are read
    under the new names."""
    results = []
    with open(path) as log:
        runs = log.read().split("\n### ")
    for text in runs:
        paths = {}
        info = re.search(r"INFO: (?:BI2|B&II) n = \d+: (.*)", text)
        if info:
            for key, pattern in [("bits212", r"212-bit path (\d+) vectors"),
                                 ("net", r"safety net \d+ sub-groups \((\d+) vectors"),
                                 ("block", r"block path \d+ groups \((\d+) vectors")]:
                found = re.search(pattern, info.group(1))
                paths[key] = int(found.group(1)) if found else 0
        for line in text.splitlines():
            if line.startswith("RESULT ") and " dryrun " not in line:
                result = {}
                for field in line.split()[1:]:
                    key, _, value = field.partition("=")
                    key, value = re.sub(r"^bii_", "bi2_", key), "bi2" if value == "bii" else value
                    try:
                        result[key] = int(value)
                    except ValueError:
                        try:
                            result[key] = float(value)
                        except ValueError:
                            result[key] = value
                result.update(paths)
                results.append(result)
    return results


def analyse(args):
    results = parse(args.log)
    if not results:
        sys.exit("crossover: no RESULT lines in " + args.log)
    by = {(r["n"], r["matrix"], r["penta_eigensolver"]): r for r in results}
    first = results[0]
    print(f"p = {first['p']} (grid {first['grid']}), {first['threads']} thread(s); times in seconds, "
          f"the fastest of {REPEATS} below n = {REPEAT_BELOW}")
    for matrix in [m for m in MATRICES if any(k[1] == m for k in by)] + \
            sorted({k[1] for k in by} - set(MATRICES)):
        ns = sorted({k[0] for k in by if k[1] == matrix and (k[0], matrix, "dc") in by
                     and (k[0], matrix, "bi2") in by})
        if not ns:
            continue
        print(f"\n{matrix}")
        print(f"{'n':>6} {'D&C':>8} {'BI2':>8} {'ratio':>6} | {'T D&C':>7} {'T BI2':>7} {'ratio':>6} | "
              f"{'orth D&C':>9} {'orth BI2':>9} {'ev err D&C':>10} {'ev err BI2':>11} | "
              f"{'MiB D&C':>8} {'MiB BI2':>8} | {'212-bit':>7} {'net':>5} {'block':>5}")
        for n in ns:
            dc = by[(n, matrix, "dc")]
            bi2 = by[(n, matrix, "bi2")]
            mark = "  check FAILED: " + ", ".join(
                name for name, r in (("D&C", dc), ("BI2", bi2))
                if max(r["residual"], r["orthogonality"]) > CHECK_TOLERANCE) if any(
                max(r["residual"], r["orthogonality"]) > CHECK_TOLERANCE for r in (dc, bi2)) else ""
            error = lambda r: f"{r['eigenvalue_error']:.1e}" if "eigenvalue_error" in r else "-"
            print(f"{n:>6} {dc['time']:>8.3f} {bi2['time']:>8.3f} {bi2['time'] / dc['time']:>6.2f} | "
                  f"{dc['penta_eigenproblem']:>7.3f} {bi2['penta_eigenproblem']:>7.3f} "
                  f"{bi2['penta_eigenproblem'] / dc['penta_eigenproblem']:>6.2f} | "
                  f"{dc['orthogonality']:>9.1e} {bi2['orthogonality']:>9.1e} {error(dc):>10} {error(bi2):>11} | "
                  f"{dc['peak_rss_mib']:>8.1f} {bi2['peak_rss_mib']:>8.1f} | "
                  f"{bi2.get('bits212', 0):>7} {bi2.get('net', 0):>5} {bi2.get('block', 0):>5}{mark}")
        faster = [by[(n, matrix, "bi2")]["time"] < by[(n, matrix, "dc")]["time"] for n in ns]
        crossover = None
        for i in range(len(ns) - 1, -1, -1):
            if not faster[i]:
                break
            crossover = ns[i]
        if crossover is None:
            print(f"crossover: BI2 is not faster at the largest n = {ns[-1]}")
        elif crossover == ns[0]:
            print(f"crossover: BI2 is faster at every n of the sweep (from {ns[0]})")
        else:
            print(f"crossover: BI2 is faster from n = {crossover} on")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    runner = commands.add_parser("run")
    runner.add_argument("--benchmark", required=True)
    runner.add_argument("--mpiexec", default="mpirun")
    runner.add_argument("--np", type=int, default=4)
    runner.add_argument("--threads", type=int, default=2)
    runner.add_argument("--first", type=int, default=1000)
    runner.add_argument("--last", type=int, default=10000)
    runner.add_argument("--step", type=int, default=1000)
    runner.add_argument("--matrices", nargs="+", default=MATRICES,
                        help="test (the test matrix) or --spectrum keys of benchmark_solver")
    runner.add_argument("--log", required=True)
    runner.add_argument("extra", nargs="*", help="after --: more options of benchmark_solver")
    analyser = commands.add_parser("analyse")
    analyser.add_argument("log")
    args = parser.parse_args()
    if args.command == "run":
        run(args)
    else:
        analyse(args)


if __name__ == "__main__":
    main()
