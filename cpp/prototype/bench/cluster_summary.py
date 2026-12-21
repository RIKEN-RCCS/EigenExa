#!/usr/bin/env python3
"""Tables of benchmark_solver runs on a cluster (optimisation.md, S13c and S13d).

Reads the output files of the runs (one run per file, as the job scripts
write them: an optional header line "S13c NAME: N node(s), ...", the
--dryrun summary, the run's own summary, and its INFO lines, also from the
.err file beside a .out file) and prints

    times    per run: the total and the stages, the reduction's v := A u
             rate against the triad bandwidth of the same run
             (--bandwidth), the communication's share of the reduction,
             the back-transformation's rate, and the reduction and the
             back-transformation normalised to cores x seconds / n^3
             (constant under perfect scaling)
    memory   peak RSS against --dryrun's estimate, residual and
             orthogonality, and with BI2 its parts and paths

Not part of the library; stdlib only. Usage:

    python3 cluster_summary.py C1a_*.out C1b_*.out ...
"""

import re
import sys


def numbers(line):
    """The key=value fields of a RESULT line, numbers converted (BI2's fields of logs from before the rename,
    bii and bii_*, under their new names)."""
    fields = {}
    for field in line.split()[1:]:
        key, _, value = field.partition("=")
        key, value = re.sub(r"^bii_", "bi2_", key), "bi2" if value == "bii" else value
        for convert in (int, float):
            try:
                fields[key] = convert(value)
                break
            except ValueError:
                pass
        else:
            fields[key] = value
    return fields


def parse(path):
    run = {"file": path, "name": path.rsplit("/", 1)[-1].split("_")[0], "nodes": None}
    with open(path) as log:
        text = log.read()
    # The INFO lines (BI2's paths) go to stderr: the job's .err file beside the .out, if there is one.
    if path.endswith(".out"):
        try:
            with open(path[:-4] + ".err") as err:
                text += "\n" + err.read()
        except OSError:
            pass
    header = re.search(r"^S13\w (\S+): (\d+) node", text, re.M)
    if header:
        run["name"], run["nodes"] = header.group(1), int(header.group(2))
    for line in text.splitlines():
        if line.startswith("RESULT dryrun "):
            run["dryrun"] = numbers(line)
        elif line.startswith("RESULT "):
            run["result"] = numbers(line)
    info = re.search(r"INFO: (?:BI2|B&II) n = \d+: (.*)", text)
    if info:
        for key, pattern in [("bits212", r"212-bit path (\d+) vectors"),
                             ("net", r"safety net \d+ sub-groups \((\d+) vectors"),
                             ("block", r"block path \d+ groups \((\d+) vectors")]:
            found = re.search(pattern, info.group(1))
            run[key] = int(found.group(1)) if found else 0
    run["failed"] = "result" not in run
    return run


def label(r):
    """What distinguishes the run: method, matrix and the options that differ from the defaults."""
    parts = [r["penta_eigensolver"]]
    if r.get("matrix", "test") != "test":
        parts.append(r["matrix"])
    if r.get("order", "C") != "C":
        parts.append("order " + r["order"])
    return " ".join(parts)


def main():
    runs = [parse(path) for path in sys.argv[1:]]
    if not runs:
        sys.exit(__doc__)
    for run in runs:
        if run["failed"]:
            print(f"{run['name']}: no summary in {run['file']} (failed or killed; see its .err)")
    done = [run for run in runs if not run["failed"]]
    done.sort(key=lambda run: run["name"])

    print("\ntimes (s); rates of all processes together")
    print(f"{'run':<5} {'nodes':>5} {'p x t':>8} {'n':>7} {'what':<18} {'mf':>3} {'mb':>4} | {'total':>8} "
          f"{'reduct.':>8} {'T':>7} {'BT':>8} | {'mult GB/s':>9} {'triad':>7} {'%':>4} {'comm %':>6} "
          f"{'BT GF/s':>8} | {'red':>6} {'BT':>6}  core*s/n^3 x 1e12")
    for run in done:
        r = run["result"]
        dry = run.get("dryrun", {})  # the block sizes are in --dryrun's summary only
        cores = r["p"] * r["threads"]
        scale = cores / r["n"] ** 3 * 1e12
        triad = r.get("bandwidth_gbs")
        share = f"{100 * r['red_multiply_gbs'] / triad:4.0f}" if triad else "   -"
        comm = 100 * r.get("red_comm", 0.0) / r["reduction"] if r["reduction"] else 0.0
        print(f"{run['name']:<5} {run['nodes'] or '-':>5} {r['p']:>4} x {r['threads']:<2} {r['n']:>7} "
              f"{label(r):<18} {dry.get('mf', '-'):>3} {dry.get('mb', '-'):>4} | {r['time']:>8.1f} "
              f"{r['reduction']:>8.1f} {r['penta_eigenproblem']:>7.1f} {r['backtransform']:>8.1f} | "
              f"{r.get('red_multiply_gbs', 0):>9.1f} {triad or 0:>7.1f} {share} {comm:>6.1f} "
              f"{r.get('bt_gflops', 0):>8.1f} | {r['reduction'] * scale:>6.2f} {r['backtransform'] * scale:>6.2f}")

    print("\nmemory (MiB per process), accuracy, BI2's parts (s) and paths (vectors)")
    print(f"{'run':<5} {'what':<18} | {'RSS':>7} {'dryrun':>7} {'ratio':>5} | {'residual':>9} {'orth':>9} | "
          f"{'bisect':>7} {'group':>7} {'vectors':>7} {'exch.':>7} {'order':>7} | {'212-bit':>7} {'net':>5} "
          f"{'block':>6}")
    for run in done:
        r = run["result"]
        estimate = run.get("dryrun", {}).get("peak_mib")
        ratio = f"{r['peak_rss_mib'] / estimate:5.2f}" if estimate else "    -"
        parts = " ".join(f"{r.get('bi2_' + part, 0):>7.1f}"
                         for part in ("bisection", "grouping", "vectors", "exchange", "order"))
        if r["penta_eigensolver"] != "bi2":
            parts = " ".join(f"{'-':>7}" for _ in range(5))
        paths = (f"{run.get('bits212', 0):>7} {run.get('net', 0):>5} {run.get('block', 0):>6}"
                 if r["penta_eigensolver"] == "bi2" else f"{'-':>7} {'-':>5} {'-':>6}")
        print(f"{run['name']:<5} {label(r):<18} | {r['peak_rss_mib']:>7.0f} {estimate or 0:>7.0f} {ratio} | "
              f"{r.get('residual', float('nan')):>9.1e} {r.get('orthogonality', float('nan')):>9.1e} | "
              f"{parts} | {paths}")


if __name__ == "__main__":
    main()
