"""Paired full-output timings on the eight integer instances from Table 2(b)."""
import argparse
from collections import Counter
import csv
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import shutil
from statistics import median
import subprocess
import sys
from tempfile import TemporaryDirectory

from benchmarks import data_for, instance
from tables import read_lines

SRC = Path(__file__).resolve().parent
ROOT = SRC.parent
BASES = ("tree", "root_heap", "sort_all", "radix")
SOURCE_FILES = ("pair_sum_benchmark.cpp", "tagged_output.hpp", "integer_baselines.hpp")
CASES = {(family, n) for family in ("linear", "outliers", "scales", "distinct")
         for n in (2048, 4096)}


def check_schedule(runs, methods):
    positions = Counter()
    neighbors = Counter()
    samples = {m: [] for m in methods}
    if len(runs) != 20:
        raise ValueError("Expected 20 timed rounds")
    for run in runs:
        order = [m for m, ns in run]
        if sorted(order) != sorted(methods):
            raise ValueError(f"Wrong methods in timed round: {order}")
        for pos, (m, ns) in enumerate(run):
            if not isinstance(ns, int) or ns < 0:
                raise ValueError(f"Invalid timing: {ns}")
            positions[m, pos] += 1
            samples[m].append(ns)
        neighbors.update(zip(order, order[1:]))
    m = len(methods)
    if (len(positions) != m*m or len(neighbors) != m*(m-1) or
            set(positions.values()) != {20//m} or set(neighbors.values()) != {20//m}):
        raise ValueError("Unbalanced execution positions or within-round predecessors")
    return samples


def invoke(binary, x, y, dense):
    mode = "--integer-dense" if dense else "--integer"
    data = data_for(x, y)
    result = json.loads(subprocess.check_output([str(binary), mode], input=data))
    if result["checked"] != len(x)*len(y):
        raise ValueError("Incorrect number of output triples")
    check_schedule(result["runs"], BASES + (("counting",) if dense else ()))
    return result, sha256(data).hexdigest()


def smoke(binary):
    edge = 1 << 63
    tests = [
        ([0], [0], True),
        ([-6, -6, -6], [2, 2, 2], True),
        ([-3, -3, 0, 2], [-2, -1, 0, 2], True),
        ([edge-4, edge-2], [0, 1], True),
        ([-edge, -edge+1], [0, 1], True),
        ([-edge, edge-1], [0, 0], False),
        ([0, 255, 256], [0, 0, 0], False),
        ([-65536, -1, 0], [0, 1, 1], False),
    ]
    for x, y, dense in tests:
        result, _ = invoke(binary, x, y, dense)
        if result["S"] != len({a+b for a in x for b in y}):
            raise ValueError("Small-input support mismatch")
    for value, addend in [(-edge, -1), (edge-1, 1)]:
        p = subprocess.run([str(binary), "--integer"], input=data_for([value], [addend]),
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if p.returncode == 0 or b"outside int64" not in p.stderr:
            raise ValueError("Did not reject overflowing signed sum")


def run(destination, small_only=False):
    compiler = shutil.which(os.environ.get("CXX", "g++"))
    if compiler is None:
        raise RuntimeError("Set CXX to a GCC- or Clang-compatible C++17 compiler")
    flags = ["-O2", "-std=c++17", "-DNDEBUG"]
    version = subprocess.check_output([compiler, "--version"], text=True).splitlines()[0]
    with TemporaryDirectory() as td:
        binary = Path(td) / ("compare.exe" if os.name == "nt" else "compare")
        subprocess.run([compiler, *flags, str(SRC/"pair_sum_benchmark.cpp"), "-o", str(binary)],
                       check=True)
        smoke(binary)
        if small_only:
            print("Passed boundary, tie-order and overflow checks.")
            return
        source_hashes = {name: sha256((SRC/name).read_bytes()).hexdigest() for name in SOURCE_FILES}
        archived = read_lines(ROOT/"raw/external_cpp.jsonl")
        if len(archived) != 8 or {(r["family"], r["n"]) for r in archived} != CASES:
            raise ValueError("Unexpected reference input manifest")
        destination.parent.mkdir(parents=True, exist_ok=True)
        # Publish complete logs only. Keep an older completed run intact on failure.
        with TemporaryDirectory(dir=destination.parent) as tmp:
            pending = Path(tmp)/destination.name
            with pending.open("w", encoding="utf-8", newline="\n") as out:
                for ref in archived:
                    family, n = ref["family"], ref["n"]
                    x, y = instance(n, family)
                    print(f"Measuring {family}-{n}", flush=True)
                    record, digest = invoke(binary, x, y, family == "linear")
                    if (record["checked"], record["S"], digest) != (ref["checked"], ref["S"], ref["input_sha256"]):
                        raise ValueError(f"Input or support mismatch for {family}-{n}")
                    low, high = x[0]+y[0], x[-1]+y[-1]
                    record.update(family=family, n=n, input_sha256=digest, data_seed=ref["data_seed"],
                                  min_sum=low, max_sum=high, radix_passes=((high-low).bit_length()+7)//8,
                                  compiler=version, flags=flags, processor=platform.processor(),
                                  platform=platform.platform(), python=sys.version.split()[0],
                                  warmup_per_method=1, repetitions=20, threads=1, source_sha256=source_hashes)
                    out.write(json.dumps(record, separators=(",", ":"))+"\n")
                    out.flush()
                    print(f"Checked {record['checked']} triples per run, S={record['S']}.", flush=True)
            pending.replace(destination)


def summarize(raw, destination):
    records = read_lines(raw)
    if len(records) != 8 or {(r["family"], r["n"]) for r in records} != CASES:
        raise ValueError("Eight different input/size combinations required")
    reference = {(r["family"], r["n"]): r for r in read_lines(ROOT/"raw/external_cpp.jsonl")}
    destination.parent.mkdir(parents=True, exist_ok=True)
    summaries = []
    for r in sorted(records, key=lambda t: (t["n"], t["family"])):
        ref = reference[r["family"], r["n"]]
        if any(r[k] != ref[k] for k in ("input_sha256", "data_seed", "S", "checked")):
            raise ValueError("Archived input or support mismatch")
        methods = BASES + (("counting",) if r["family"]=="linear" else ())
        samples = check_schedule(r["runs"], methods)
        tree = median(samples["tree"])
        for method in methods:
            times = samples[method]
            elapsed = median(times)
            if elapsed <= 0:
                raise ValueError("Nonpositive median time")
            summaries.append((r["family"], r["n"], r["S"], r["max_sum"]-r["min_sum"]+1,
                              method, len(times), f"{elapsed/1e6:.5f}", f"{tree/elapsed:.5f}"))
    with destination.open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(("family","n","support","sum_range","method","runs","median_ms","tree_time_over_method_time"))
        writer.writerows(summaries)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT/"results/integer/integer_baselines.jsonl")
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    run(args.output, args.smoke)
    if not args.smoke:
        summarize(args.output, args.output.with_suffix(".csv"))
