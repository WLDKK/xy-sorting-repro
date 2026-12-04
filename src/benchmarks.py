"""Same-input, same-output C++ comparison for the manuscript's balanced row merge."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
from random import Random
import shutil
from statistics import median
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
SOURCE_DIR = ROOT
from families import linear_support, two_scales

SEED = 9369
SIZES = (2048, 4096)
FAMILIES = ("linear", "outliers", "scales", "distinct")
METHODS = ("tree", "root_heap", "sort_all")


def instance(n, family):
    if family == "scales":
        return two_scales(n, SEED, True)
    if family == "distinct":
        return list(range(n)), [j*n for j in range(n)]
    outliers = n // (n.bit_length()-1) if family == "outliers" else 0
    return linear_support(n, SEED, outliers)


def data_for(x, y):
    return (f"{len(x)}\n" + " ".join(map(str,x)) + "\n" +
            " ".join(map(str,y)) + "\n").encode("ascii")


def check_record(record, n):
    if record["checked"] != n*n or not (1 <= record["S"] <= n*n):
        raise ValueError("Output length or support count mismatch")
    for name in METHODS:
        times = record[name+"_ns"]
        if len(times) != 12 or min(times) < 0:
            raise ValueError("Incomplete timings")


def run(destination, small_only=False, levels_only=False):
    compiler = shutil.which(os.environ.get("CXX", "g++"))
    if compiler is None:
        raise RuntimeError("Set CXX to a GCC- or Clang-compatible C++17 compiler.")
    version = subprocess.check_output([compiler, "--version"], text=True).splitlines()[0]
    flags = ["-O2", "-std=c++17", "-DNDEBUG"]
    with TemporaryDirectory() as temp:
        build = Path(temp)
        binary = build / ("compare.exe" if os.name == "nt" else "compare")
        subprocess.run([compiler, *flags, str(ROOT/"pair_sum_benchmark.cpp"),
                        "-o", str(binary)], check=True)
        for x,y in (([1],[2]), ([-3,-3,0,8], [-2,0,0,5]), ([0]*10,[0]*10)):
            record = json.loads(subprocess.check_output([str(binary)], input=data_for(x,y)))
            check_record(record, len(x))
            if record["S"] != len({a+b for a in x for b in y}):
                raise ValueError("Small exhaustive reference failed")
            levels=json.loads(subprocess.check_output([str(binary),"--levels"],input=data_for(x,y)))
            if levels["S"] != record["S"]:
                raise ValueError("Layer counts disagree with tagged output")
        if small_only:
            print("Three exhaustive smoke tests passed.")
            return
        destination.parent.mkdir(parents=True, exist_ok=True)
        with (destination.parent/"row_levels.jsonl").open("w",encoding="utf-8") as log:
            for family in ("linear","scales"):
                n=4096
                data=data_for(*instance(n,family))
                counts=json.loads(subprocess.check_output([str(binary),"--levels"],input=data))
                levels=counts["levels"]
                if len(levels)!=n.bit_length() or levels[0]!=n*n or sum(levels[:-1])!=counts["reads"]:
                    raise ValueError("Inconsistent merge-level counts")
                counts.update(n=n,family=family,data_seed=SEED,input_sha256=sha256(data).hexdigest())
                log.write(json.dumps(counts,separators=(",",":"))+"\n")
        if levels_only:
            return
        case_order = [(n,f) for n in SIZES for f in FAMILIES]
        Random(1130).shuffle(case_order)
        with destination.open("w",encoding="utf-8") as out:
            for n, family in case_order:
                data = data_for(*instance(n,family))
                print(f"Running {family} n={n}",flush=True)
                record = json.loads(subprocess.check_output([str(binary)],input=data))
                check_record(record, n)
                record.update(n=n, family=family, data_seed=None if family=="distinct" else SEED,
                              input_sha256=sha256(data).hexdigest(), compiler=version, flags=flags,
                              processor=platform.processor(), platform=platform.platform(),
                              repetitions=12, warmup_per_method=1, method_order="all six permutations, twice")
                out.write(json.dumps(record,separators=(",",":"))+"\n")
                out.flush()
                ratios = [median(record[m+"_ns"])/median(record["tree_ns"]) for m in METHODS[1:]]
                print(f"Done {family} {n}: {ratios[0]:.3f}, {ratios[1]:.3f}",flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT/"rerun/external_cpp.jsonl")
    parser.add_argument("--smoke", action="store_true")
    parser.add_argument("--levels-only", action="store_true")
    args = parser.parse_args()
    run(args.output, args.smoke, args.levels_only)
