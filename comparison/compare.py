"""Compare two C++ field kernels with the same inputs, seeds and complete output."""
import argparse
from collections import Counter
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

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SRC = ROOT / "src"
sys.path.insert(0, str(SRC))
from benchmarks import data_for
from families import two_scales
from kernel_cpp_experiment import FLAGS, SIZES, check_implementations
from large_profile import processor

SEEDS = (55, 1729, 20261128)
TRACE = ("checked", "S", "matrix_vector_calls", "sparse_row_visits", "fallbacks",
         "survivors", "training_rows", "fields")

def run_case(exe, data, seed):
    # --case times policy T first and the heap second inside each executable.
    return json.loads(subprocess.check_output([str(exe), "--case", str(seed), "0", "8", "-1"],
                                              input=data, timeout=180))

def verify_pair(pair, digest):
    n = pair["n"]
    if pair["input_sha256"] != digest or sorted(pair["order"]) != ["baseline", "optimized"]:
        raise ValueError(f"Unexpected input or variant order for n={n}")
    old, new = pair["baseline"], pair["optimized"]
    if any(old[key] != new[key] for key in TRACE):
        raise ValueError(f"Different output or trajectory for n={n}, seed={pair['seed']}")
    for run in (old, new):
        if (run["seed"] != pair["seed"] or run["checked"] != n*n or run["heap_first"]
                or not 0 < run["field_ns"] <= run["kernel_ns"] or run["heap_ns"] <= 0):
            raise ValueError(f"Incomplete or incompatible run for n={n}, seed={pair['seed']}")

def summaries(log):
    by_size = {}
    with Path(log).open(encoding="utf8") as stream:
        for line in stream:
            pair = json.loads(line)
            by_size.setdefault(pair["n"], []).append(pair)
    result = []
    for n, pairs in sorted(by_size.items()):
        digest = sha256(data_for(*two_scales(n, 9369, True))).hexdigest()
        for pair in pairs:
            verify_pair(pair, digest)
        repeats = sorted({p["repeat"] for p in pairs})
        observed = Counter((p["seed"], p["repeat"]) for p in pairs)
        if observed != Counter((seed, r) for seed in SEEDS for r in repeats):
            raise ValueError(f"Incomplete or repeated seed/repetition pairs for n={n}")
        for p in pairs:
            baseline_first = (p["repeat"] - 1 + SEEDS.index(p["seed"])) % 2 == 0
            if (p["order"][0] == "baseline") != baseline_first:
                raise ValueError("Variant order differs from the paired schedule")
        ratios = [p["baseline"]["kernel_ns"] / p["optimized"]["kernel_ns"] for p in pairs]
        def ms(variant, key):
            return median(p[variant][key] for p in pairs) / 1e6
        base, opt = ms("baseline", "kernel_ns"), ms("optimized", "kernel_ns")
        result.append(dict(n=n, pairs=len(pairs), baseline_kernel_ms=base, optimized_kernel_ms=opt,
                           baseline_field_ms=ms("baseline", "field_ns"),
                           optimized_field_ms=ms("optimized", "field_ns"), optimized_heap_ms=ms("optimized", "heap_ns"),
                           median_paired_speedup=median(ratios), min_paired_speedup=min(ratios),
                           max_paired_speedup=max(ratios), total_time_reduction_percent=100*(1-opt/base)))
    if not result:
        raise ValueError("No paired timing records")
    return result

def write_summary(log, dest):
    data = summaries(log)
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(data, indent=2) + "\n", encoding="utf8")
    return data

def run(out, sizes=SIZES, repeats=2):
    if repeats < 1 or not sizes or len(set(sizes)) != len(sizes) or any(n < 2 or n > 4096 or n % 2 for n in sizes):
        raise ValueError("Choose distinct even sizes from 2 to 4096 and a positive repetition count.")
    compiler = shutil.which(os.environ.get("CXX", "g++"))
    if not compiler:
        raise RuntimeError("A C++17 GCC- or Clang-compatible compiler is required.")
    out = Path(out).resolve()
    if out in (ROOT / "raw", HERE / "raw"):
        raise ValueError("Choose an output directory separate from the published logs.")
    out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out) as tmp:
        work = Path(tmp)
        baseline = work / "baseline"
        baseline.mkdir()
        for name in ("kernel_benchmark.cpp", "pair_sum_benchmark.cpp", "tagged_output.hpp"):
            shutil.copy2(SRC / name, baseline / name)
        shutil.copy2(HERE / "legacy-src/kernel_field.hpp", baseline / "kernel_field.hpp")
        paths = {"baseline": baseline, "optimized": SRC}
        exes, smoke = {}, {}
        for label, path in paths.items():
            exe = work / (label + "-bench" + (".exe" if os.name == "nt" else ""))
            subprocess.run([compiler, *FLAGS, str(path / "kernel_benchmark.cpp"), str(path / "pair_sum_benchmark.cpp"),
                            "-o", str(exe)], check=True)
            exes[label] = exe
            smoke[label] = check_implementations(exe)
        meta = dict(platform=platform.platform(), processor=processor(), flags=FLAGS,
                    compiler=subprocess.check_output([compiler, "--version"], text=True).splitlines()[0],
                    family="two_scales", data_seed=9369, solver_seeds=SEEDS, sizes=sizes,
                    repeats_per_seed=repeats, warmup_per_size_and_variant=1, smoke=smoke,
                    kernel_header_sha256={v: sha256((p / "kernel_field.hpp").read_bytes()).hexdigest() for v,p in paths.items()})
        (work / "kernel_ab_environment.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf8")
        log = work / "kernel_ab_pairs.jsonl"
        with log.open("w", encoding="utf8", newline="\n") as stream:
            for n in sizes:
                data = data_for(*two_scales(n, 9369, True))
                digest = sha256(data).hexdigest()
                for exe in exes.values():
                    run_case(exe, data, SEEDS[0])
                for r in range(repeats):
                    for index, seed in enumerate(SEEDS):
                        order = ("baseline", "optimized") if (index+r) % 2 == 0 else ("optimized", "baseline")
                        runs = {v: run_case(exes[v], data, seed) for v in order}
                        pair = dict(n=n, input_sha256=digest, seed=seed, repeat=r+1, order=order, **runs)
                        verify_pair(pair, digest)
                        stream.write(json.dumps(pair, separators=(",", ":")) + "\n")
                print(f"Verified {len(SEEDS)*repeats} kernel-variant pairs at n={n}.", flush=True)
        write_summary(log, work / "kernel_ab_summary.json")
        for name in ("kernel_ab_pairs.jsonl", "kernel_ab_environment.json", "kernel_ab_summary.json"):
            (work / name).replace(out / name)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "results/kernel_ab")
    parser.add_argument("--sizes", type=int, nargs="+", default=SIZES)
    parser.add_argument("--repeats", type=int, default=2)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run without -O to enable the reference checks.")
    run(args.out, args.sizes, args.repeats)
