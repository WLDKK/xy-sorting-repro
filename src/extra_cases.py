"""Reproduce the axis comparison, half-budget sample variation, and rare equality."""
import argparse
import hashlib
import json
import os
import shutil
import subprocess
from collections import Counter
from math import isqrt
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory

from benchmarks import data_for
from experiments import oracle, shared_batch
from learn_equal_sums import solve
from support_merge_catalog import sort_sums
from tables import read_json, read_lines

SRC = Path(__file__).resolve().parent
REF_SEEDS = range(20)


def save_json(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n")


def half_budget(raw):
    """Use the same data and budget as Table 3. Only the solver seed varies."""
    with TemporaryDirectory() as work, (raw / "half_budget_seeds.jsonl").open("w", encoding="utf-8", newline="\n") as log:
        for seed in REF_SEEDS:
            modes = {r["mode"]: r for r in shared_batch(Path(work), seed)}
            direct, kernel = modes["direct"], modes["kernel"]
            for key in ("sha256", "checked", "inputs", "draws", "S"):
                assert kernel[key] == direct[key]
            record = dict(data_seed=2013, solver_seed=seed, N=kernel["inputs"], S=kernel["S"],
                          draws=kernel["draws"], sample_sha256=kernel["sha256"],
                          direct_removed=direct["removed"], kernel_removed=kernel["removed"],
                          rational_removed=modes["rational"]["removed"],
                          root_differences=kernel["root_differences"], checked=kernel["checked"])
            assert (record["N"], record["S"], record["draws"], record["checked"]) == (12544, 6648, 672, 12544)
            log.write(json.dumps(record, separators=(",", ":")) + "\n")


def rare_trial(seed):
    n = 64
    L = 4 * n * n
    x = [*range(n - 1), L]
    y = [*range(n - 1), L + n - 2]
    # These are the only two entries shared by the two mixed sum intervals.
    target = {(n - 1) * n + n - 2, n - 1}
    rounds = []

    def trace(active, draws, rows, remaining, counters, event):
        hits = sum({z, w} == target for z, w in draws)
        rounds.append(dict(before=len(active), after=remaining, draws=len(draws),
                           distinct_equations=len(rows), target_draws=hits, status=event))

    out, counts, _ = solve(x, y, seed=seed, ledger=True, trace=trace)
    assert out == oracle(x, y)
    assert counts["distinct_output_values"] == 4 * n - 5
    assert len(rounds) == 3
    assert all(r["draws"] == 6 * (2*n) and 4*n-5 <= r["after"] <= r["before"] for r in rounds)
    return dict(n=n, L=L, solver_seed=seed, S=4*n-5, checked=len(out),
                target_cells=[divmod(e, n) for e in sorted(target)], rounds=rounds)


def rare_witness(raw):
    example = rare_trial(55)
    assert [r["after"] for r in example["rounds"]] == [252, 251, 251]
    assert [r["target_draws"] for r in example["rounds"]] == [0, 4, 0]
    save_json(raw / "rare_rounds.json", example)
    with (raw / "rare_seed_trials.jsonl").open("w", encoding="utf-8", newline="\n") as stream:
        for seed in REF_SEEDS:
            stream.write(json.dumps(rare_trial(seed), separators=(",", ":")) + "\n")


def verify_transposed_order(x, y):
    """Restore original-index tie order by stable rank buckets after exchanging the axes."""
    swapped, _ = sort_sums(y, x)
    ranks = [0] * len(swapped)
    buckets = []
    previous = None
    for value, j, i in swapped:
        if value != previous:
            buckets.append([])
            previous = value
        ranks[i * len(y) + j] = len(buckets) - 1
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            buckets[ranks[i * len(y) + j]].append((a + b, i, j))
    assert [item for bucket in buckets for item in bucket] == oracle(x, y)


def count_levels(binary, x, y):
    data = data_for(x, y)
    record = json.loads(subprocess.check_output([str(binary), "--levels"], input=data))
    assert record["reads"] == sum(record["levels"][:-1])
    assert record["S"] == record["levels"][-1]
    return dict(**record, input_sha256=hashlib.sha256(data).hexdigest())


def axis_examples(raw):
    compiler = shutil.which(os.environ.get("CXX", "g++"))
    if compiler is None:
        raise RuntimeError("Set CXX to a C++17 GCC or Clang compiler.")
    records = []
    with TemporaryDirectory() as tmp:
        binary = Path(tmp) / ("levels.exe" if os.name == "nt" else "levels")
        subprocess.run([compiler, "-std=c++17", "-O2", "-DNDEBUG", str(SRC / "pair_sum_benchmark.cpp"),
                        "-o", str(binary)], check=True)
        for n in (256, 1024, 4096):
            g = isqrt(n)
            x, y = list(range(n)), [g*j for j in range(n)]
            original, transposed = count_levels(binary, x, y), count_levels(binary, y, x)
            assert original["S"] == transposed["S"] == n + g*(n - 1)
            assert original["levels"][:g.bit_length()] == [n*n] * g.bit_length()
            block_sizes = [1 << j for j in range(n.bit_length())]
            assert transposed["levels"] == [n//b * (n + g*(b - 1)) for b in block_sizes]
            records.append(dict(family="original", n=n, g=g, x_rows=original, y_rows=transposed))
        for m in (16, 64, 256, 1024):
            g, L = isqrt(m), 4*m*m
            axis = [*range(m), *(L + g*j for j in range(m))]
            result = count_levels(binary, axis, axis)
            assert result["S"] == 5*m - 2 + g*(m - 1)
            assert all(count >= m*m for count in result["levels"][:g.bit_length()])
            records.append(dict(family="symmetric", n=2*m, m=m, g=g, L=L, either_axis=result))
    for n in (4, 16, 64):
        verify_transposed_order(list(range(n)), [isqrt(n)*j for j in range(n)])
    verify_transposed_order([0, 0, 2, 4], [0, 2, 2, 4])
    save_json(raw / "axis_levels.json", records)


def run(raw, include_cpp=True):
    raw.mkdir(parents=True, exist_ok=True)
    half_budget(raw)
    rare_witness(raw)
    if include_cpp:
        axis_examples(raw)


def summarize(raw, output):
    checks = read_lines(raw / "half_budget_seeds.jsonl")
    assert [r["solver_seed"] for r in checks] == list(REF_SEEDS)
    shares = [100*r["kernel_removed"]/(r["N"] - r["S"]) for r in checks]
    rare = read_json(raw / "rare_rounds.json")
    summary = dict(half_budget=dict(data_seed=2013, draws=672, samples=len(shares),
                   denominator="N-S", min_percent=min(shares), median_percent=median(shares),
                   max_percent=max(shares)), rare_survivors=[rare["checked"]] + [r["after"] for r in rare["rounds"]])
    trials = read_lines(raw / "rare_seed_trials.jsonl")
    assert [row["solver_seed"] for row in trials] == list(REF_SEEDS)
    first = Counter(row["rounds"][0]["after"] for row in trials)
    by_round = [sum(row["rounds"][i]["after"] == row["S"] for row in trials) for i in range(3)]
    summary["rare_seed_trials"] = dict(trials=len(trials), first_round_counts=dict(sorted(first.items())),
                                       reached_support_by_round=by_round)
    if (raw / "axis_levels.json").is_file():
        summary["original_example_reads_per_output"] = [
            dict(n=r["n"], x_rows=r["x_rows"]["reads"]/r["n"]**2, y_rows=r["y_rows"]["reads"]/r["n"]**2)
            for r in read_json(raw / "axis_levels.json") if r["family"] == "original"]
    output.parent.mkdir(parents=True, exist_ok=True)
    save_json(output, summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path, help="Output directory for the new raw observations")
    parser.add_argument("--python-only", action="store_true", help="Skip the C++ merge-level counts")
    options = parser.parse_args()
    if not __debug__:
        parser.error("Run without -O to keep output checks enabled.")
    run(options.out, include_cpp=not options.python_only)
    summarize(options.out, options.out / "extra_summary.json")
