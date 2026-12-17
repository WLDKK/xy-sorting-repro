"""例 1 的两组输入。运行 python -B example1.py。"""
import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from math import ceil, isqrt, log2
from pathlib import Path
from random import Random
from statistics import median

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent))
from strict.strict_pairs import sort_indices

CASES = [("original", 64), ("original", 256),
         ("symmetric", 32), ("symmetric", 128), ("symmetric", 512)]
SEEDS = range(55, 64)


def example(family, n):
    if family == "original":
        g = isqrt(n)
        return range(n), [g*j for j in range(n)], n + g*(n-1)
    m = n // 2
    g = isqrt(m)
    axis = list(range(m)) + [4*m*m + g*j for j in range(m)]
    return axis, axis, 5*m - 2 + g*(m-1)


def check_grid(x, y, seed, c):
    """从数值构造‘顶点—和值’二分图，按连通分量独立核对森林边数。"""
    n = len(x)
    bits = ceil(log2(n) / 4)
    rng = Random(seed)
    marks = [rng.getrandbits(bits) == 0 for _ in range(2*n)]
    u, v = sum(marks[:n]), sum(marks[n:])
    assert c["T"] == 1 << bits and c["marked"] == u + v
    assert c["listed_cells"] == n*(u+v) - u*v
    # -1 为星点，0 到 2n-1 为两轴标签。和值用单元素元组表示，避免与标签重合。
    graph = {i: set() for i in range(2*n) if not marks[i]}
    graph[-1] = set()
    vertices = len(graph)
    for i, a in enumerate(x):
        for j, b in enumerate(y, n):
            if marks[i] or marks[j]:
                label = -1 if marks[i] and marks[j] else j if marks[i] else i
                graph[label].add((a+b,))
                graph.setdefault((a+b,), set()).add(label)
    components = 0
    while graph:
        components += 1
        stack = [next(iter(graph))]
        while stack:
            node = stack.pop()
            stack.extend(graph.pop(node, ()))
    assert c["forest_rows"] == vertices - components
    return u, v


def run(case):
    family, n, seed = case
    x, y, S = example(family, n)
    reference = sorted((a+b, i, j) for i, a in enumerate(x) for j, b in enumerate(y))
    assert S == len({s for s, _, _ in reference})
    queries = 0

    def less(i, j, k, l):
        nonlocal queries
        queries += 1
        assert 0 <= i < n and 0 <= j < n and 0 <= k < n and 0 <= l < n
        return x[i] + y[j] < x[k] + y[l]

    pairs, c = sort_indices(n, less, seed=seed, marking_power=4)
    assert len(pairs) == c["stable_tag_writes"] == n*n
    for pos, ((i, j), expected) in enumerate(zip(pairs, reference)):
        actual = (x[i] + y[j], i, j)
        assert actual == expected, (case, pos, actual, expected)
    u, v = check_grid(x, y, seed, c)
    assert c["independent_pair_draws"] == 2*n and c["constraints"] <= 4*n
    assert c["pair_comparisons"] == queries and c["distinct_output_values"] == S
    R, h = c["representatives"], c["field_draws"]
    assert S <= R <= n*n and 1 <= h <= 8
    assert not c["fallbacks"] or (R == n*n and h == 8)
    return dict(family=family, n=n, seed=seed, T=c["T"], marked_rows=u, marked_cols=v,
                listed_cells=c["listed_cells"], forest_rows=c["forest_rows"],
                draws=c["independent_pair_draws"], constraints=c["constraints"],
                S=S, R=R, excess=R-S, field_draws=h, fallbacks=c["fallbacks"],
                pair_comparisons=queries, checked=len(pairs))


def summary(rows, family, n):
    group = [r for r in rows if r["family"] == family and r["n"] == n]
    result = dict(family=family, n=n, runs=len(group), T=group[0]["T"], S=group[0]["S"])
    for key in ("listed_cells", "forest_rows", "R", "excess"):
        result[key + "_median"] = median(r[key] for r in group)
    result["R_min"] = min(r["R"] for r in group)
    result["R_max"] = max(r["R"] for r in group)
    result["R_eq_S"] = sum(r["R"] == r["S"] for r in group)
    for k in (1, 2):
        result[f"fields_{k}"] = sum(r["field_draws"] == k for r in group)
    result["fields_ge3"] = sum(r["field_draws"] >= 3 for r in group)
    result["fallbacks"] = sum(r["fallbacks"] for r in group)
    return result


def write_csv(name, rows):
    with (HERE / name).open("w", encoding="utf-8", newline="") as f:
        out = csv.DictWriter(f, fieldnames=rows[0])
        out.writeheader()
        out.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("请启用断言，勿使用 -O 或 -OO。")
    jobs = [(family, n, seed) for family, n in CASES for seed in SEEDS]
    with ProcessPoolExecutor(max_workers=3) as pool:
        records = list(pool.map(run, jobs))
    write_csv("example1_runs.csv", records)
    write_csv("example1_summary.csv", [summary(records, *case) for case in CASES])
    print(f"Passed {len(records)} runs, checked {sum(r['checked'] for r in records)} triples.")
