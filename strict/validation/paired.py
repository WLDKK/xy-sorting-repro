"""Paired forest check for the Chinese manuscript (CPython 3.13, stdlib only)."""
import csv
from pathlib import Path
from statistics import median
import sys
from math import isqrt
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import strict_pairs as sp
from families import regular_blocks, two_scales


def cases():
    yield "blocks", regular_blocks(112, 8, 2013)
    yield "scales", two_scales(256, 9369, True)
    for n in [64, 256]:
        yield "progressions", (range(n), [isqrt(n)*j for j in range(n)])
    for m in [16, 64, 256]:
        axis = list(range(m)) + [4*m*m + isqrt(m)*j for j in range(m)]
        yield "symmetric", (axis, axis)
    yield "distinct", (range(32), [32*j for j in range(32)])


def solve(x, y, reference, seed, include):
    n = len(x)
    def less(i, j, k, l):
        return x[i] + y[j] < x[k] + y[l]
    def skip_forest(a, b, marked, counts):
        # Marking bits have already been drawn. Only omit the forest.
        return [], None
    sample_rows = sp.sample_rows
    draws = []
    def record(*args):
        return sample_rows(*args, draws=draws)
    with patch.object(sp, "sample_rows", record), patch.object(
        sp, "forest_rows", sp.forest_rows if include else skip_forest
    ):
        pairs, c = sp.sort_indices(n, less, seed=seed, marking_power=4)
    assert pairs == reference
    assert len(draws) == len(set(x)) + len(set(y))
    return c, draws


def main():
    runs, summary = [], []
    for name, (x, y) in cases():
        n = len(x)
        ref = sorted((x[i]+y[j],i,j) for i in range(n) for j in range(n))
        S = len({s for s,i,j in ref})
        ref = [(i,j) for s,i,j in ref]
        block = []
        for seed in range(55,64):
            f, draws = solve(x, y, ref, seed, True)
            g, other = solve(x, y, ref, seed, False)
            assert draws == other
            rec = dict(case=name, n=n, S=S, seed=seed, T=f["T"], d=len(draws),
                       listed=f["listed_cells"], forest=f["forest_rows"],
                       R0=g["representatives"], R=f["representatives"],
                       fields0=g["field_draws"], fields=f["field_draws"],
                       comparisons0=g["pair_comparisons"], comparisons=f["pair_comparisons"],
                       fallback0=g["fallbacks"], fallback=f["fallbacks"])
            runs.append(rec)
            block.append(rec)
        out = dict(case=name, n=n, S=S, T=block[0]["T"], trials=len(block))
        for key in ("listed","forest","R0","R","comparisons0","comparisons"):
            out[key] = median(r[key] for r in block)
        out["smaller_R"] = sum(r["R"] < r["R0"] for r in block)
        out["exact_R"] = sum(r["R"] == S for r in block)
        summary.append(out)
        print(out, flush=True)
    for name, rows in [("paired_runs",runs), ("paired_summary",summary)]:
        with (HERE/(name+".csv")).open("w", encoding="utf-8", newline="") as fp:
            w = csv.DictWriter(fp, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)


if __name__ == "__main__":
    main()
