"""Reproduce the finite checks for the strict-comparison research note."""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, product
from random import Random
import json

from strict_pairs import _run, sort_indices
from families import regular_blocks, two_scales
from sparse_equality_kernel import recurrence
from structure import extend, run as structural_checks


def compare_output(x, y, seed, power=4, **controls):
    n = len(x)
    assert n == len(y)
    queries = 0

    def less(i, j, k, l):
        nonlocal queries
        assert all(0 <= t < n for t in (i, j, k, l))
        queries += 1
        return x[i] + y[j] < x[k] + y[l]

    if controls:
        pairs, stats = _run(n, less, seed, power, **controls)
    else:
        pairs, stats = sort_indices(n, less, seed=seed, marking_power=power)
    assert stats["pair_comparisons"] == queries
    # The oracle and this full reference sort are outside the algorithm.
    actual = [(x[i]+y[j], i, j) for i,j in pairs]
    reference = sorted((a+b, i, j) for i,a in enumerate(x) for j,b in enumerate(y))
    assert actual == reference
    assert stats["random_bits_requested"] == (
        stats["marking_bits"] + stats["anchor_fair_bits"] + stats["prime_draw_bits"])
    assert stats["distinct_output_values"] == len({s for s,i,j in reference})
    assert stats["constraints"] <= 2 * (len(set(x)) + len(set(y)))
    return stats


def output_checks():
    tested = Counter()
    compare_output([], [], 0)
    for n in range(1, 6):
        axes = list(combinations_with_replacement((-1, 0, 2), n))
        for x, y in product(axes, repeat=2):
            compare_output(x, y, tested["exhaustive"])
            tested["exhaustive"] += 1
    rng = Random(3)
    for i in range(100):
        n = 7 + i % 12
        x, y = [sorted(Fraction(rng.randint(-n,n), rng.randint(1,6))
                       for _ in range(n)) for _ in range(2)]
        compare_output(x, y, 885+i)
        tested["rational"] += 1
    for n in (2, 3, 4):
        for marked in product((False, True), repeat=2*n):
            compare_output(range(n), range(n), 818, marks=marked)
            tested["forced_mark_sets"] += 1
    for i in range(12):
        c = compare_output(range(14), range(14), i, test_primes=[2])
        assert c["fallbacks"] == 1 and c["field_draws"] == 8
        tested["forced_fallbacks"] += 1
    for n in (16, 17, 256, 257):
        for x in ([0]*n, [0]*(n-1)+[2**120]):
            for a,b in ((x, range(n)), (range(n), x)):
                compare_output(a, b, n)
                tested["skewed"] += 1
    return dict(tested)


def shortest_by_elimination(sequence, p):
    # A monic order-r recurrence exists iff its augmented system is consistent.
    for r in range(len(sequence)+1):
        basis = ()
        for i in range(len(sequence)-r):
            basis = extend(basis, sequence[i:i+r+1], p)
        if all(pivot != r for pivot, row in basis):
            return r
    raise AssertionError("trivial recurrence was missed")


def check_bm():
    checked = 0
    for p, limit in ((2,11), (3,8), (5,5)):
        for size in range(limit+1):
            for seq in product(range(p), repeat=size):
                poly = recurrence(seq, p, Counter())
                r = len(poly)-1
                assert poly[-1] == 1 and r == shortest_by_elimination(seq,p)
                for i in range(size-r):
                    assert sum(c * seq[i+j] for j,c in enumerate(poly)) % p == 0
                checked += 1
    assert recurrence([1,0,0,0], 3, Counter()) == [0,1]
    return checked


def examples():
    families = {
        "blocks": regular_blocks(112, 8, 2013),
        "scales": two_scales(256, 9369, True),
        "progressions": (range(256), [16*i for i in range(256)]),
    }
    cases = []
    for name, (x, y) in families.items():
        for power in (4, 8):
            c = compare_output(x, y, 55, power)
            cases.append(dict(input=name, n=len(x), seed=55, marking_power=power,
                              T=c["T"], marked=c["marked"], listed=c["listed_cells"],
                              forest_rows=c["forest_rows"], fields=c["field_draws"],
                              R=c["representatives"], S=c["distinct_output_values"],
                              triples=c["stable_tag_writes"]))
    return cases


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    results = {"outputs": output_checks(), "bm_sequences": check_bm(),
               "examples": examples(), **structural_checks()}
    print(json.dumps(results, indent=2, sort_keys=True))
