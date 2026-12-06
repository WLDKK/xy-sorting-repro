"""Exact comparisons for Table 5 and small examples from the text."""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, permutations, product
from math import isqrt
from random import Random
import json

from _support_helpers import distinct_axis, emit
from learn_equal_sums import solve
from support_merge_catalog import sort_sums
from sparse_equality_kernel import diagonal_operator, polynomial_vector, projector


def oracle(x, y):
    return sorted((a+b, i, j) for i, a in enumerate(x) for j, b in enumerate(y))


def cross_cases():
    for n in range(1, 6):
        axes = list(combinations_with_replacement([-1, 0, 2], n))
        for i, x in enumerate(axes):
            for j, y in enumerate(axes):
                yield "exhaustive", 101*i+j, x, y
    for k in range(30):
        rng = Random(k+157)
        n = 4+k%14
        x = sorted(Fraction(rng.randrange(-n, n), rng.choice([2, 3, 5, 7])) for _ in range(n))
        y = sorted(Fraction(rng.randrange(-n, n), rng.choice([3, 5, 7, 11])) for _ in range(n))
        yield "rational", k, x, y
    for k in range(12):
        axis = list(range(14))
        yield "mod2", k, axis, axis
    for n in (112, 256):
        x = list(range(n))
        yield "progression", 20261128, x, x
        yield "distinct", 20261128, x, [n*i for i in x]
    n = 256
    for family, y in (("overlap", [45*i for i in range(n)]),
                      ("skew", list(range(n-isqrt(n)))+[n*n*(i+1) for i in range(isqrt(n))])):
        for seed in (111, 222, 333):
            yield family, seed, list(range(n)), y


def mod2_round_record(seed, counts, rounds):
    dimensions = [r[2] for r in rounds]
    assert len(rounds) == 2 and dimensions == [8, 8]
    assert all(start == end for start, _, _, end, _ in rounds)
    assert counts["detected_foreign_collisions"] == sum(dimensions)
    assert counts["fallbacks"] == len(rounds)
    return dict(seed=seed, dimension_cap=8, dimensions_by_round=dimensions,
                failed_prefixes=counts["detected_foreign_collisions"], round_fallbacks=counts["fallbacks"])


def cross_checks(raw):
    counts_by_family = Counter()
    collision_records = []
    with (raw/"cross_checks.jsonl").open("w", encoding="utf-8") as log:
        for case, (family, seed, x, y) in enumerate(cross_cases()):
            ref = oracle(x, y)
            deterministic, _ = sort_sums(x, y)
            tagged, counts, rounds = solve(x, y, seed=seed, ledger=True, use_observed=False,
                early_stop=False, test_primes=[2] if family=="mod2" else None)
            assert deterministic == ref and tagged == ref
            if family == "mod2":
                collision_records.append(mod2_round_record(seed, counts, rounds))
            counts_by_family[family] += 1
            record = dict(case=case, family=family, seed=seed, n=len(x),
                S=len({v for v, _, _ in ref}), checked=len(ref), ok=True,
                remaining=counts["remaining_representatives"],
                rejected=counts["detected_foreign_collisions"])
            log.write(json.dumps(record, separators=(",", ":"))+"\n")
    with (raw / "mod2_rounds.jsonl").open("w", encoding="utf-8", newline="\n") as stream:
        for record in collision_records:
            stream.write(json.dumps(record, separators=(",", ":")) + "\n")
    assert counts_by_family == dict(exhaustive=811, rational=30, mod2=12,
                                     progression=2, distinct=2, overlap=3, skew=3)


def tie_orders(raw):
    x = [0, 0, 1, 1, 2]
    y = [0, 1, 1, 2, 2]
    a, xi = distinct_axis(x)
    b, yi = distinct_axis(y)
    reference = oracle(x, y)
    records = []
    for link in (False, True):
        parent = list(range(9))
        if link:
            parent[6] = 2
        roots = [i for i, p in enumerate(parent) if i == p]
        same = [i for i in roots if a[i//3]+b[i%3] == 2]
        for perm in permutations(same):
            order = list(perm)+[i for i in reversed(roots) if i not in perm]
            counts = Counter()
            assert emit(x, y, xi, yi, a, b, parent, order, counts) == reference
            assert counts["distinct_output_values"] == 5 and counts["stable_tag_writes"] == 25
            records.append(dict(link_6_to_2=link, root_order=order, checked=len(reference), ok=True))
    assert len(records) == 8
    (raw/"tie_orders.json").write_text(json.dumps(records, indent=1)+"\n", encoding="utf-8")


def check_examples():
    axis=(0, 1, 3)
    assert [[x+y for y in axis] for x in axis] == [[0,1,3],[1,2,4],[3,4,6]]
    # Introduction footnote: line 9 of Mundhra v1, Algorithm 1. Only j=0 can satisfy line 12.
    for n in (1, 2, 3, 4, 8, 16, 32, 64):
        z, ip, advances = [], 0, 0
        for i in range(n):
            cp = ip
            assert cp == max(0, i-1)
            for j in range(n):
                value = i+n*j
                while cp < len(z) and z[cp] <= value:
                    cp += 1
                    advances += 1
                z.insert(cp, value)
                if i+1 < n and value <= i+1:
                    ip = cp
            assert cp == (i+1)*n-1
        assert z == list(range(n*n)) and 2*advances == n**3+n-2
    # Uniform kernel projection on the small rank-one example over F_5.
    counts = Counter()
    op = diagonal_operator([(0, 3, 1, 2)], 4, 5, [1], [1]*4, counts)
    e = [1, 0, 0, 0]
    poly = projector(None, op, 4, 5, counts, left=e, right=e)
    fibers = Counter()
    constraint = (1,-1,-1,1)
    for v in product(range(5), repeat=4):
        projected = polynomial_vector(poly, list(v), op, 5, counts)
        av = sum(a*b for a,b in zip(constraint, v))
        assert projected == [(x-a*pow(4,-1,5)*av)%5 for x,a in zip(v,constraint)]
        fibers[tuple(projected)] += 1
    assert len(fibers)==125 and set(fibers.values())=={5}
