"""Small finite checks of the counting and rank arguments. Only the verifier
uses numeric sums, sets of true equalities, dense elimination and exact weights.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import lcm

from strict_pairs import forest_rows


def extend(basis, vec, prime):
    """Canonical reduced row basis, for exact enumeration of row spaces."""
    def subtract(x, pivot, y):
        return tuple((i - x[pivot] * j) % prime for i, j in zip(x, y))

    vec = tuple(x % prime for x in vec)
    for pivot, row in basis:
        if vec[pivot]:
            vec = subtract(vec, pivot, row)
    if not any(vec):
        return basis
    pivot = next(i for i, x in enumerate(vec) if x)
    inv = pow(vec[pivot], -1, prime)
    vec = tuple(x * inv % prime for x in vec)
    rows = [(i, subtract(row, pivot, vec)) for i, row in basis]
    rows.append((pivot, vec))
    return tuple(sorted(rows))


def dense(row, d):
    return tuple(int(i in row[:2]) - int(i in row[2:]) for i in range(d))


def check_exchange(d, prime, base, law, limit, stats):
    # Each transition has weight in units of 1/den. Self-pairs are loops.
    den = lcm(*(w.denominator for w in law.values()))
    states = Counter({base: 1})
    cache = {}

    def moves(space):
        if space not in cache:
            weights = Counter()
            for vector, weight in law.items():
                weights[extend(space, vector, prime)] += int(den * weight)
            assert sum(weights.values()) == den
            cache[space] = weights
        return cache[space]

    for _ in range(d):
        after = Counter()
        for space, mass in states.items():
            for target, weight in moves(space).items():
                after[target] += mass * weight
        states = after
    assert sum(states.values()) == den**d
    missed = sum(mass * (den - moves(space)[space]) for space, mass in states.items())
    assert Fraction(missed, den**(d+1)) <= limit
    stats["exact_training_laws"] += 1


def partition(by_sum, mask, d):
    """Compute connectivity from whole equal-sum cliques, without a forest."""
    labels = [d if mask >> i & 1 else i for i in range(d + 1)]
    for group in by_sum.values():
        names = set()
        for i, j in group:
            if mask >> i & 1:
                names.add(labels[j])
            elif mask >> j & 1:
                names.add(labels[i])
        if len(names) > 1:
            head = min(names)
            labels = [head if v in names else v for v in labels]
    return labels


def same_partition(left, right):
    return len(set(zip(left, right))) == len(set(left)) == len(set(right))


def check_grid(x, y, stats, check_rank=False, check_law=False):
    d = len(x) + len(y)
    cells = len(x) * len(y)
    by_sum = defaultdict(list)
    for i, a in enumerate(x):
        for j, b in enumerate(y, len(x)):
            by_sum[a + b].append((i, j))
    eq = {}
    for group in by_sum.values():
        for z, w in combinations(group, 2):
            eq[z + w] = Fraction(2, len(group))
    vec = {row: dense(row, d) for row in eq}
    law = {vec[row]: mass/cells for row, mass in eq.items()}
    law[(0,)*d] = Fraction(len(by_sum), cells)
    assert sum(law.values()) == 1
    candidates = defaultdict(dict)
    stats["support_pairs"] += 1
    for mask in range(1 << d):
        marked = [bool(mask >> i & 1) for i in range(d)]
        links, labels = forest_rows(x, y, marked, Counter())
        assert same_partition(labels, partition(by_sum, mask, d))
        assert all(row in eq for row in links)
        assert len(links) == d + 1 - sum(marked) - len(set(labels))
        stats["mark_sets"] += 1
        bad = set()
        for row, weight in eq.items():
            i, j, k, l = row
            for v, a, u, b in ((i,j,k,l), (j,i,l,k), (k,l,i,j), (l,k,j,i)):
                if labels[v] in (labels[-1], labels[u], labels[b]):
                    continue
                bad.add(row)
                augmented = mask | (1 << a) | (1 << u) | (1 << b)
                candidates[v, augmented][a, u, b] = weight
                stats["bad_incidences"] += 1
        if not check_rank:
            continue
        sizes = Counter(labels)
        for prime in (2, 3, 101):
            base = ()
            for row in links:
                base = extend(base, vec[row], prime)
            quotient = base
            for v, flag in enumerate(marked):
                if flag:
                    unit = tuple(int(i == v) for i in range(d))
                    quotient = extend(quotient, unit, prime)
            assert len(quotient) == d + 1 - len(sizes)
            for threshold in (2, 4, 8):
                spaces = base
                projected = quotient
                exceptional = Fraction(0)
                second_weight = Fraction(0)
                for row, weight in eq.items():
                    group = Counter(labels[v] for v in row)
                    second = any(g != labels[-1] and sizes[g] < threshold and m >= 3
                                 for g, m in group.items())
                    if second:
                        second_weight += weight
                    if row in bad or second:
                        exceptional += weight
                        continue
                    spaces = extend(spaces, vec[row], prime)
                    projected = extend(projected, vec[row], prime)
                large = sum(k != labels[-1] and n >= threshold for k,n in sizes.items())
                assert 4 * second_weight <= d * threshold**2
                assert len(projected) - len(quotient) <= large
                assert len(spaces) - len(base) <= sum(marked) + large
                stats["rank_and_weight_checks"] += 1
                if check_law and threshold == 4 and prime in (2, 3):
                    limit = exceptional / cells + Fraction(sum(marked) + large, d+1)
                    check_exchange(d, prime, base, law, limit, stats)

    for group in candidates.values():
        distinct = len({a for a, u, b in group})
        for (a1, u1, b1), (a2, u2, b2) in combinations(group, 2):
            assert a1 == a2 or a1 == b2 or a2 == b1
        assert distinct <= 3
        assert sum(group.values()) <= 3
        stats["candidate_groups"] += 1
        stats["three_partners"] += int(distinct == 3)
        stats["weight_three"] += int(sum(group.values()) == 3)


def bad_prime_example():
    axis = [0, 1, 2, 4, 8, 16, 32, 64, 128, 256, 257]
    n = len(axis)
    rows = [(a, 0, 0, a) for a in axis[1:]]
    rows.extend((a, a, 2*a, 0) for a in axis[1:-2])
    rows.append((256, 1, 257, 0))
    assert all(a+b == u+v for a,b,u,v in rows)
    ranks = {}
    for p in (257, 263):
        base = ()
        for a, b, u, v in rows:
            key = (axis.index(a), n+axis.index(b), axis.index(u), n+axis.index(v))
            base = extend(base, dense(key, 2*n), p)
        aug = extend(base, dense((n-1, n, 0, n), 2*n), p)
        ranks[str(p)] = [len(base), len(aug)]
    assert ranks == {"257": [19, 19], "263": [19, 20]}
    return ranks


def run():
    stats = Counter()
    axes = [(0,)+tail for k in range(4) for tail in combinations(range(1,6), k)]
    for x, y in product(axes, repeat=2):
        exact = (x, y) in [((0,1), (0,1,2)), ((0,1,2), (0,1,2)), ((0,1,2), (0,1,2,3))]
        check_grid(x, y, stats, max(x+y) <= 4 or exact, exact)
    assert stats["weight_three"] > 0
    assert stats["exact_training_laws"] == 448
    return {"structural": dict(stats), "exceptional_prime_ranks": bad_prime_example()}
