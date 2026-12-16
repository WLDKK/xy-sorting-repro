"""One-batch sorting with comparisons of original pair sums only.

The algorithm sees n and less(i, j, k, l). The test harness owns all coordinates.
Run from a checkout or the standalone bundle, with the shared code in ../src/.
"""
from collections import Counter
from itertools import groupby
from pathlib import Path
from random import Random, SystemRandom
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from _support_helpers import emit
from learn_equal_sums import apply_fingerprints, sample_rows


class _Bits:
    """Count the requested random bits, including the marking stage."""
    def __init__(self, seed):
        self.source = SystemRandom() if seed is None else Random(seed)
        self.requested = 0

    def getrandbits(self, k):
        self.requested += k
        return self.source.getrandbits(k)


class _Key:
    __slots__ = ("i", "j", "less")

    def __init__(self, i, j, less):
        self.i = i
        self.j = j
        self.less = less

    def __lt__(self, other):
        return self.less(self.i, self.j, other.i, other.j)

    def __eq__(self, other):
        if not isinstance(other, _Key):
            return NotImplemented
        return not (self < other or other < self)


class _Row:
    """Adapt the old value-based staircase and output code to opaque keys."""
    __slots__ = ("i", "less")

    def __init__(self, i, less):
        self.i = i
        self.less = less

    def __add__(self, j):
        return _Key(self.i, j, self.less)


def _compress_axis(n, increasing):
    positions = [0]
    ids = [0]
    for i in range(1, n):
        if increasing(positions[-1], i):
            positions.append(i)
        ids.append(len(positions) - 1)
    return positions, ids


def forest_rows(a, b, marked, counts):
    """Return true cell-difference rows and component ids, with star last."""
    d = len(a) + len(b)
    star = d
    columns = [j for j in range(len(b)) if marked[len(a) + j]]
    records = []
    for i, x in enumerate(a):
        for j in (range(len(b)) if marked[i] else columns):
            k = len(a) + j
            if marked[i] and marked[k]:
                label = star
            else:
                label = k if marked[i] else i
            records.append((x + b[j], i, k, label))
    counts["listed_cells"] = len(records)
    records.sort(key=lambda record: record[0])

    parent = list(range(d + 1))
    size = [1] * (d + 1)

    def root(v):
        while parent[v] != v:
            v = parent[v]
        return v

    rows = []
    first = None
    for key, i, k, label in records:
        if first is None or first[0] < key:
            first = (key, i, k, label)
            continue
        left, right = root(first[3]), root(label)
        if left == right:
            continue
        if size[left] < size[right]:
            left, right = right, left
        size[left] += size[right]
        parent[right] = left
        # Order the endpoints by their cell ids, just as sample_rows does.
        if first[1] < i:
            rows.append((first[1], first[2], i, k))
        else:
            rows.append((i, k, first[1], first[2]))
    star_root = root(star)
    components = [star_root if marked[v] else root(v) for v in range(d)]
    return rows, components + [star_root]


def sort_indices(n, less, *, seed=None, marking_power=4):
    """Sort two nondecreasing length-n axes using only a strict pair comparator.

    less(i,j,k,l) is true iff X[i]+Y[j] < X[k]+Y[l]. Return (pairs, counts).
    power 4 gives the stronger redundancy estimate, power 8 the initial one.
    Use seed=None for fresh randomness and integer seeds for replay.
    """
    return _run(n, less, seed, marking_power)


def _run(n, less, seed, marking_power, *, marks=None, test_primes=None):
    """Test controls deliberately bypass the stated sampling law."""
    if n < 0 or marking_power not in (4, 8):
        raise ValueError("expected n >= 0 and marking_power in {4, 8}")
    counts = Counter()
    if n == 0:
        return [], counts

    def compare(i, j, k, l):
        counts["pair_comparisons"] += 1
        return less(i, j, k, l)

    xs, xi = _compress_axis(n, lambda i, k: compare(i, 0, k, 0))
    ys, yi = _compress_axis(n, lambda j, l: compare(0, j, 0, l))
    original_rows = [_Row(i, compare) for i in range(n)]
    a = [original_rows[i] for i in xs]
    b = ys
    d = len(a) + len(b)
    bits = ((n - 1).bit_length() + marking_power - 1) // marking_power
    rng = _Bits(seed)
    if marks is None:
        marks = [rng.getrandbits(bits) == 0 for _ in range(d)]
    if len(marks) != d:
        raise ValueError("marks must cover the deduplicated axes")
    counts["T"] = 1 << bits
    counts["marked"] = sum(marks)
    counts["marking_bits"] = rng.requested
    forest, _ = forest_rows(a, b, marks, counts)
    counts["forest_rows"] = len(forest)

    keys = [row + j for row in a for j in b]
    ids = list(range(len(keys)))
    live = bytearray([1]) * len(ids)
    trained, _, _ = sample_rows(a, b, keys, ids, live, d, rng, counts)
    constraints = [row for row, _ in groupby(sorted(forest + trained))]
    counts["constraints"] = len(constraints)
    parent = ids.copy()
    _, fields = apply_fingerprints(ids, keys, parent, constraints, d, len(b),
                                   len(a), n, rng, counts, 8, test_primes, False)
    reps = [i for i in ids if parent[i] == i]
    counts["field_draws"] = fields
    counts["representatives"] = len(reps)
    counts["random_bits_requested"] = rng.requested
    output = emit(original_rows, range(n), xi, yi, a, b, parent, reps, counts)
    return [(i, j) for _, i, j in output], counts
