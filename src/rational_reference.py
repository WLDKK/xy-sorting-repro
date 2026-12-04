"""Exact rational null-space reference for the common sample."""
from fractions import Fraction
from math import lcm


def expand(rows,dim):
    output = []
    for i,j,k,l in rows:
        v = [0]*dim
        for t,delta in ((i,1),(j,1),(k,-1),(l,-1)):
            v[t] += delta
        output.append(v)
    return output


def rational_basis(matrix,d):
    rows = [[Fraction(v) for v in row] for row in matrix]
    pivots = []
    for k in range(d):
        h = len(pivots)
        j = next((t for t in range(h,len(rows)) if rows[t][k]),None)
        if j is None:
            continue
        rows[h],rows[j] = rows[j],rows[h]
        row = [v/rows[h][k] for v in rows[h]]
        rows[h] = row
        for t in range(len(rows)):
            if t != h and rows[t][k]:
                scale = rows[t][k]
                rows[t] = [u-scale*v for u,v in zip(rows[t],row)]
        pivots.append(k)
    base = []
    for f in range(d):
        if f in pivots:
            continue
        column = [Fraction(0)]*d
        column[f] = Fraction(1)
        for r,k in enumerate(pivots):
            column[k] = -rows[r][f]
        base.append(column)
    return base


def exact_roots(rows, active, height, width):
    """Give each cell the least ID in its rationally implied equality class."""
    dimension = height + width
    vectors = rational_basis(expand(rows, dimension), dimension)
    # Scale each null-basis vector by its own common denominator. This keeps
    # the test exact and makes signatures compact integer tuples.
    columns = []
    for vector in vectors:
        denominator = lcm(*(v.denominator for v in vector))
        columns.append([v.numerator * (denominator // v.denominator) for v in vector])
    coordinates = list(zip(*columns)) if columns else [()] * dimension
    first = {}
    roots = {}
    for cell in sorted(active):
        i, j = divmod(cell, width)
        signature = tuple(a + b for a, b in zip(coordinates[i], coordinates[height + j]))
        roots[cell] = first.setdefault(signature, cell)
    return roots, dimension - len(vectors)
