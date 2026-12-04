"""Verified kernel fingerprints over a prime field."""


from random import SystemRandom
from _support_helpers import uniform


def recurrence(sequence,p,c):
    """Ascending coefficients of the monic minimal recurrence (Berlekamp--Massey)."""
    order = 0
    current,backup = [1],[1]
    shift,last = 1,1
    discrepancies = 0
    updates = 0
    for pos,value in enumerate(sequence):
        # current[0]=1 is the coefficient of the newest term.
        z = value
        for j in range(1,order+1):
            z += current[j]*sequence[pos-j]
        discrepancies += order
        z %= p
        if z == 0:
            shift += 1
            continue
        change = 2*order <= pos
        old = current.copy() if change else None
        factor = z*pow(last,-1,p) % p
        c["field_inversions"] += 1
        size = shift+len(backup)
        if len(current) < size:
            current.extend([0]*(size-len(current)))
        for j,v in enumerate(backup,shift):
            current[j] = (current[j]-factor*v) % p
        updates += len(backup)
        if change:
            order = pos+1-order
            backup,last,shift = old,z,1
        else:
            shift += 1
    c["bm_discrepancy_products"] += discrepancies
    c["bm_update_entries"] += updates
    return list(reversed(current[:order+1]))


def dot(x,y,p):
    return sum(v*w for v,w in zip(x,y)) % p


def diagonal_operator(rows,dim,p,row_weights,col_weights,c):
    if rows and len(rows[0]) != 4:
        split = len(rows[0])//2
        sides = [(row[:split],row[split:]) for row in rows]
        def apply_wide(vector):
            out = [0]*dim
            for (positive,negative),weight in zip(sides,row_weights):
                value = ((sum(vector[i] for i in positive)-sum(vector[i] for i in negative))*weight) % p
                for i in positive:
                    out[i] += value
                for i in negative:
                    out[i] -= value
            c["matrix_vector_calls"] += 1
            c["sparse_row_visits"] += len(rows)
            return [(v*w)%p for v,w in zip(out,col_weights)]
        return apply_wide
    def apply(vector):
        out = [0]*dim
        for (i,j,k,l),weight in zip(rows,row_weights):
            v = ((vector[i]+vector[j]-vector[k]-vector[l])*weight) % p
            out[i] += v
            out[j] += v
            out[k] -= v
            out[l] -= v
        c["matrix_vector_calls"] += 1
        c["sparse_row_visits"] += len(rows)
        return [(v*w) % p for v,w in zip(out,col_weights)]
    return apply


def projector(draw,apply,dim,p,c,*,left=None,right=None):
    """Return h/constant with M h(M)=0 when the random scalar projection succeeds."""
    if left is None:
        left = draw(dim)
    if right is None:
        right = draw(dim)
    seq = []
    for step in range(2*dim):
        seq.append(dot(left,right,p))
        if step+1 < 2*dim:
            right = apply(right)
    c["krylov_dot_products"] += 2*dim*dim
    poly = recurrence(seq,p,c)
    if len(poly) < 2 or poly[0] != 0 or poly[1] == 0:
        c["rejected_scalar_generators"] += 1
        return None
    inverse = pow(poly[1],-1,p)
    return [(v*inverse) % p for v in poly[1:]]


def polynomial_vector(poly,vector,apply,p,c):
    acc = [(poly[-1]*v) % p for v in vector]
    for coefficient in reversed(poly[:-1]):
        acc = apply(acc)
        if coefficient:
            acc = [(r+coefficient*v) % p for r,v in zip(acc,vector)]
    c["projector_degree_total"] += len(poly)-1
    return acc


def kernel_vector(rows,dim,p,rng,c):
    if rng is None:
        rng = SystemRandom()
    def draw(size):
        return [uniform(p,rng,c) for _ in range(size)]
    if not rows:
        return draw(dim)
    apply = diagonal_operator(rows,dim,p,draw(len(rows)),draw(dim),c)
    poly = projector(draw,apply,dim,p,c)
    if poly is None:
        return [0]*dim
    vector = polynomial_vector(poly,draw(dim),apply,p,c)
    c["verified_field_rows"] += len(rows)
    split = len(rows[0])//2
    if any((sum(vector[i] for i in row[:split])-sum(vector[i] for i in row[split:])) % p for row in rows):
        c["failed_field_checks"] += 1
        return [0]*dim
    return vector
