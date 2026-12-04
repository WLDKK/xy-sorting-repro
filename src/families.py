from math import isqrt
from random import Random

def two_scales(n,seed,crossing=False):
    r = Random(seed)
    m = n//2
    small = m*max(2,isqrt(isqrt(m)))
    large = m*max(3,isqrt(m)*max(2,isqrt(isqrt(m))))
    result = []
    for base in (8*large,(8 if crossing else 32)*large):
        result.append(sorted(r.sample(range(small),m))+[base+v for v in sorted(r.sample(range(large),m))])
    return result

def regular_blocks(n,h,seed):
    rng = Random(seed)
    g = (n+h-1)//h
    unit = 1000*n**3
    axes = []
    for axis,step in enumerate(((g+2)*unit,unit)):
        vals = []
        for p in range(g):
            base = step*p + rng.randrange(unit//(10*g))
            vals.extend(base+v for v in sorted(rng.sample(range(3*h),min(h,n-p*h))))
        axes.append(vals)
    return axes


def linear_support(n, seed, outliers=0):
    """Independent uniform n-subsets of range(2*n); optionally contaminate each axis."""
    rng = Random(seed)
    axes = [sorted(rng.sample(range(2*n), n)) for _ in range(2)]
    if outliers == 0:
        return axes
    result = []
    for axis, stride in zip(axes, (4*n, 4*n*(outliers+1))):
        removed = set(rng.sample(range(n), outliers))
        retained = [v for i, v in enumerate(axis) if i not in removed]
        result.append(retained + [stride*t for t in range(1, outliers+1)])
    return result
