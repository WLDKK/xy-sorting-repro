"""Exact tagged sorting using sampled equalities."""


from collections import Counter
from random import Random, SystemRandom
from time import perf_counter_ns

from _support_helpers import CountKey, distinct_axis, emit, radix, sample_primes, uniform
from sparse_equality_kernel import kernel_vector


def representations(x,y,value,live,c):
    """Report active witnesses in O(len(x)+len(y)) real comparisons after axis deduplication."""
    i,j = 0,len(y)-1
    result = []
    while i < len(x) and j >= 0:
        total = x[i]+y[j]
        c["witness_staircase_cells"] += 1
        if total < value:
            i += 1
        elif value < total:
            j -= 1
        else:
            e = i*len(y)+j
            if live[e]:
                result.append(e)
            i += 1
            j -= 1
    return result


def sample_rows(x,y,values,active,live,count,rng,c,draws=None):
    # Sorting the sampled queries lets repeated numerical targets use one scan.
    sample = [active[uniform(len(active),rng,c)] for _ in range(count)]
    sample.sort(key=lambda e:CountKey(values[e],c,"sample_query_sort_tests"))
    relations,observed = [],[]
    singleton_draws = 0
    i = 0
    width,offset = len(y),len(x)
    while i < len(sample):
        j = i+1
        v = values[sample[i]]
        while j < len(sample) and values[sample[j]] == v:
            j += 1
        witnesses = representations(x,y,v,live,c)
        assert witnesses
        observed.append(witnesses)
        if len(witnesses) == 1:
            singleton_draws += j-i
            if draws is not None:
                draws.extend((z,z) for z in sample[i:j])
        else:
            for z in sample[i:j]:
                w = witnesses[uniform(len(witnesses),rng,c)]
                if draws is not None:
                    draws.append((z,w))
                if w == z:
                    continue
                a,b = divmod(min(z,w),width)
                h,k = divmod(max(z,w),width)
                relations.append((a,offset+b,h,offset+k))
        i = j
    c["independent_pair_draws"] += count
    c["different_sample_values_scanned"] += len(observed)
    relations.sort()
    unique = [v for i,v in enumerate(relations) if not i or relations[i-1] != v]
    c["distinct_training_equations"] += len(unique)
    return unique,observed,singleton_draws


def collision_free(order,codes,active,values,c):
    if not order:
        return True
    first = order[0]
    for t in order[1:]:
        if codes[t] != codes[first]:
            first = t
        else:
            c["real_bucket_tests"] += 1
            if values[active[first]] != values[active[t]]:
                return False
    return True


def group_labels(active,order,codes,parents):
    i = 0
    while i < len(order):
        j = i+1
        while j < len(order) and codes[order[j]] == codes[order[i]]:
            j += 1
        # All links strictly decrease original ID, including after later rounds.
        root = min(active[t] for t in order[i:j])
        for t in order[i:j]:
            parents[active[t]] = root
        i = j


def apply_fingerprints(active, values, parents, rows, dim, width, offset, n, rng, c,
                       max_primes, test_primes, timing):
    start = len(active)
    verified = False
    used = 0
    codes = [()]*start
    order = list(range(start))
    for h in range(max_primes):
        phase = perf_counter_ns() if timing else 0
        p = (sample_primes(n,rng,c,1)[0] if test_primes is None else
             test_primes[h % len(test_primes)])
        vector = kernel_vector(rows,dim,p,rng,c)
        if timing:
            mark = perf_counter_ns()
            c["finite_field_ns"] += mark-phase
        residues = [0]*start
        for t,e in enumerate(active):
            i,j = divmod(e,width)
            residues[t] = (vector[i]+vector[offset+j]) % p
            codes[t] += (residues[t],)
        c["active_label_evaluations"] += start
        # A stable pass on the new field coordinate refines the previous tuple order.
        order = radix(order,residues.__getitem__,max(2,n),c)
        used += 1
        if collision_free(order,codes,active,values,c):
            group_labels(active,order,codes,parents)
            verified = True
        else:
            c["detected_foreign_collisions"] += 1
        if timing:
            c["radix_and_validation_ns"] += perf_counter_ns()-mark
        if verified:
            break
    if not verified:
        c["fallbacks"] += 1
    return verified,used


def paper_rounds(n):
    """Smallest t with 2**(2**t) >= n+2, using only integer operations."""
    return ((n+1).bit_length()-1).bit_length()


def solve(x,y,*,seed=None,pairs_per_dimension=6,max_primes=8,round_limit=None,
          use_observed=False,early_stop=False,ledger=False,test_primes=None,use_field=True,timing=False,trace=None):
    if pairs_per_dimension < 1 or max_primes < 1 or round_limit is not None and round_limit < 0:
        raise ValueError("positive sampling and field budgets required")
    c = Counter()
    if not x or not y:
        return ([],c,[]) if ledger else ([],c)
    a,xi = distinct_axis(x)
    b,yi = distinct_axis(y)
    n = max(len(x),len(y))
    dim,width = len(a)+len(b),len(b)
    values = [v+w for v in a for w in b]
    size = len(values)
    parents = list(range(size))
    live = bytearray([1])*size
    active = list(range(size))
    rng = SystemRandom() if seed is None else Random(seed)
    word = max(1,n.bit_length())
    rounds = paper_rounds(n) if round_limit is None else round_limit
    history = []
    for _ in range(rounds):
        start = len(active)
        before = c.copy() if trace is not None else None
        if early_stop and start*word <= len(x)*len(y):
            break
        count = pairs_per_dimension*dim
        phase = perf_counter_ns() if timing else 0
        draws = [] if trace is not None else None
        rows,observed,singletons = sample_rows(a,b,values,active,live,count,rng,c,draws)
        if timing:
            c["sample_witnesses_ns"] += perf_counter_ns()-phase
        # A large true singleton fraction warrants paying for the remaining sort.
        if early_stop and 2*singletons >= count:
            if trace is not None:
                trace(active,draws,rows,start,c-before,"singleton")
            history.append((start,len(rows),0,start,"singleton"))
            break
        verified,used = False,0
        if use_field:
            verified,used = apply_fingerprints(active,values,parents,rows,dim,width,len(a),n,rng,c,
                                               max_primes,test_primes,timing)
        c["field_parent_links"] += sum(parents[e] != e for e in active)
        if use_observed:
            for group in observed:
                # representations() emits in row order; group[0] is the minimum ID.
                for e in group:
                    parents[e] = group[0]
        fresh = []
        for e in active:
            if parents[e] == e:
                fresh.append(e)
            else:
                live[e] = 0
        if trace is not None:
            trace(active,draws,rows,len(fresh),c-before,"accepted" if verified else ("fallback" if use_field else "direct"))
        active = fresh
        history.append((start,len(rows),used,len(active),"field" if verified else "observed"))
    for e,p in enumerate(parents):
        parents[e] = parents[p]
    c["remaining_representatives"] = len(active)
    c["compression_rounds"] = len(history)
    phase = perf_counter_ns() if timing else 0
    answer = emit(x,y,xi,yi,a,b,parents,active,c)
    if timing:
        c["representative_sort_and_write_ns"] = perf_counter_ns()-phase
    return (answer,c,history) if ledger else (answer,c)
