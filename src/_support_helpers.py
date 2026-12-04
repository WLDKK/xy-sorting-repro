"""Index operations and stable expansion for the small-support algorithms."""


class CountKey:
    __slots__ = ("key", "counts", "phase")

    def __init__(self, key, counts, phase):
        self.key, self.counts, self.phase = key, counts, phase

    def __lt__(self, other):
        self.counts[self.phase] += 1
        return self.key < other.key


def distinct_axis(axis):
    values,labels = [],[]
    for v in axis:
        if not values or v != values[-1]:
            values.append(v)
        labels.append(len(values)-1)
    return values,labels


def emit(x,y,xids,yids,distinct_x,distinct_y,parents,reps,c):
    """Assign equal surviving values one rank, then stably expand all original index pairs."""
    stride = len(distinct_y)
    rep_keys = [(distinct_x[e//stride]+distinct_y[e%stride],e) for e in reps]
    rep_keys.sort(key=lambda rec: CountKey(rec[0],c,"representative_sort_tests"))
    ranks = [-1]*len(parents)
    prior = None
    label = -1
    for v,e in rep_keys:
        if prior is None or prior != v:
            label += 1
        ranks[e] = label
        prior = v
    buckets = [[] for _ in range(label+1)]
    for i,a in enumerate(x):
        start = xids[i]*stride
        for j,b in enumerate(y):
            buckets[ranks[parents[start+yids[j]]]].append((a+b,i,j))
    c["distinct_output_values"] = len(buckets)
    answer = [key for bucket in buckets for key in bucket]
    c["stable_tag_writes"] = len(answer)
    return answer


def scatter(order, get_digit, radix, counts):
    offsets = [0] * radix
    for cell in order:
        offsets[get_digit(cell)] += 1
    total = 0
    for digit, number in enumerate(offsets):
        offsets[digit] = total
        total += number
    arranged = [0] * len(order)
    for cell in order:
        digit = get_digit(cell)
        arranged[offsets[digit]] = cell
        offsets[digit] += 1
    counts["radix_bucket_slots"] += radix
    counts["radix_placements"] += len(order)
    return arranged


def radix(order,code,side,counts):
    if not order:
        return []
    width = max(1,(side-1).bit_length())
    base = 1<<width
    lo = min(code(i) for i in order)
    span = max(code(i) for i in order)-lo
    for bit in range(0,span.bit_length(),width):
        order = scatter(order,lambda i:((code(i)-lo)>>bit)&(base-1),base,counts)
    return order


def uniform(size,rng,c):
    bits = (size-1).bit_length()
    while True:
        index = rng.getrandbits(bits)
        c["anchor_fair_bits"] += bits
        if index < size:
            return index


def prime_check(v):
    k = 3
    while k*k <= v:
        if v % k == 0:
            return False
        k += 2
    return v > 1 and v % 2 == 1


def sample_primes(n, rng, c, copies):
    bits = max(7,2*n.bit_length())
    start = 1 << bits
    result = []
    for _ in range(copies):
        while True:
            p = start+2*rng.getrandbits(bits-1)+1
            c["prime_draw_bits"] += bits-1
            c["primality_trials"] += 1
            if prime_check(p):
                result.append(p)
                break
    return result
