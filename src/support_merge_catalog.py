"""Balanced row merges with stable linked labels."""


from dataclasses import dataclass
from heapq import heappop, heappush


@dataclass
class Stats:
    leaves: int = 0
    merges_read: int = 0
    merge_key_comparisons: int = 0
    equal_splices: int = 0
    supports: int = 0
    heads_pushed: int = 0
    lower_endpoints: int = 0
    boundary_comparisons: int = 0
    heap_key_comparisons: int = 0
    max_heap: int = 0
    writes: int = 0


def sort_sums(x, y, centers=None):
    m,n = len(x),len(y)
    stats = Stats()
    if not m or not n:
        return [],stats
    exact = centers is None
    if exact:
        centers = x
    errors = [x[i]-centers[i] for i in range(m)]
    rows = sorted(range(m), key=lambda i:(errors[i],i)) if not exact else list(range(m))
    next_node = [-1] * (m*n)

    def row(i):
        result = []
        for j in range(n):
            stats.leaves += 1
            v,cell = centers[i]+y[j],i*n+j
            if result and result[-1][0] == v:
                previous,first,last = result[-1]
                next_node[last] = cell
                result[-1] = previous,first,cell
            else:
                result.append((v,cell,cell))
        return result

    def merge(left,right):
        stats.merges_read += len(left)+len(right)
        result = []
        p = q = 0
        while p<len(left) and q<len(right):
            a,b = left[p],right[q]
            stats.merge_key_comparisons += 1
            if a[0] < b[0]:
                result.append(a)
                p+=1
                continue
            stats.merge_key_comparisons += 1
            if b[0] < a[0]:
                result.append(b)
                q+=1
                continue
            next_node[a[2]]=b[1]
            result.append((a[0],a[1],b[2]))
            p+=1
            q+=1
            stats.equal_splices+=1
        result.extend(left[p:])
        result.extend(right[q:])
        return result

    level=[row(i) for i in rows]
    while len(level)>1:
        level=[merge(level[q],level[q+1]) if q+1<len(level) else level[q]
               for q in range(0,len(level),2)]
    records=level[0]
    stats.supports=len(records)
    output=[]

    def true_key(cell):
        i,j=divmod(cell,n)
        return x[i]+y[j],i,j

    if exact:
        for _,cell,_ in records:
            while cell!=-1:
                output.append(true_key(cell))
                cell=next_node[cell]
    else:
        min_error=min(errors)
        heads=[]

        class Head:
            __slots__ = ("key","cell")

            def __init__(self,cell):
                self.key = true_key(cell)
                self.cell = cell

            def __lt__(self,other):
                stats.heap_key_comparisons += 1
                return self.key < other.key

        def push(cell):
            heappush(heads,Head(cell))
            stats.heads_pushed+=1
            stats.max_heap=max(stats.max_heap,len(heads))

        def pop():
            head=heappop(heads)
            output.append(head.key)
            if next_node[head.cell]!=-1:
                push(next_node[head.cell])

        for v,first,_ in records:
            lower=v+min_error
            stats.lower_endpoints += 1
            while heads:
                stats.boundary_comparisons += 1
                if heads[0].key[0] >= lower:
                    break
                pop()
            push(first)
        while heads:
            pop()
    stats.writes=len(output)
    return output,stats
