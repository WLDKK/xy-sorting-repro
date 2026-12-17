"""Finite proof checks, independent of the sorting and forest routines.
Run with CPython 3.13 or later (standard library only). A check is not a proof.
"""
from collections import defaultdict, Counter
from itertools import combinations,product
from fractions import Fraction
import json

def grid(x,y):
    a=len(x);d=a+len(y);groups=defaultdict(list)
    for i,v in enumerate(x):
        for j,w in enumerate(y,a):
            groups[v+w].append((i,j))
    return d,groups

def classes(d,groups,mask):
    # Compute reachability by bitset closure of full equal-sum cliques.
    star=d
    edge=[1<<i for i in range(d+1)]
    edge[star]|=mask
    for i in range(d):
        if mask>>i&1:edge[i]|=1<<star
    for g in groups.values():
        clique=0
        for i,j in g:
            if mask>>i&1:clique|=1<<j
            if mask>>j&1:clique|=1<<i
        for i in range(d):
            if clique>>i&1:edge[i]|=clique
    for k in range(d+1):
        for i in range(d+1):
            if edge[i]>>k&1:edge[i]|=edge[k]
    return edge

def rank2(rows):
    pivots={}
    for r in rows:
        while r:
            k=r.bit_length()
            if k not in pivots:
                pivots[k]=r;break
            r^=pivots[k]
    return len(pivots)
def weight_and_rank(x,y,stats):
    d,groups=grid(x,y)
    eqs=[(z+w,Fraction(2,len(g))) for g in groups.values() for z,w in combinations(g,2)]
    assert sum(t for _,t in eqs)==len(x)*len(y)-len(groups)
    candidates=defaultdict(dict)
    for mask in range(1<<d):
        reach=classes(d,groups,mask);star=reach[-1]
        ordinary={2:[],4:[],8:[]}
        for (i,j,k,l),weight in eqs:
            vset=(1<<i)|(1<<j)|(1<<k)|(1<<l)
            bad=False
            for v,a,u,b in ((i,j,k,l),(j,i,l,k),(k,l,i,j),(l,k,j,i)):
                if reach[v]==star or (reach[v]&((1<<u)|(1<<b))): continue
                bad=True
                G=mask|(vset^(1<<v))
                candidates[v,G][a,u,b]=weight
            if bad:continue
            for T,rows in ordinary.items():
                if any(h!=star and h.bit_count()<T and (vset&h).bit_count()>=3 for h in (reach[i],reach[j],reach[k],reach[l])):continue
                rows.append(vset)
        # Compute the actual independent edge rows of each run in a second traversal.
        kept=[]
        par=list(range(d+1))
        def root(x):
            while par[x]!=x:x=par[x]
            return x
        for g in groups.values():
            cells=[(i,j) for i,j in g if mask&((1<<i)|(1<<j))]
            if not cells:continue
            def name(i,j):
                if mask>>i&1:return d if mask>>j&1 else j
                return i
            i,j=cells[0]
            for k,l in cells[1:]:
                u,v=root(name(i,j)),root(name(k,l))
                if u!=v:
                    par[u]=v
                    kept.append((1<<i)|(1<<j)|(1<<k)|(1<<l))
        assert len(kept)==d+1-mask.bit_count()-len(set(reach))
        for T,rows in ordinary.items():
            assert rank2(kept+rows)-rank2(kept)<=mask.bit_count()+d//T
            stats['rank_checks']+=1
        stats['mark_sets']+=1
    for g in candidates.values():
        assert sum(g.values())<=3
        stats['weight_three']+=int(sum(g.values())==3)
        stats['candidate_groups']+=1
    stats['support_pairs']+=1

def examples():
    # Figure 2, marked X0, X1, Y0; global column labels 5,...,9.
    x=(0,1,3,4,7)
    d,g=grid(x,x);R=classes(d,g,35)
    assert [sorted(i for i in range(d+1)if v>>i&1)for v in (R[10],R[2],R[4])]==[[0,1,5,6,10],[2,3,7,8],[4,9]]
    assert len(g[4])==4 and [z for z in g[4] if z[0] in (0,1) or z[1]==5]==[(0,8),(1,7),(3,5)]
    assert (2,9) in g[10] and (4,7) in g[10]
    # Example 2 uses labels indexed by coordinate value, unlike this code.
    d,g=grid((-1,0,2),(0,1,2))
    for s,mask,opposite in [(0,36,(0,4)),(1,12,(0,5)),(2,17,(2,3))]:
        R=classes(d,g,mask)
        assert len(g[s])==2 and (1,3+s) in g[s] and opposite in g[s]
        assert all(R[1]!=R[v]for v in (*opposite,d))
    return True

if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled.')
    stats=Counter()
    sets=[(0,)+s for l in range(4)for s in combinations(range(1,6),l)]
    for x,y in product(sets,repeat=2):weight_and_rank(x,y,stats)
    assert examples()
    print(json.dumps(dict(stats,figure2=True,example2=True),indent=2))
