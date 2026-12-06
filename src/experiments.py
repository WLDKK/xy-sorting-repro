"""Experiment inputs, ablations, operation counts and independent output checks."""
from collections import Counter
from dataclasses import asdict
from fractions import Fraction
from random import Random
from time import perf_counter_ns
import hashlib
import heapq
import json

from rational_reference import exact_roots
from families import regular_blocks, two_scales
from learn_equal_sums import solve, sample_rows, apply_fingerprints, paper_rounds
from _support_helpers import emit
from support_merge_catalog import sort_sums

def dump(raw,name,data):
    (raw/name).write_text(json.dumps(data,ensure_ascii=False,indent=1)+'\n',encoding='utf-8')


def fingerprint(data):
    return hashlib.sha256(json.dumps(data,separators=(',',':')).encode()).hexdigest()


def oracle(x,y):
    return sorted((a+b,i,j) for i,a in enumerate(x) for j,b in enumerate(y))


def new_cases(raw):
    with (raw/'E01.jsonl').open('w',encoding='utf-8') as f:
        for k in range(2049):
            seed=163840+k
            rng=Random(seed)
            n=1+k%10
            x,y=[sorted(Fraction(rng.randrange(-10,11),rng.choice([1,2,3,5])) for _ in range(n)) for axis in range(2)]
            ref=oracle(x,y)
            out,c,h=solve(x,y,seed=seed,use_observed=False,early_stop=False,ledger=True)
            assert out==ref and len(h)==paper_rounds(n)
            f.write(json.dumps(dict(id=k,seed=seed,n=n,S=c['distinct_output_values'],checked=len(out),
                                    sizes=[a[3] for a in h],ok=True))+'\n')


def shared_batch(raw, seed=55):
    n=112
    x,y=regular_blocks(n,8,2013)
    active=list(range(n*n))
    val=[a+b for a in x for b in y]
    ref=oracle(x,y)
    rng=Random(seed)
    c=Counter()
    draws=[]
    rows,obs,_=sample_rows(x,y,val,active,bytearray([1])*len(active),6*n,rng,c,draws)
    snapshot=dict(active=active,draws=draws,rows=rows,observed=obs,field_rng_state=rng.getstate())
    dump(raw,'E02-batch.json',snapshot)
    # Reload the serialized batch so every treatment consumes identical inputs.
    frozen=json.loads((raw/'E02-batch.json').read_text(encoding='utf-8'))
    active=frozen['active']
    state=frozen['field_rng_state']
    batch_id=fingerprint(frozen)
    implied,rank=exact_roots(frozen['rows'],active,n,n)
    result=[]
    for mode in ['direct','kernel','both','rational']:
        parents=list(active)
        rng.setstate((state[0],tuple(state[1]),state[2]))
        stats=Counter()
        if mode in ('kernel','both'):
            apply_fingerprints(active,val,parents,frozen['rows'],2*n,n,n,n,rng,stats,8,None,False)
        if mode in ('direct','both'):
            for group in frozen['observed']:
                for e in group:parents[e]=group[0]
        if mode=='rational':
            parents=[implied[e] for e in active]
        reps=[e for e in active if parents[e]==e]
        for e,p in enumerate(parents):parents[e]=parents[p]
        out=emit(x,y,range(n),range(n),x,y,parents,reps,stats)
        assert out==ref
        result.append(dict(mode=mode,sha256=batch_id,S=stats['distinct_output_values'],inputs=len(active),
                           draws=len(draws),rows=len(rows),scans=len(obs),left=len(reps),removed=len(active)-len(reps),
                           mv=stats['matrix_vector_calls'],tests=stats['real_bucket_tests'],fallback=stats['fallbacks'],checked=len(out),
                           rational_rank=rank,root_differences=sum(parents[e]!=implied[e] for e in active)))
    dump(raw,'E02.json',result)
    return result


def baselines(x,y,ref):
    stats=Counter()
    class Head:
        __slots__=('key',)
        def __init__(self,i,j):
            self.key=(x[i]+y[j],i,j)
        def __lt__(self,other):
            stats['heap_key_comparisons']+=1
            return self.key<other.key
    start=perf_counter_ns()
    heap=[Head(i,0) for i in range(len(x))]
    heapq.heapify(heap)
    out=[]
    while heap:
        key=heapq.heappop(heap).key
        out.append(key)
        _,i,j=key
        if j+1<len(y):heapq.heappush(heap,Head(i,j+1))
    heap_time=perf_counter_ns()-start
    assert out==ref
    start=perf_counter_ns()
    out,row=sort_sums(x,y)
    row_time=perf_counter_ns()-start
    assert out==ref
    return dict(heap=dict(stats),heap_ns=heap_time,row=asdict(row),row_ns=row_time,checked=len(out))


def trajectories(raw):
    result=[]
    seeds=[55,1729,20261128]
    for family,(x,y) in [('blocks',regular_blocks(112,8,2013)),('scales',two_scales(256,9369,True)),
                         ('skew',(list(range(40)),list(range(34))+[1600*i for i in range(1,7)])),
                         ('distinct',(list(range(32)),[32*i for i in range(32)])),
                         ('collision',(list(range(14)),list(range(14))))]:
        ref=oracle(x,y)
        base=baselines(x,y,ref)
        for mode,field,observed,early in [('T',True,False,False),('D',False,True,False),
                                         ('B',True,True,False),('E',True,True,True)]:
            for seed in (seeds if family in ('blocks','scales') else [63]):
                forced=dict(test_primes=[2],max_primes=2,round_limit=2) if family=='collision' else {}
                steps=[]
                def trace(active,draws,rows,end,counts,event):
                    steps.append(dict(start=len(active),end=end,active_hash=fingerprint(active),batch_hash=fingerprint(draws),
                                      rows=len(rows),draws=len(draws),event=event,counts=dict(counts)))
                out,c,h=solve(x,y,seed=seed,use_field=field,use_observed=observed,early_stop=early,
                              ledger=True,trace=trace,**forced)
                assert out==ref
                if family=='collision' and mode=='T':
                    assert c['fallbacks']==2 and c['detected_foreign_collisions']==4
                result.append(dict(family=family,mode=mode,n=len(x),S=c['distinct_output_values'],seed=seed,
                                   use_field=field,use_observed=observed,early_stop=early,forced=forced,
                                   sizes=[len(x)*len(y)]+[s['end'] for s in steps],steps=steps,
                                   counts=dict(c),checked=len(out),baseline=base))
    dump(raw,'E03.json',result)
