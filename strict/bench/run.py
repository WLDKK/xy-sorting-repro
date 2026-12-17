"""Native single-thread experiments. Run in bench, after building run.exe."""
import hashlib, sys, json, subprocess, pathlib, itertools, random, csv, statistics as st
from math import isqrt
from families import two_scales, regular_blocks

here=pathlib.Path(__file__).resolve().parent
exe=here/('run.exe' if sys.platform=='win32' else 'run')
def instance(name,n):
    if name=='scales':return two_scales(n,9369,True)
    if name=='original':return range(n),[isqrt(n)*j for j in range(n)]
    if name=='symmetric':
        m=n//2
        a=[*range(m),*(4*m*m+isqrt(m)*j for j in range(m))]
        return a,a
    if name=='blocks':return regular_blocks(n,8,2013)
    if name=='distinct':return range(n),[n*j for j in range(n)]
    raise ValueError(name)
def data(x,y,schedule):
    return (' '.join(map(str,[len(x),*x,*y,len(schedule)]))+'\n'+
            ''.join(f'{s} {order}\n' for s,order in schedule)).encode()

def checks():
    sys.path.insert(0,str(here.parent))
    from strict_pairs import _run
    cases=[]
    for n in range(1,6):
        axes=list(itertools.combinations_with_replacement((-1,0,2),n))
        for x,y in itertools.product(axes,repeat=2):
            cases.append((x,y,len(cases),'F'))
    for s in range(12):cases.append((range(14),range(14),s,'C'))
    rng=random.Random(20261217)
    for k in range(100):
        n=rng.randint(3,39)
        x,y=[sorted(rng.choices(range(-n,n),k=n)) for _ in range(2)]
        cases.append((x,y,k+900,'F'))
    cases.extend([(*instance(f,n),55,'F') for f,n in [('blocks',112),('scales',256),('original',256),('symmetric',128)]])
    cases.append(([-2**62,2**62-1],[-2**62,2**62-1],44,'F'))
    raw=subprocess.check_output([exe],input=b''.join(data(x,y,[(s,m)])for x,y,s,m in cases))
    logs=[json.loads(r)for r in raw.splitlines()]
    assert len(logs)==len(cases)
    for (x,y,s,m),r in zip(cases,logs):
        pairs,c=_run(len(x),lambda i,j,k,l:x[i]+y[j]<x[k]+y[l],s,4,test_primes=[2] if m=='C' else None)
        assert len(pairs)==r['checked']
        for a,b in [('edges','forest_rows'),('listed','listed_cells'),('marks','marked'),('products','matrix_vector_calls'),('fallback','fallbacks')]:
            assert r[a]==c[b],(a,r,c)
        for a,b in [('R','representatives'),('fields','field_draws'),('rows','constraints')]:
            assert r[a]==[c[b]],(a,r,c)
        assert pairs==[(i,j)for v,i,j in sorted((v+w,i,j)for i,v in enumerate(x)for j,w in enumerate(y))]
    for v in (-2**63,2**63-1):
        t=subprocess.run([exe],input=data([v],[1 if v>0 else -1],[(1,'F')]),capture_output=True)
        assert t.returncode==1 and b'outside int64' in t.stderr
    return dict(cpp_python=len(logs),exhaustive=811,forced=12,random=100,structured=4,extreme=1,overflow_rejections=2,
                checked=sum(r['checked'] for r in logs),forced_fallbacks=sum(r['fallback'] for r in logs if r['method']=='C'))
cases=[('scales',n)for n in (256,512,1024,4096)]+[('original',n)for n in (256,1024,4096)]+[('symmetric',512),('blocks',112),('distinct',1024)]
seeds=(55,1729,20261128)
schedule=[(99,'HMF'),*zip(seeds,['HMF','MFH','FHM']),*zip(reversed(seeds),['MHF','HFM','FMH'])]
def collect(root):
    root.mkdir(exist_ok=True)
    check=checks()
    print(check,flush=True)
    (root/'check.json').write_text(json.dumps(check,indent=2))
    with (root/'observations.jsonl').open('w') as out:
        for mode in ['paired','seeds']:
            for name,n in cases:
                plan=schedule if mode=='paired' else [(j,'F')for j in range(55,75)]
                raw=data(*instance(name,n),plan)
                print(mode,name,n,flush=True)
                proc=subprocess.Popen([exe],stdin=subprocess.PIPE,stdout=subprocess.PIPE)
                proc.stdin.write(raw);proc.stdin.close()
                support=set()
                for idx,(s,order) in enumerate(plan):
                    for method in order:
                        log=json.loads(proc.stdout.readline())
                        assert log['method']==method and log['seed']==s and log['checked']==n*n
                        support.add(log['S'])
                        log.update(case=name,n=n,phase='warmup' if mode=='paired' and idx==0 else mode,run=idx,order=order,
                                   input_sha256=hashlib.sha256(raw).hexdigest())
                        out.write(json.dumps(log)+'\n');out.flush()
                assert proc.wait()==0 and len(support)==1
def summarize(root):
    rr=[json.loads(s)for s in (root/'observations.jsonl').read_text().splitlines()]
    stats=[]
    for name,n in cases:
        group=[x for x in rr if x['case']==name and x['n']==n]
        assert len(group)==41 and len({v['S']for v in group})==1
        S=group[0]['S']
        row=dict(case=name,n=n,S=S)
        for t in 'HMF':
            q=[r for r in group if r['phase']=='paired' and r['method']==t]
            assert len(q)==6
            row[t+'_ms']=st.median(r['ns']for r in q)/1e6
            if t=='F':
                for k in ('forest','sample','field','group','finish'):
                    row[k+'_pct']=100*sum(r[k+'_ns']for r in q)/sum(r['ns']for r in q)
        row['M_F']=row['M_ms']/row['F_ms'];row['F_H']=row['F_ms']/row['H_ms']
        q=[r for r in group if r['phase']=='seeds']
        assert [r['seed'] for r in q]==list(range(55,75))
        row['at_S']=sum(r['R']==[S] for r in q)
        row['R']=st.median(r['R'][0] for r in q)
        row['min_R']=min(r['R'][0] for r in q);row['max_R']=max(r['R'][0] for r in q)
        row['F20_ms']=st.median(r['ns']for r in q)/1e6
        row['iqr_ms']=(lambda x:x[2]-x[0])(st.quantiles([r['ns']/1e6 for r in q],method='inclusive'))
        for k in range(1,9):row['dims'+str(k)]=sum(r['fields']==[k]for r in q)
        row['fallbacks']=sum(r['fallback']for r in q)
        stats.append(row)
    with (root/'results.csv').open('w',newline='')as out:
        writer=csv.DictWriter(out,fieldnames=list(stats[0]));writer.writeheader();writer.writerows(stats)
if __name__=='__main__':
    root=here/('archive' if '--summary' in sys.argv else 'rerun')
    if '--check' in sys.argv:print(checks())
    else:
        if '--summary' not in sys.argv:collect(root)
        summarize(root)
