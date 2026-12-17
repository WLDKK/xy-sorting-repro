"""Read-only replay checks. No benchmark rerun. Requires the standard library only."""
from pathlib import Path
import re,csv,json,hashlib,sys
from collections import Counter
from statistics import median,quantiles
root=Path(__file__).resolve().parent
if not __debug__:raise SystemExit('Enable Python assertions')
def csv_rows(p):
    with (root/p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def raw(p):return json.loads((root/p).read_text('utf-8-sig'))
def logs(p):return [json.loads(line) for line in (root/p).read_text(encoding='utf-8-sig').splitlines() if line]
def eq(a,b):assert abs(float(a)-float(b))<1e-7,(a,b)
def validaterows(filename,number,rows):
    item=(root/'paper/en/experiments.tex').read_text(encoding='utf8')
    for row in rows:
        assert ' & '.join(map(str,row)) in [t.strip().removesuffix(r'\\').rstrip() for t in item.splitlines()],(filename,row)
    print('Table',number,len(rows),'data rows match')
data=raw('../raw/E03.json')
b=[]
for r in data:
    if r['mode']=='T' and r['seed'] in (55,63):
        z=r['baseline'];b.append([r['family'],r['n'],r['S'],z['heap']['heap_key_comparisons'],z['row']['merge_key_comparisons'],z['row']['merges_read'],z['checked']])
assert len(b)==5
for r in logs('../raw/external_cpp.jsonl'):
    y,h,z=[median(r[k])/1e6 for k in ('tree_ns','root_heap_ns','sort_all_ns')]
    b.append([r['family'],r['n'],r['S']]+[f'{a:.2f}' for a in (y,h,z,h/y)])
assert len(b)==13
validaterows('table2.tex',2,b)
axis=raw('../raw/axis_levels.json')
assert [round(r['x_rows']['reads']/r['n']**2,2)for r in axis if r['family']=='original']==[5.88,6.94,7.97]
assert round(axis[2]['y_rows']['reads']/4096**2,2)==2.16
for r in logs('../raw/integer_baselines.jsonl'):
    med={k:median(dict(t)[k] for t in r['runs'])/1e6 for k in ('tree','radix')}
    assert med['radix']<med['tree']
    if (r['family'],r['n'])==('linear',4096):
        assert [round(med[k],2) for k in ('tree','radix')]==[520.32,231.02]
        assert round(median(dict(t)['counting']for t in r['runs'])/1e6,2)==129.06
b=[]
for t in raw('../raw/E02.json'):
    assert t['inputs']==12544 and t['S']==6648 and t['draws']==672 and t['rows']==311 and t['scans']==634 and t['rational_rank']==194
    b.append([t[k]for k in ('mode','removed','left','root_differences')]+([t[k]for k in ('mv','tests','fallback')] if t['mode']!='rational' else ['--']*3)+[t['checked']])
validaterows('control.tex',3,b)
a=csv_rows('validation/paired_runs.csv')
assert len(a)==72 and sum(int(r['R'])<int(r['R0']) for r in a)==63
assert Counter(r['fields']for r in a)=={'1':45,'2':27}
assert Counter(r['fields0']for r in a)=={'1':1,'2':68,'3':3}
def label(n):return {'original':'Original','progressions':'Original','symmetric':'Symmetric'}.get(n,n)
b=[]
for row in csv_rows('validation/paired_summary.csv'):
    q=[r for r in a if (r['case'],r['n'])==(row['case'],row['n'])]
    assert {int(r['seed'])for r in q}==set(range(55,64))
    for k in ['listed','forest','R0','R','comparisons0','comparisons']:eq(row[k],median(int(r[k])for r in q))
    assert int(row['exact_R'])==sum(r['R']==r['S']for r in q)
    b.append([label(row['case'])]+[row[k]for k in ['n','S','T','listed','forest','R0','R']]+[row['exact_R']+'/9'])
validaterows('pairedtab.tex',4,b)
assert raw('checks.json')==raw('validation/verify_rerun.json')
s=raw('validation/independent.json')
for k in ['mark_sets','candidate_groups','weight_three','support_pairs']:assert s[k]==raw('validation/verify_rerun.json')['structural'][k]
sys.path.insert(0,str(root/'bench'))
import run
x=logs('bench/archive/observations.jsonl')
assert len(x)==410 and sum(t['checked']for t in x if t['phase']!='warmup')==1419986432
assert all(r['checked']==r['n']**2 and r['ns']>0 for r in x)
from decimal import Decimal,ROUND_HALF_UP
def f(a):return str(Decimal(str(a)).quantize(Decimal('0.01'),rounding=ROUND_HALF_UP))
one=[];two=[]
for row in csv_rows('bench/archive/results.csv'):
    fam,n=row['case'],int(row['n'])
    rows=[r for r in x if (r['case'],r['n'])==(fam,n)]
    assert len(rows)==41 and {r['S'] for r in rows}=={int(row['S'])}
    for plan,phase in [(run.schedule,'paired'),([(s,'F')for s in range(55,75)],'seeds')]:
        h=hashlib.sha256(run.data(*run.instance(fam,n),plan)).hexdigest()
        sub=[r for r in rows if r['phase']==phase or (phase=='paired' and r['phase']=='warmup')]
        assert {(r['input_sha256'])for r in sub}=={h}
        assert [(r['seed'],r['method'])for r in sub]==[(s,t)for s,order in plan for t in order]
    times=[]
    for k in 'HMF':
        g=[r for r in rows if r['phase']=='paired' and r['method']==k]
        assert len(g)==6
        v=median(r['ns']for r in g)/1e6
        eq(v,row[k+'_ms']);times.append(v)
        if k=='F':
            for q in ['field','group','forest','sample','finish']:
                eq(row[q+'_pct'],100*sum(a[q+'_ns']for a in g)/sum(a['ns']for a in g))
    H,M,F=times
    eq(M/F,row['M_F']);eq(F/H,row['F_H'])
    one.append([label(fam),n,row['S'],f(H),f(M),f(F),f(M/F),f(F/H)])
    b=[r for r in rows if r['phase']=='seeds']
    rs=[r['R'][0]for r in b]
    assert int(row['at_S'])==rs.count(int(row['S']))
    assert [min(rs),median(rs),max(rs)]==[float(row[k]) for k in ('min_R','R','max_R')]
    count=Counter(r['fields'][0]for r in b)
    assert not any(r['fallback'] for r in b)
    for k in range(1,9):eq(row['dims'+str(k)],count[k])
    ts=[r['ns']/1e6 for r in b]
    u,v,w=quantiles(ts,method='inclusive')
    eq(row['iqr_ms'],w-u);eq(row['F20_ms'],v)
    two.append([label(fam),n,row['at_S']+'/20',row['R'].removesuffix('.0'),row['min_R']+'--'+row['max_R'],'/'.join(map(str,[count[1],count[2],count[3]])),f(row['F20_ms']),f(row['iqr_ms'])])
    if n==4096 and fam=='original':
        assert [round(median(r['ns'] for r in b if r['fields']==[k])/1e9,2) for k in [1,2]]==[4.12,6.93]
validaterows('native.tex',5,one)
validaterows('robust.tex',6,two)
print('All checks passed. 72 paired comparisons, 410 native runs including 30 warm-ups.')
