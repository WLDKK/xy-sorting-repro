"""Fresh-process, single-threaded C++17 timings and peak resident memory.

Each setting uses the same 20 fixed pseudo-random solver seeds. Inputs are held
fixed throughout. Kernel, heap and tree all materialize and check the full output.
"""
import argparse
from collections import Counter
import csv
from hashlib import sha256
import json
from math import isqrt
import os
from pathlib import Path
import platform
from random import Random
import shutil
from statistics import median, quantiles
import subprocess
from tempfile import TemporaryDirectory

from benchmarks import data_for
from families import two_scales
from large_profile import processor

SRC = Path(__file__).resolve().parent
CASES = [('scales', n) for n in (256, 512, 1024, 4096)] + [('example1', n) for n in (256, 1024, 4096)]
SEEDS = tuple(Random(24590317).sample(range(1, 2**32), 20))
FLAGS = ['-O2', '-std=c++17', '-DNDEBUG']
CPP = ['kernel_benchmark.cpp', 'kernel_field.hpp', 'pair_sum_benchmark.cpp', 'tagged_output.hpp']

def axes(family,n):
    if family=='scales': return two_scales(n,9369,True)
    g=isqrt(n)
    if g*g!=n or n&(n-1): raise ValueError("Example 1 requires a power of four")
    return list(range(n)), [g*j for j in range(n)]

def methods(family,n):
    return ['kernel','heap','tree'] if family=='example1' or n==4096 else ['kernel','heap']

def execute(exe,args,data):
    return json.loads(subprocess.check_output([str(exe),*args],input=data))

def run(folder,resume):
    folder.mkdir(parents=True,exist_ok=True)
    timing=folder/'extended_native.jsonl'
    manifest=folder/'extended_native_manifest.json'
    levels=folder/'extended_example_levels.json'
    if not resume and any(p.exists() for p in (timing,manifest,levels)):
        raise SystemExit("Choose a new output directory, or use --resume.")
    compiler=shutil.which(os.environ.get('CXX','g++'))
    if not compiler: raise SystemExit("A C++17 GCC- or Clang-compatible compiler is required.")
    inputs={k:data_for(*axes(*k)) for k in CASES}
    digests={k:sha256(data).hexdigest() for k,data in inputs.items()}
    info=dict(compiler=subprocess.check_output([compiler,'--version'],text=True).splitlines()[0],
              processor=processor(),platform=platform.platform(),flags=FLAGS,solver_seeds=SEEDS,
              order_seed=248113,scales_input_seed=9369,
              source_sha256={name:sha256((SRC/name).read_bytes()).hexdigest() for name in CPP},
              input_sha256={f'{f}-{n}':digests[f,n] for f,n in CASES},
              peak_measure='PeakWorkingSetSize' if os.name=='nt' else 'ru_maxrss',
              protocol='One process per method and seed; full materialized triples; algorithm timing excludes input and validation; peak includes output, sampled before validation.')
    encoded=json.dumps(info,ensure_ascii=False,indent=2)+'\n'
    if manifest.exists() and manifest.read_text('utf8')!=encoded:raise ValueError("Experiment settings changed")
    manifest.write_text(encoded,encoding='utf8')
    completed=set()
    for ln in (timing.read_text('utf8').splitlines() if timing.exists() else []):
        a=json.loads(ln);key=(a['family'],a['n'],a['seed'],a['method'])
        assert key not in completed and a['checked']==a['n']**2 and a['input_sha256']==digests[a['family'],a['n']]
        completed.add(key)
    schedule_rng=Random(info['order_seed']);jobs=[]
    for seed in SEEDS:
        cases=list(CASES);schedule_rng.shuffle(cases)
        for f,n in cases:
            order=methods(f,n);schedule_rng.shuffle(order)
            jobs.extend((f,n,seed,method) for method in order)
    with TemporaryDirectory() as tmp:
        ext='.exe' if os.name=='nt' else ''
        runner=Path(tmp)/('study'+ext);catalog=Path(tmp)/('catalog'+ext)
        subprocess.run([compiler,*FLAGS,'-DPAIR_SUM_NO_MAIN',str(SRC/CPP[0]),str(SRC/CPP[2]),'-o',str(runner)],check=True)
        subprocess.run([compiler,*FLAGS,str(SRC/CPP[2]),'-o',str(catalog)],check=True)
        if not levels.exists():
            stats=[]
            for f,n in CASES:
                if f=='example1':
                    a=execute(catalog,['--levels'],inputs[f,n]);a.update(n=n,family=f,input_sha256=digests[f,n])
                    assert a['S']==n+isqrt(n)*(n-1) and a['reads']==sum(a['levels'][:-1])
                    stats.append(a)
            levels.write_text(json.dumps(stats,indent=2)+'\n',encoding='utf8')
        for f,n in CASES:
            for method in methods(f,n):execute(runner,['--isolated',method,'843'],inputs[f,n])
        with timing.open('a',encoding='utf8',newline='\n') as stream:
            for ordinal,(f,n,seed,method) in enumerate(jobs,1):
                if (f,n,seed,method) in completed:continue
                a=execute(runner,['--isolated',method,str(seed)],inputs[f,n])
                assert a['checked']==n*n and a['method']==method and a['seed']==seed
                assert a['peak_resident_bytes']>=a['startup_peak_bytes'] and a['output_bytes']>0
                if f=='example1':assert a['S']==n+isqrt(n)*(n-1)
                a.update(family=f,n=n,ordinal=ordinal,input_sha256=digests[f,n])
                stream.write(json.dumps(a,separators=(',',':'))+'\n');stream.flush()
                if ordinal%15==0:print(f'{ordinal}/{len(jobs)} measurements verified',flush=True)
    summarize(folder,folder/'extended_summary.csv')

def summarize(folder,dest):
    rec=[json.loads(ln) for ln in (folder/'extended_native.jsonl').read_text('utf8').splitlines() if ln]
    expected={(f,n,seed,method) for f,n in CASES for seed in SEEDS for method in methods(f,n)}
    assert len(rec)==len(expected) and expected=={(r['family'],r['n'],r['seed'],r['method']) for r in rec}
    level={a['n']:a for a in json.loads((folder/'extended_example_levels.json').read_text('utf8'))}
    rows=[]
    for f,n in CASES:
        group=[r for r in rec if (r['family'],r['n'])==(f,n)];support={r['S'] for r in group};assert len(support)==1
        for method in methods(f,n):
            a=[r for r in group if r['method']==method];assert len(a)==len(SEEDS)==20 and all(r['checked']==n*n for r in a)
            sec=[r['time_ns']/1e9 for r in a];q1,_,q3=quantiles(sec,n=4,method='inclusive')
            result=dict(family=f,n=n,method=method,S=next(iter(support)),samples=len(a),median_s=median(sec),q1_s=q1,q3_s=q3,
                        iqr_s=q3-q1,median_peak_MiB=median(r['peak_resident_bytes']/2**20 for r in a),
                        output_MiB=a[0]['output_bytes']/2**20,reads_per_item=level[n]['reads']/n**2 if f=='example1' and method=='tree' else '',
                        first_exact='',first_min='',first_median='',first_max='',first_fields='',all_round_fields='')
            if method=='kernel':
                survivors=[r['survivors'][0] for r in a]
                result.update(first_exact=sum(r['survivors'][0]==r['S'] for r in a),first_min=min(survivors),first_median=median(survivors),first_max=max(survivors),
                              first_fields=json.dumps(dict(sorted(Counter(r['fields'][0] for r in a).items()))),
                              all_round_fields=json.dumps(dict(sorted(Counter(v for r in a for v in r['fields']).items()))))
            rows.append(result)
    dest.parent.mkdir(parents=True,exist_ok=True)
    with dest.open('w',encoding='utf8',newline='') as file:
        writer=csv.DictWriter(file,fieldnames=rows[0],lineterminator='\n');writer.writeheader();writer.writerows(rows)
    return rows


def write_extended_tables(raw, destination, check_archive=False):
    """Rebuild the complete summary and the seven kernel rows of supplementary Table 6."""
    rebuilt = destination / "extended_summary.csv"
    rows = summarize(raw, rebuilt)
    if check_archive:
        stored = raw / "extended_summary.csv"
        if stored.read_text(encoding="utf8") != rebuilt.read_text(encoding="utf8"):
            raise ValueError("raw/extended_summary.csv differs from the summary of extended_native.jsonl")
    lines = []
    for row in rows:
        if row["method"] != "kernel":
            continue
        fields = json.loads(row["first_fields"])
        samples = row["samples"]
        if fields.get("1", 0) + fields.get("2", 0) != samples:
            raise ValueError("First-round prime counts do not fit Table 6")
        cells = [row["family"], row["n"], row["S"],
                 f"{row['first_exact']} / {samples}", f"{fields.get('1', 0)} / {fields.get('2', 0)}",
                 f"{row['median_s']:.4f}", f"{row['q1_s']:.4f}--{row['q3_s']:.4f}", f"{row['iqr_s']:.4f}"]
        lines.append(" & ".join(map(str, cells)) + r" \\")
    (destination / "table6-rows.tex").write_bytes(("\n".join(lines) + "\n").encode("utf8"))

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('operation',choices=('run','summary'))
    ap.add_argument('--raw',required=True,type=Path)
    ap.add_argument('--out',type=Path)
    ap.add_argument('--resume',action='store_true')
    args=ap.parse_args()
    if args.operation=='run':run(args.raw,args.resume)
    else:summarize(args.raw,args.out or args.raw/'extended_summary.csv')
