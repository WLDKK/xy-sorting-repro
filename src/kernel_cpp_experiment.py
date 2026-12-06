"""Compile policy T and the Table 2(b) heap together; verify and time identical tagged outputs."""
import argparse
import json
import os
import platform
import shutil
import subprocess
import sys
from hashlib import sha256
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
from benchmarks import ROOT, data_for
from families import two_scales
from large_profile import processor
from learn_equal_sums import solve

SIZES=(256,512,1024,4096)
FLAGS=["-O2","-std=c++17","-DNDEBUG","-DPAIR_SUM_NO_MAIN"]

def build(executable):
    compiler=shutil.which(os.environ.get("CXX","g++"))
    if not compiler:raise RuntimeError("Set CXX to a GCC- or Clang-compatible C++17 compiler.")
    subprocess.run([compiler,*FLAGS,str(ROOT/"kernel_benchmark.cpp"),str(ROOT/"pair_sum_benchmark.cpp"),
                    "-o",str(executable)],check=True)
    return subprocess.check_output([compiler,"--version"],text=True).splitlines()[0]

def check_implementations(exe):
    inputs=[([0],[0]),([7]*6,[-6]*6),([-3,-3,-1,0,4,6],[-8,-2,-2,-1,0,9]),
            (list(range(14)),list(range(14))),two_scales(48,9369,True)]
    rng=Random(1123)
    for n in range(2,30):
        inputs.append(tuple(sorted(rng.choices(range(-n,n+1),k=n)) for _ in range(2)))
    cases=0;fallbacks=0
    for k,(x,y) in enumerate(inputs):
        for forced in ((0,2) if k<7 else (0,)):
            seed=(55,1729,20261128)[k%3]
            limit=2 if forced else None
            budget=2 if forced else 8
            rec=json.loads(subprocess.check_output([str(exe),"--case",str(seed),str(forced),str(budget),
                                            str(limit if limit is not None else -1)],input=data_for(x,y)))
            ans,c,rounds=solve(x,y,seed=seed,ledger=True,round_limit=limit,max_primes=budget,
                               test_primes=[2] if forced else None)
            assert ans==sorted((a+b,i,j) for i,a in enumerate(x) for j,b in enumerate(y))
            assert (len(ans),c['distinct_output_values'])==(rec['checked'],rec['S'])
            assert rec['survivors']==[r[3] for r in rounds] and rec['training_rows']==[r[1] for r in rounds]
            assert rec['fields']==[r[2] for r in rounds]
            for key in ('matrix_vector_calls','sparse_row_visits','fallbacks'):
                assert rec[key]==c[key],(k,forced,key,rec[key],c[key])
            fallbacks+=rec['fallbacks'];cases+=1
    assert fallbacks>0
    return dict(cases=cases,fallbacks=fallbacks)

def timing_environment(compiler):
    sources = ("kernel_benchmark.cpp", "kernel_field.hpp", "pair_sum_benchmark.cpp", "tagged_output.hpp")
    return dict(compiler=compiler, flags=FLAGS, processor=processor(), platform=platform.platform(),
                source_sha256={name: sha256((ROOT / name).read_bytes()).hexdigest() for name in sources},
                input_family="scales", data_seed=9369, sizes=list(SIZES),
                solver_seeds=[55, 1729, 20261128], warmups_per_method_and_size=1,
                protocol="One thread. Each seed runs once with each method first. Timings include all output writes and exclude validation.")


def run(raw,smoke_only=False):
    raw=Path(raw);raw.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/("kernel_compare.exe" if os.name=="nt" else "kernel_compare")
        compiler=build(exe)
        smoke=check_implementations(exe)
        print(f"Matched Python and C++ on {smoke['cases']} cases, including {smoke['fallbacks']} fallbacks.",flush=True)
        if smoke_only:return
        with (raw / "kernel_cpp_environment.json").open("w", encoding="utf8") as stream:
            json.dump(timing_environment(compiler), stream, ensure_ascii=False, indent=2)
            stream.write("\n")
        with (raw/"kernel_cpp.jsonl").open("w", encoding="utf8") as log, \
                (raw/"kernel_cpp_runs.jsonl").open("w", encoding="utf8", newline="\n") as measurements:
            for n in SIZES:
                data=data_for(*two_scales(n,9369,True));digest=sha256(data).hexdigest()
                print(f"Paired native benchmark, scales-{n}",flush=True)
                records=subprocess.check_output([str(exe)],input=data).decode("utf-8").splitlines()
                assert len(records)==6
                for i,line in enumerate(records):
                    rec=json.loads(line);assert rec['checked']==n*n
                    rec.update(n=n,input_sha256=digest,ordinal=i+1)
                    measurements.write(json.dumps(rec,separators=(",",":"))+"\n")
                    rec.update(family="scales",data_seed=9369,compiler=compiler,flags=FLAGS,
                               processor=processor(),platform=platform.platform())
                    log.write(json.dumps(rec,separators=(",",":"))+"\n");log.flush()
                print(f"  six pairs checked; S={rec['S']}",flush=True)
if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("--raw",type=Path,required=True)
    parser.add_argument("--smoke-only",action="store_true")
    args=parser.parse_args();run(args.raw,args.smoke_only)
