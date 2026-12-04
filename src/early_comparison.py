"""Paired fixed-round/early-stop measurements on identical two-scale inputs."""
import argparse
import gc
import hashlib
import json
import platform
import subprocess
import sys
from pathlib import Path
from time import perf_counter_ns

from families import two_scales
from large_profile import check_all, encode, processor
from learn_equal_sums import paper_rounds, solve
from scaling import DATA_SEED, SOLVER_SEEDS

def measure(n, seed, policy):
    settings=dict(seed=seed,use_field=True,use_observed=True,early_stop=policy=="E",ledger=True,timing=True)
    warm=two_scales(64,DATA_SEED,True)
    warm_output=solve(*warm,**settings)[0]
    assert check_all(warm_output,*warm)>0
    del warm_output
    x,y=two_scales(n,DATA_SEED,True)
    gc.collect()
    start=perf_counter_ns()
    answer,counts,rounds=solve(x,y,**settings)
    elapsed=perf_counter_ns()-start
    support=check_all(answer,x,y)
    assert support==counts["distinct_output_values"]
    if policy=="B":assert len(rounds)==paper_rounds(n)
    if policy=="E" and len(rounds)<paper_rounds(n):
        criterion="sampled singletons" if rounds and rounds[-1][-1]=="singleton" else "representative threshold"
    else:criterion="fixed-round budget"
    return dict(n=n,policy=policy,data_seed=DATA_SEED,solver_seed=seed,
                input_sha256=hashlib.sha256(encode(x,y)).hexdigest(),checked=len(answer),S=support,
                total_ns=elapsed,rounds=rounds,stop=criterion,counts=dict(counts),
                processor=processor(),python=platform.python_version())

def jobs():
    # Alternate execution order for the smaller pairs. The large comparison uses one paired seed.
    for n in (512,1024,4096):
        for i,seed in enumerate(SOLVER_SEEDS[:1] if n==4096 else SOLVER_SEEDS):
            order=("E","B") if (i+(n==1024))%2==0 else ("B","E")
            for policy in order:yield n,seed,policy

def run(destination):
    destination=Path(destination)
    destination.parent.mkdir(parents=True,exist_ok=True)
    with destination.open("w",encoding="utf-8") as log:
        for n,seed,policy in jobs():
            print(f"scales-{n} {policy} seed={seed} started",flush=True)
            raw=subprocess.check_output([sys.executable,__file__,"--case",str(n),str(seed),policy],text=True)
            r=json.loads(raw)
            log.write(json.dumps(r,separators=(",",":"))+"\n");log.flush()
            print(f"  {r['total_ns']/1e9:.3f} s; {r['counts'].get('matrix_vector_calls',0)} sparse products; {r['stop']}",flush=True)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case",nargs=3,metavar=("N","SEED","POLICY"))
    parser.add_argument("--output",type=Path,default=Path("results/paired_early.jsonl"))
    args=parser.parse_args()
    if args.case:
        size,seed,policy=args.case
        if policy not in ("B","E"):parser.error("POLICY must be B or E")
        print(json.dumps(measure(int(size),int(seed),policy),separators=(",",":")))
    else:run(args.output)
