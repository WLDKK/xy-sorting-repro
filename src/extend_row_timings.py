"""Complete the smaller-n points of Figure 2 using the Table 2(b) benchmark."""
import json,os,platform,shutil,subprocess
from hashlib import sha256
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
from benchmarks import ROOT,SEED,check_record,data_for,instance

def run(destination):
    compiler=shutil.which(os.environ.get("CXX","g++"))
    if not compiler:raise RuntimeError("A C++17 compiler is required")
    version=subprocess.check_output([compiler,"--version"],text=True).splitlines()[0]
    flags=["-O2","-std=c++17","-DNDEBUG"]
    cases=[(n,f) for n in (512,1024) for f in ("linear","outliers","scales")]
    Random(1130).shuffle(cases)
    with TemporaryDirectory() as tmp, Path(destination).open("w",encoding="utf-8") as out:
        exe=Path(tmp)/("compare.exe" if os.name=="nt" else "compare")
        subprocess.run([compiler,*flags,str(ROOT/"pair_sum_benchmark.cpp"),"-o",str(exe)],check=True)
        for n,family in cases:
            data=data_for(*instance(n,family))
            record=json.loads(subprocess.check_output([str(exe)],input=data));check_record(record,n)
            record.update(n=n,family=family,data_seed=SEED,input_sha256=sha256(data).hexdigest(),
                          compiler=version,flags=flags,processor=platform.processor(),platform=platform.platform(),
                          repetitions=12,warmup_per_method=1,method_order="all six permutations, twice")
            out.write(json.dumps(record,separators=(",",":"))+"\n");out.flush()
            print(f"Figure 2 {family} n={n} verified",flush=True)
if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    run(parser.parse_args().output)
