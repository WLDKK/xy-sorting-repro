"""Reconstruct publication figures, early-stop comparisons and native paired timings."""
import csv
import json
from pathlib import Path
from statistics import median
from tables import phase_summary,read_json,read_lines
from scaling import PHASE_KEYS

CPP_PHASES = ("sampling_ns", "field_ns", "grouping_ns", "finish_ns")


def cpp_phase_percent(runs):
    """Pool nanoseconds before dividing by the prototype's total time at each size."""
    total = sum(row["kernel_ns"] for row in runs)
    parts = {key: sum(row[key] for row in runs) for key in CPP_PHASES}
    assert total > 0 and all(sum(row[k] for k in CPP_PHASES) <= row["kernel_ns"] for row in runs)
    parts["other_ns"] = total - sum(parts.values())
    return {key: 100 * value / total for key, value in parts.items()}


def plot_data(raw):
    raw=Path(raw)
    runs=read_json(raw/"E03.json")
    tracks=[dict(family=r["family"],policy=r["mode"],seed=r["seed"],counts=r["sizes"],
                 percent=[100*v/r["sizes"][0] for v in r["sizes"]])
            for r in runs if r["family"] in ("blocks","scales") and r["seed"]==55 and r["mode"] in ("T","D")]
    assert len(tracks)==4
    small=phase_summary(raw)
    large,=[r for r in read_lines(raw/"large_phases.jsonl") if r["n"]==4096 and r["method"]=="kernel"]
    total=large["total_ns"];parts={k:large["counts"][k] for k in PHASE_KEYS}
    parts["other_ns"]=total-sum(parts.values())
    phases=[dict(implementation="CPython",n=256,runs=small["runs"],percent=small["pooled_percent"]),
            dict(implementation="CPython",n=4096,runs=1,percent={k:100*v/total for k,v in parts.items()})]
    if (raw/"kernel_cpp.jsonl").is_file():
        measurements=read_lines(raw/"kernel_cpp.jsonl")
        for size in (256,4096):
            runs=[row for row in measurements if row["n"]==size]
            assert len(runs)==6 and len({row["input_sha256"] for row in runs})==1
            assert {row["seed"] for row in runs}=={55,1729,20261128}
            percentages=cpp_phase_percent(runs)
            percent={key:percentages[cpp] for key,cpp in zip((*PHASE_KEYS,"other_ns"),(*CPP_PHASES,"other_ns"))}
            phases.append(dict(implementation="C++17",n=size,runs=len(runs),percent=percent))
    for r in phases:assert min(r["percent"].values())>=0 and abs(sum(r["percent"].values())-100)<1.e-8
    points=[]
    if (raw/"figure_row_timings.jsonl").is_file() and (raw/"external_cpp.jsonl").is_file():
        records=read_lines(raw/"figure_row_timings.jsonl")+read_lines(raw/"external_cpp.jsonl")
        for n in (512,1024,2048,4096):
            for family in ("linear","outliers","scales"):
                r,=[x for x in records if x["n"]==n and x["family"]==family]
                assert r["checked"]==n*n and len(r["tree_ns"])==len(r["root_heap_ns"])==12
                tree=median(r["tree_ns"]);heap=median(r["root_heap_ns"])
                points.append(dict(n=n,family=family,S=r["S"],tree_ms=tree/1.e6,heap_ms=heap/1.e6,speedup=heap/tree))
    return dict(row_merge=points,representatives=tracks,phase_shares=phases)

def paired_early(raw):
    groups=[]
    logs=read_lines(Path(raw)/"paired_early.jsonl")
    for n in (512,1024,4096):
        times={m:[] for m in ("B","E")};products={m:[] for m in times};ratios=[];stops=[]
        seeds=(55,) if n==4096 else (55,1729,20261128)
        for seed in seeds:
            pair={r["policy"]:r for r in logs if r["n"]==n and r["solver_seed"]==seed}
            b,e=pair["B"],pair["E"]
            assert b["input_sha256"]==e["input_sha256"] and b["S"]==e["S"]
            assert b["rounds"][0]==e["rounds"][0] and b["checked"]==e["checked"]==n*n
            assert len(b["rounds"])==4 and len(e["rounds"])<=4
            for policy,r in pair.items():
                times[policy].append(r["total_ns"]);products[policy].append(r["counts"]["matrix_vector_calls"])
            ratios.append(100*(1-e["total_ns"]/b["total_ns"]));stops.append(e["stop"])
        groups.append(dict(n=n,paired_seeds=len(seeds),B_seconds=median(times["B"])/1e9,
            E_seconds=median(times["E"])/1e9,median_paired_reduction_percent=median(ratios),
            B_products=products["B"],E_products=products["E"],E_stops=stops))
    assert len(logs)==14
    return groups

def native_times(raw):
    logs=read_lines(Path(raw)/"kernel_cpp.jsonl");result=[]
    ref=read_json(Path(raw)/"E03.json")+read_lines(Path(raw)/"large_kernel.jsonl")
    archived=read_lines(Path(raw)/"large_phases.jsonl")
    for n in (256,512,1024,4096):
        rs=[r for r in logs if r["n"]==n]
        assert len(rs)==6 and len({r["input_sha256"] for r in rs})==1
        for seed in (55,1729,20261128):
            pair=[r for r in rs if r["seed"]==seed]
            assert len(pair)==2 and sorted(r["heap_first"] for r in pair)==[False,True]
            assert pair[0]["survivors"]==pair[1]["survivors"] and pair[0]["fields"]==pair[1]["fields"]
        for r in rs:
            assert r["checked"]==n*n and r["S"]<=r["survivors"][-1]
            assert sum(r[k] for k in ("sampling_ns","field_ns","grouping_ns","finish_ns"))<=r["kernel_ns"]
            if n<=1024:
                py,=[x for x in ref if x["n"]==n and x["mode"]=="T" and x["seed"]==r["seed"]]
                assert py["sizes"][1:]==r["survivors"] and py["counts"]["matrix_vector_calls"]==r["matrix_vector_calls"]
                if "input_sha256" in py:assert py["input_sha256"]==r["input_sha256"]
            elif r["seed"]==55:
                py,=[x for x in archived if x["n"]==n and x["method"]=="kernel"]
                assert py["input_sha256"]==r["input_sha256"] and [h[3] for h in py["rounds"]]==r["survivors"]
                assert py["counts"]["matrix_vector_calls"]==r["matrix_vector_calls"]
        t=median(r["kernel_ns"] for r in rs);h=median(r["heap_ns"] for r in rs)
        pooled=cpp_phase_percent(rs)
        phase_percent={key.removesuffix("_ns")+"_percent":pooled[key] for key in CPP_PHASES}
        result.append(dict(n=n,pairs=len(rs),kernel_ms=t/1.e6,heap_ms=h/1.e6,kernel_over_heap=t/h,
            S=rs[0]["S"],min_kernel_ms=min(r["kernel_ns"] for r in rs)/1.e6,max_kernel_ms=max(r["kernel_ns"] for r in rs)/1.e6,
            **phase_percent,other_percent=pooled["other_ns"]))
    assert len(logs)==24
    return result

def export(raw,output):
    raw,output=Path(raw),Path(output);output.mkdir(parents=True,exist_ok=True)
    data=plot_data(raw)
    (output/"figure_data.json").write_text(json.dumps(data,indent=2)+"\n",encoding="utf-8")
    for filename,query,output_name in [
            ("paired_early.jsonl",paired_early,"paired_early"),("kernel_cpp.jsonl",native_times,"kernel_cpp")]:
        if (raw/filename).is_file():
            values=query(raw)
            with (output/(output_name+".csv")).open("w",encoding="utf8",newline="") as f:
                writer=csv.DictWriter(f,fieldnames=values[0]);writer.writeheader();writer.writerows(values)
