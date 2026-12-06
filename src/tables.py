"""Generate the numerical bodies of Tables 2--5 from the measurement records."""
from pathlib import Path
from statistics import median
import json


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def read_lines(path):
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]


def phase_summary(raw):
    runs=read_lines(raw/"scales256_phases.jsonl")
    fields=("sample_witnesses_ns","finite_field_ns","radix_and_validation_ns",
            "representative_sort_and_write_ns","other_ns")
    assert len(runs)==9 and all(sum(r[k] for k in fields)==r["total_ns"] for r in runs)
    total=sum(r["total_ns"] for r in runs)
    return dict(runs=len(runs),median_seconds=median(r["total_ns"] for r in runs)/1e9,
                pooled_percent={k:100*sum(r[k] for r in runs)/total for k in fields})


def write_rows(tables, name, rows):
    lines = [" & ".join(map(str, row)) + r" \\" for row in rows]
    (tables / name).write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_table2(raw, tables):
    runs = read_json(raw / "E03.json")
    baselines = []
    for r in runs:
        if r["mode"]=="T" and r["seed"] in (55,63):
            b=r["baseline"]
            baselines.append([r["family"],r["n"],r["S"],b["heap"]["heap_key_comparisons"],
                b["row"]["merge_key_comparisons"],b["row"]["merges_read"],b["checked"]])
    write_rows(tables, "baselines.tex",baselines)
    timing=raw/"external_cpp.jsonl"
    if timing.is_file():
        family_order=("linear","outliers","scales","distinct")
        records=sorted(read_lines(timing),key=lambda r:(r["n"],family_order.index(r["family"])))
        assert len(records)==8 and all(r["checked"]==r["n"]**2 for r in records)
        write_rows(tables, "timings.tex",[[r["family"],r["n"],r["S"],f'{median(r["tree_ns"])/1e6:.2f}',
            f'{median(r["root_heap_ns"])/1e6:.2f}',f'{median(r["sort_all_ns"])/1e6:.2f}',
            f'{median(r["root_heap_ns"])/median(r["tree_ns"]):.2f}'] for r in records])
        layer_summary={}
        for r in read_lines(raw/"row_levels.jsonl"):
            experiment,=[x for x in records if (x["family"],x["n"])==(r["family"],r["n"])]
            assert r["S"]==experiment["S"] and r["input_sha256"]==experiment["input_sha256"]
            assert sum(r["levels"][:-1])==r["reads"] and r["levels"][-1]==r["S"]
            layer_summary[r["family"]]=dict(n=r["n"],reads=r["reads"],reads_per_output=r["reads"]/r["n"]**2)
        (tables/"merge_level_summary.json").write_text(json.dumps(layer_summary,indent=2)+"\n",encoding="utf-8")
    elif (tables/"timings.tex").is_file():
        (tables/"timings.tex").unlink()


def write_table3(raw, tables):
    batch=[]
    for run in read_json(raw/"E02.json"):
        ops=[run[k] for k in ("mv","tests","fallback")] if run["mode"]!="rational" else ["--"]*3
        batch.append([run["mode"],run["removed"],run["left"],run["root_differences"],*ops,run["checked"]])
    write_rows(tables, "batch.tex",batch)


def write_table4(raw, tables):
    runs=read_json(raw/"E03.json")
    large=read_lines(raw/"large_kernel.jsonl")
    # Present the two scale extensions before the deliberately colliding control.
    ordered=[r for r in runs if r["family"]!="collision"]+large+[r for r in runs if r["family"]=="collision"]
    paths, costs = [], []
    for r in ordered:
        family, mode, n, seed = r["family"],r["mode"],r["n"],r["seed"]
        if (family in ("blocks","scales") and seed==55) or (family=="collision" and mode=="T"):
            label=mode
            if family in ("blocks","scales") and mode=="T":
                peers=[p for p in ordered if p["family"]==family and p["n"]==n and p["mode"]==mode]
                if len(peers)==3 and all(p["sizes"][1]==p["S"] and p["counts"]["matrix_vector_calls"]==r["counts"]["matrix_vector_calls"] for p in peers):
                    label+="*"
            family_label=f"{family}-{n}" if r in large else family
            paths.append([family_label,label,r["S"],*r["sizes"],*(["--"]*(5-len(r["sizes"])))])
            costs.append([family_label,label,*[r["counts"].get(k,0) for k in
                ("matrix_vector_calls","sparse_row_visits","real_bucket_tests","fallbacks")]])
    write_rows(tables, "paths.tex",paths)
    write_rows(tables, "costs.tex",costs)


def write_table5(raw, tables):
    case=read_lines(raw/"cross_checks.jsonl")
    tags=read_json(raw/"tie_orders.json")
    fixed=read_lines(raw/"E01.jsonl")
    assert all(r["ok"] for r in case+tags+fixed)
    forced=[r for r in case if r["family"]=="mod2"]
    sizes={name:sum(r["family"]==name for r in case) for name in ("exhaustive","rational","mod2")}
    scale_count=len(case)-sum(sizes.values())
    rounds = read_lines(raw / "mod2_rounds.jsonl")
    assert [r["seed"] for r in rounds] == [r["seed"] for r in forced]
    rejected = sum(r["failed_prefixes"] for r in rounds)
    fallbacks = sum(r["round_fallbacks"] for r in rounds)
    assert rejected == sum(r["rejected"] for r in forced)
    cap, = {r["dimension_cap"] for r in rounds}
    triples=sum(r["checked"] for r in fixed)
    checks=[
        ("同值多根排列","Equal-root orders",len(tags),"全部与字典序参考相同","All match the tagged reference order"),
        ("独立交叉组","Independent cross-checks",len(case),f'{sizes["exhaustive"]} 穷举、{sizes["rational"]} 有理数、{len(forced)} 碰撞、{scale_count} 规模对照，全通过',
         f'{sizes["exhaustive"]} exhaustive, {sizes["rational"]} rational, {len(forced)} collision, {scale_count} scale cases; all pass'),
        ("其中：模 2 指纹碰撞测试","Of which: modulus-2 fingerprint collision tests",len(forced),f"每轮至多 {cap} 维，{rejected} 次前缀核验未通过，{fallbacks} 次整轮回退",f"Up to {cap} dims/round. {rejected} failed prefix checks, {fallbacks} round fallbacks."),
        ("固定轮数有理数输入","Fixed-round rational inputs",len(fixed),f"{triples} 个输出三元组逐项相同",f"All {triples} output triples match")]
    write_rows(tables, "checks_cn.tex",[[zh,n,zr] for zh,en,n,zr,er in checks])
    write_rows(tables, "checks_en.tex",[[en,n,er] for zh,en,n,zr,er in checks])


def write_phase_summaries(raw, tables):
    (tables/"phase_summary.json").write_text(json.dumps(phase_summary(raw),indent=2)+"\n",encoding="utf-8")
    phases=read_lines(raw/"large_phases.jsonl")
    keys=("sample_witnesses_ns","finite_field_ns","radix_and_validation_ns","representative_sort_and_write_ns")
    summary={}
    for n in (2048,4096):
        kernel,=[r for r in phases if r["n"]==n and r["method"]=="kernel"]
        heap,=[r for r in phases if r["n"]==n and r["method"]=="heap"]
        assert all(kernel[k]==heap[k] for k in ("checked","input_sha256","S"))
        initial=kernel["checked"]
        remaining=kernel["rounds"][0][3]
        assert kernel["rounds"][0][0]==initial and remaining>=kernel["S"]
        summary[str(n)]=dict(initial=initial,first_survivors=remaining,S=kernel["S"],
            percent_removed=100*(initial-remaining)/initial,seed=kernel["solver_seed"],
            kernel_seconds=kernel["total_ns"]/1e9,heap_seconds=heap["total_ns"]/1e9,
            phase_percent={k:100*kernel["counts"][k]/kernel["total_ns"] for k in keys})
    (tables/"large_phase_summary.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf-8")


TABLE_WRITERS = {2: write_table2, 3: write_table3, 4: write_table4, 5: write_table5}


def generate_table(number, raw, tables):
    tables.mkdir(parents=True, exist_ok=True)
    TABLE_WRITERS[number](raw, tables)


def generate(raw, tables):
    for number in TABLE_WRITERS:
        generate_table(number, raw, tables)
    write_phase_summaries(raw, tables)
