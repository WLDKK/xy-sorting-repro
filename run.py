"""Reproduce Tables 2--5, Figures 2--3, and the paired early-stop and native benchmarks."""
import argparse
import json
import platform
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/"src"))
from experiments import new_cases, shared_batch, trajectories
from output_checks import check_examples, cross_checks, tie_orders
from scaling import kernel_counts, phase_profile, PHASE_KEYS
from benchmarks import run as cpp_benchmarks
from integer_baselines import run as integer_benchmarks, summarize as summarize_integers
from large_profile import run_python
from tables import generate, generate_table, read_json, read_lines
from early_comparison import run as early_benchmarks
from extend_row_timings import run as smaller_row_benchmarks
from kernel_cpp_experiment import run as kernel_benchmarks
from study_results import export as export_studies
from extended_native import run as run_extended, summarize as summarize_extended
from extra_cases import run as run_extra_cases, summarize as summarize_extra
from comparison.compare import run as run_kernel_ab, write_summary as summarize_kernel_ab


def comparable(value, same_python):
    if isinstance(value,list):
        return [comparable(item,same_python) for item in value]
    if isinstance(value,dict):
        ignore=set() if same_python else {"representative_sort_tests","sample_query_sort_tests"}
        return {k:comparable(v,same_python) for k,v in value.items() if not k.endswith("_ns") and k not in ignore}
    return value


def compare_count_logs(raw, archived, names):
    same_python=platform.python_version()==read_json(archived/"environment.json")["python"].split()[0]
    for name in names:
        loader=read_lines if name.endswith(".jsonl") else read_json
        assert comparable(loader(raw/name),same_python)==comparable(loader(archived/name),same_python),name


def compare_cpp_records(raw, archived):
    recorded=read_lines(archived/"external_cpp.jsonl")
    current=read_lines(raw/"external_cpp.jsonl")
    assert len(recorded)==len(current)==8
    for ref,cur in zip(recorded,current):
        assert all(ref[k]==cur[k] for k in ("n","family","data_seed","S","input_sha256",
                                            "checked","repetitions","warmup_per_method","method_order"))
        for k in ("tree_ns","root_heap_ns","sort_all_ns"):
            assert len(cur[k])==12 and min(cur[k])>0
    assert read_lines(raw/"row_levels.jsonl")==read_lines(archived/"row_levels.jsonl")


def compare_records(raw, archived, include_cpp):
    same_python=platform.python_version()==read_json(archived/"environment.json")["python"].split()[0]
    compare_count_logs(raw, archived, ["E01.jsonl","E02.json","E02-batch.json","E03.json",
                                       "cross_checks.jsonl","mod2_rounds.jsonl","tie_orders.json","large_kernel.jsonl"])
    measured=read_lines(raw/"scales256_phases.jsonl")
    original=read_lines(archived/"scales256_phases.jsonl")
    assert len(measured)==len(original)==9
    for a,b in zip(measured,original):
        assert all(a[k]==b[k] for k in ("family","n","mode","data_seed","seed","repeat","input_sha256","S","survivors","checked","matrix_vector_calls"))
        assert min(a[k] for k in PHASE_KEYS)>0 and a["other_ns"]>=0
        assert sum(a[k] for k in PHASE_KEYS)+a["other_ns"]==a["total_ns"]
    measured=read_lines(raw/"large_phases.jsonl")
    original=read_lines(archived/"large_phases.jsonl")
    assert len(measured)==len(original)==4
    for ref,cur in zip(original,measured):
        assert all(ref[k]==cur[k] for k in ("n","method","family","data_seed","solver_seed",
                                           "input_sha256","checked","S","rounds"))
        assert comparable(ref["counts"],same_python)==comparable(cur["counts"],same_python)
        assert cur["total_ns"]>0 and cur["peak_rss_bytes"]>0
        if cur["method"]=="kernel":
            assert all(cur["counts"][k]>0 for k in PHASE_KEYS)
            assert sum(cur["counts"][k] for k in PHASE_KEYS)<=cur["total_ns"]
    if include_cpp:
        compare_cpp_records(raw, archived)


def publish_results(raw, tables, target):
    for folder in (raw, tables):
        dest = target / folder.name
        dest.mkdir(parents=True, exist_ok=True)
        for file in folder.iterdir():
            file.replace(dest / file.name)


def repeat_table(number, archived, results):
    target = results / f"table-{number}"
    with TemporaryDirectory(dir=results) as tmp:
        raw = Path(tmp) / "raw"
        raw.mkdir()
        if number == 2:
            trajectories(raw)
            cpp_benchmarks(raw / "external_cpp.jsonl")
            integer_benchmarks(raw / "integer_baselines.jsonl")
            compare_count_logs(raw, archived, ["E03.json"])
            compare_cpp_records(raw, archived)
        elif number == 3:
            shared_batch(raw)
            compare_count_logs(raw, archived, ["E02-batch.json", "E02.json"])
        elif number == 4:
            trajectories(raw)
            kernel_counts(raw)
            compare_count_logs(raw, archived, ["E03.json", "large_kernel.jsonl"])
        else:
            check_examples()
            tie_orders(raw)
            cross_checks(raw)
            new_cases(raw)
            compare_count_logs(raw, archived, ["tie_orders.json", "cross_checks.jsonl", "mod2_rounds.jsonl", "E01.jsonl"])
        tables = Path(tmp) / "tables"
        generate_table(number, raw, tables)
        if number == 2:
            summarize_integers(raw/"integer_baselines.jsonl", tables/"integer_baselines.csv")
        publish_results(raw, tables, target)
    print(f"Table {number} reproduced and checked. Results: {target.relative_to(ROOT)}")


def main():
    args=argparse.ArgumentParser()
    modes=args.add_mutually_exclusive_group()
    modes.add_argument("--tables-only",action="store_true",help="Build all tables from the supplied raw records.")
    modes.add_argument("--counts-only",action="store_true",help="Repeat all experiments except C++ timings.")
    modes.add_argument("--extended",action="store_true",help="Run only the fresh-process, 20-seed C++17 study.")
    modes.add_argument("--table", type=int, choices=(2, 3, 4, 5),
                       help="Rerun the experiments for one manuscript table and check against the archived records.")
    opt=args.parse_args()
    if not __debug__:
        raise SystemExit("Run without -O so the correctness checks remain active.")
    archive=ROOT/"raw"
    result=ROOT/"results"
    result.mkdir(exist_ok=True)
    if opt.extended:
        with TemporaryDirectory(dir=result) as tmp:
            raw=Path(tmp)/"raw"
            run_extended(raw,False)
            checked=Path(tmp)/"summary"
            summarize_extended(raw,checked/"extended_summary.csv")
            publish_results(raw,checked,result/"extended")
        return
    if opt.table is not None:
        repeat_table(opt.table, archive, result)
        return
    if opt.tables_only:
        generate(archive,result/"tables_from_archive")
        summarize_integers(archive/"integer_baselines.jsonl", result/"tables_from_archive"/"integer_baselines.csv")
        export_studies(archive,result/"tables_from_archive")
        summarize_extended(archive,result/"tables_from_archive"/"extended_summary.csv")
        summarize_extra(archive,result/"tables_from_archive"/"extra_summary.json")
        summarize_kernel_ab(ROOT/"comparison/raw/kernel_ab_pairs.jsonl", result/"tables_from_archive"/"kernel_ab_summary.json")
        print("Tables, figure data and paired timing summaries written to results/tables_from_archive.")
        return
    include_cpp=not opt.counts_only
    with TemporaryDirectory(dir=result) as tmp:
        stage=Path(tmp)
        raw=stage/"raw";raw.mkdir()
        env=dict(python=sys.version,system=platform.platform(),machine=platform.machine(),processor=platform.processor())
        (raw/"environment.json").write_text(json.dumps(env,indent=1)+"\n",encoding="utf-8")
        check_examples()
        print("Checking tagged outputs and rational inputs...",flush=True)
        tie_orders(raw);cross_checks(raw);new_cases(raw)
        print("Comparing the common sample and reproducing round counts...",flush=True)
        shared_batch(raw);trajectories(raw);kernel_counts(raw)
        print("Measuring four phases on the baseline two-scale input (n=256)...",flush=True)
        phase_profile(raw)
        print("Timing the fixed-round CPython implementation and heap at n=2048,4096...",flush=True)
        run_python(raw)
        print("Measuring fixed B and early-stop E on matched inputs and seeds...",flush=True)
        early_benchmarks(raw/"paired_early.jsonl")
        if include_cpp:
            print("Timing three C++ methods and checking the merge levels...",flush=True)
            cpp_benchmarks(raw/"external_cpp.jsonl")
            print("Timing the signed-integer sorting controls on the same inputs...", flush=True)
            integer_benchmarks(raw/"integer_baselines.jsonl")
            smaller_row_benchmarks(raw/"figure_row_timings.jsonl")
            kernel_benchmarks(raw)
            run_kernel_ab(raw)
            run_extended(raw,False)
        print("Checking half-budget samples, the rare equality, and merge direction...", flush=True)
        run_extra_cases(raw, include_cpp=include_cpp)
        extra_counts = ["half_budget_seeds.jsonl", "rare_rounds.json", "rare_seed_trials.jsonl"]
        if include_cpp:
            extra_counts.append("axis_levels.json")
        compare_count_logs(raw, archive, extra_counts)
        compare_records(raw,archive,include_cpp)
        extra_logs=["paired_early.jsonl"]+(["kernel_cpp.jsonl","figure_row_timings.jsonl"] if include_cpp else [])
        for file in extra_logs:
            x,y=read_lines(raw/file),read_lines(archive/file)
            assert len(x)==len(y),file
            for current,previous in zip(x,y):
                keys={"n","input_sha256","checked","S"}
                keys.update(k for k in ("policy","solver_seed","seed","rounds","stop","heap_first","survivors","fields",
                            "training_rows","matrix_vector_calls","sparse_row_visits","fallbacks","family") if k in previous)
                assert all(current[k]==previous[k] for k in keys),file
        tables=stage/"tables"
        generate(raw,tables)
        export_studies(raw,tables)
        summarize_extra(raw,tables/"extra_summary.json")
        if include_cpp:
            summarize_extended(raw,tables/"extended_summary.csv")
            summarize_integers(raw/"integer_baselines.jsonl",tables/"integer_baselines.csv")
            summarize_kernel_ab(raw/"kernel_ab_pairs.jsonl", tables/"kernel_ab_summary.json")
        target=result/("full" if include_cpp else "counts")
        publish_results(raw, tables, target)
    print(f"PASS. Recomputed logs and tables are in {target.relative_to(ROOT)}.")


if __name__=="__main__":
    main()
