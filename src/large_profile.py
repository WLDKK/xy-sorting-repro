"""Fixed-round CPython phase measurements and a standard-library heap on the same two-scale inputs."""
import argparse
import ctypes
import gc
import hashlib
import heapq
import json
import os
import platform
import subprocess
import sys
from pathlib import Path
from time import perf_counter_ns
from families import two_scales
from learn_equal_sums import paper_rounds, solve
DATA_SEED = 9369
SOLVER_SEED = 55
SIZES = (2048, 4096)

def encode(x, y):
    return (f"{len(x)}\n" + " ".join(map(str, x)) + "\n" +
            " ".join(map(str, y)) + "\n").encode("ascii")


def processor():
    if os.name == "nt":
        import winreg
        with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE,
                            r"HARDWARE\DESCRIPTION\System\CentralProcessor\0") as key:
            return winreg.QueryValueEx(key, "ProcessorNameString")[0].strip()
    return platform.processor()


def write_record(stream, record):
    stream.write(json.dumps(record, ensure_ascii=False, separators=(",", ":")) + "\n")
    stream.flush()


def heap_output(x, y):
    n = len(y)
    heap = [(a+y[0], i, 0) for i, a in enumerate(x)]
    heapq.heapify(heap)
    answer = []
    while heap:
        item = heap[0]
        answer.append(item)
        _, i, j = item
        if j+1 == n:
            heapq.heappop(heap)
        else:
            heapq.heapreplace(heap, (x[i]+y[j+1], i, j+1))
    return answer


def check_all(answer, x, y):
    # A strictly increasing list of n^2 valid triples contains every index pair once.
    n = len(x)
    if len(answer) != n*len(y):
        raise ValueError("Wrong output length")
    previous = None
    support = 0
    for item in answer:
        s, i, j = item
        if not (0 <= i < n and 0 <= j < len(y)) or s != x[i]+y[j]:
            raise ValueError("Wrong indices or sum")
        if previous is not None and previous >= item:
            raise ValueError("Output is out of order or contains a duplicate")
        if previous is None or previous[0] != s:
            support += 1
        previous = item
    return support


def peak_rss():
    if os.name != "nt":
        import resource
        units = 1 if sys.platform == "darwin" else 1024
        return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * units
    from ctypes import wintypes
    class ProcessMemoryCounters(ctypes.Structure):
        _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD)] + [
            (name, ctypes.c_size_t) for name in ("PeakWorkingSetSize", "WorkingSetSize",
             "QuotaPeakPagedPoolUsage", "QuotaPagedPoolUsage", "QuotaPeakNonPagedPoolUsage",
             "QuotaNonPagedPoolUsage", "PagefileUsage", "PeakPagefileUsage")]
    kernel = ctypes.WinDLL("kernel32", use_last_error=True)
    psapi = ctypes.WinDLL("psapi", use_last_error=True)
    kernel.GetCurrentProcess.restype = wintypes.HANDLE
    psapi.GetProcessMemoryInfo.argtypes = (wintypes.HANDLE, ctypes.POINTER(ProcessMemoryCounters), wintypes.DWORD)
    counters = ProcessMemoryCounters()
    counters.cb = ctypes.sizeof(counters)
    if not psapi.GetProcessMemoryInfo(kernel.GetCurrentProcess(), ctypes.byref(counters), counters.cb):
        raise ctypes.WinError(ctypes.get_last_error())
    return counters.PeakWorkingSetSize


def py_method(name, x, y):
    if name == "heap":
        return heap_output(x, y), {}, []
    return solve(x, y, seed=SOLVER_SEED, use_field=True, use_observed=False,
                 early_stop=False, ledger=True, timing=True)


def py_case(n, method):
    warm_x, warm_y = two_scales(64, DATA_SEED, True)
    warm_output = py_method(method, warm_x, warm_y)[0]
    if warm_output != sorted((a+b, i, j) for i, a in enumerate(warm_x) for j, b in enumerate(warm_y)):
        raise ValueError("Warm-up disagrees with exhaustive reference")
    del warm_output
    x, y = two_scales(n, DATA_SEED, True)
    gc.collect()
    start = perf_counter_ns()
    answer, counts, rounds = py_method(method, x, y)
    elapsed = perf_counter_ns() - start
    memory = peak_rss()
    support = check_all(answer, x, y)
    if method == "kernel" and (len(rounds) != paper_rounds(n) or counts["distinct_output_values"] != support):
        raise ValueError("Inconsistent kernel ledger")
    return dict(method=method, family="scales", n=n, data_seed=DATA_SEED,
                solver_seed=SOLVER_SEED if method == "kernel" else None,
                input_sha256=hashlib.sha256(encode(x, y)).hexdigest(),
                total_ns=elapsed, peak_rss_bytes=memory, checked=len(answer), S=support,
                rounds=rounds, counts=dict(counts), python=platform.python_version(),
                platform=platform.platform(), processor=processor())


def run_python(raw):
    with (raw / "large_phases.jsonl").open("w", encoding="utf-8") as log:
        for index, n in enumerate(SIZES):
            records = []
            order = ("heap", "kernel") if index % 2 == 0 else ("kernel", "heap")
            for method in order:
                print(f"CPython n={n} {method} started", flush=True)
                record = json.loads(subprocess.check_output(
                    [sys.executable, str(Path(__file__).resolve()), "--case", str(n), method]))
                write_record(log, record)
                records.append(record)
                print(f"CPython n={n} {method} S={record['S']} elapsed={record['total_ns']/1e9:.3f}s", flush=True)
            if any(records[0][k] != records[1][k] for k in ("input_sha256", "S", "checked")):
                raise ValueError("Methods disagree")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--case", nargs=2, required=True, metavar=("N", "METHOD"))
    n, method = cli.parse_args().case
    if method not in ("kernel", "heap"):
        cli.error("Use kernel or heap")
    print(json.dumps(py_case(int(n), method)))
