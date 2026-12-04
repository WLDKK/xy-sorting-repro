"""Fixed-round compression counts and phase measurements on two-scale inputs."""
from hashlib import sha256
import json
import platform
from time import perf_counter_ns

from families import two_scales
from learn_equal_sums import solve, paper_rounds


SIZES = (512, 1024)
SOLVER_SEEDS = (55, 1729, 20261128)
DATA_SEED = 9369
PHASE_KEYS = ("sample_witnesses_ns", "finite_field_ns", "radix_and_validation_ns",
              "representative_sort_and_write_ns")


def input_text(x, y):
    return f"{len(x)}\n" + " ".join(map(str, x)) + "\n" + " ".join(map(str, y)) + "\n"


def phase_profile(raw):
    """Fixed-round CPython wall time; include costs outside the four named timers."""
    n=256
    x,y=two_scales(n,DATA_SEED,True)
    reference=sorted((a+b,i,j) for i,a in enumerate(x) for j,b in enumerate(y))
    digest=sha256(input_text(x,y).encode("ascii")).hexdigest()
    settings=dict(use_field=True, use_observed=False, early_stop=False, ledger=True, timing=True)
    warmup=solve(x,y,seed=SOLVER_SEEDS[0],**settings)
    assert warmup[0]==reference
    del warmup
    with (raw/"scales256_phases.jsonl").open("w",encoding="utf-8") as stream:
        for repeat in range(3):
            # Each seed occurs once at each position in a block of three runs.
            order=SOLVER_SEEDS[repeat:]+SOLVER_SEEDS[:repeat]
            for seed in order:
                start=perf_counter_ns()
                answer,counts,rounds=solve(x,y,seed=seed,**settings)
                elapsed=perf_counter_ns()-start
                assert answer==reference and len(rounds)==paper_rounds(n)
                phases={key:counts[key] for key in PHASE_KEYS}
                residual=elapsed-sum(phases.values())
                assert min(phases.values())>0 and residual>=0
                record=dict(n=n, family="scales", mode="T", seed=seed, repeat=repeat+1,
                    data_seed=DATA_SEED, input_sha256=digest, python=platform.python_version(),
                    total_ns=elapsed, other_ns=residual, **phases, checked=len(reference),
                    S=counts["distinct_output_values"], survivors=counts["remaining_representatives"],
                    matrix_vector_calls=counts["matrix_vector_calls"])
                stream.write(json.dumps(record,separators=(",",":"))+"\n")
                del answer,counts,rounds


def kernel_counts(raw):
    with (raw / "large_kernel.jsonl").open("w", encoding="utf-8") as stream:
        for n in SIZES:
            x, y = two_scales(n, DATA_SEED, True)
            digest = sha256(input_text(x, y).encode("ascii")).hexdigest()
            reference = sorted((a + b, i, j) for i, a in enumerate(x) for j, b in enumerate(y))
            support = len({s for s, _, _ in reference})
            for seed in SOLVER_SEEDS:
                print(f"Fixed-round kernel: n={n}, seed={seed}", flush=True)
                answer, counters, rounds = solve(x, y, seed=seed, use_field=True,
                    use_observed=False, early_stop=False, ledger=True)
                assert answer == reference and len(rounds) == paper_rounds(n)
                assert counters["distinct_output_values"] == support
                record = dict(family="scales", n=n, data_seed=DATA_SEED, seed=seed,
                    input_sha256=digest, mode="T", S=support, sizes=[n*n]+[h[3] for h in rounds],
                    rounds=rounds, counts=dict(counters), checked=len(reference))
                stream.write(json.dumps(record, separators=(",", ":")) + "\n")
                stream.flush()
                del answer
