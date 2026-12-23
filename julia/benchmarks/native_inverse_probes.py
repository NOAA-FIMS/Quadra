#!/usr/bin/env python3
"""Audit bounded inverse alternatives; these probes do not select a runtime backend."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import tempfile

parser = argparse.ArgumentParser()
parser.add_argument("--sizes", default="200,501")
parser.add_argument("--repeats", type=int, default=11)
parser.add_argument("--output", default="build/julia-benchmarks/inverse_probes")
args = parser.parse_args()
sizes = [int(n) for n in args.sizes.split(",")]
if not sizes or min(sizes) < 48 or args.repeats < 3:
    parser.error("sizes >= 48 and repeats >= 3 required")
root = Path(__file__).resolve().parents[2]
output = (root / args.output).resolve()
output.mkdir(parents=True, exist_ok=True)
compiler = os.environ.get("CXX", "c++")
flags = ["-std=c++17", "-O3", "-pthread", "-I.", "-Iexternal/eigen",
         "-Iexternal/had", "-Iexternal/LBFGSpp/include"]
batch_rows, storage_rows = [], []
sources = ["julia/benchmarks/native_inverse_batches.cpp", "julia/benchmarks/native_selected_storage.cpp"]
with tempfile.TemporaryDirectory(prefix="quadra-inverse-probes-") as temporary:
    executables = []
    for index, source in enumerate(sources):
        executable = str(Path(temporary) / (f"probe{index}" + (".exe" if os.name == "nt" else "")))
        subprocess.run([compiler, *flags, source, "-o", executable], cwd=root, check=True)
        executables.append(executable)
    def read_rows(command, prefix):
        run = subprocess.run(command, cwd=root, text=True, capture_output=True)
        if run.returncode:
            raise RuntimeError(f"inverse probe failed:\n{run.stdout}\n{run.stderr}")
        lines = run.stdout.splitlines()
        header = next(i for i, line in enumerate(lines) if line.startswith(prefix))
        return list(csv.DictReader(lines[header:]))
    for n in sizes:
        for order in ["forward", "reverse"]:
            rows = read_rows([executables[0], str(n), str(args.repeats), order], "nrandom,batch_columns,")
            if len(rows) != 6:
                raise RuntimeError("unexpected batch-probe row count")
            batch_rows.extend(dict(order=order, **row) for row in rows)
        rows = read_rows([executables[1], str(n), str(args.repeats)], "nrandom,fill_entries,")
        if len(rows) != 1:
            raise RuntimeError("unexpected storage-probe row count")
        storage_rows.extend(rows)
        print(f"Validated inverse probes n={n}", flush=True)
for name, rows in [("batches.csv", batch_rows), ("storage.csv", storage_rows)]:
    with (output / name).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
metadata = {
    "sizes": sizes, "repeats": args.repeats, "os": platform.platform(),
    "cpu": platform.processor(), "compiler": subprocess.check_output([compiler, "--version"], text=True).splitlines()[0],
    "flags": flags, "production_backend_changed": False,
    "batch_scope": "Fixed-curvature inverse-column kernels using existing vector solve_into and MatrixXd solve APIs. Widths 1,2,4,8,16; zero identifies current one-column accessor. Two fresh processes run forward/reverse width order. Setup, factorization, correctness checks and dense oracle outside timing. Final partial blocks use zero unused RHS columns. This is not a marginal-gradient/full-fit comparison.",
    "batch_memory": "Reported payload is explicit RHS/output buffers or current accessor's three vectors. Excludes factors, Eigen internal solve/permutation temporaries and allocator overhead. Does not establish total/peak memory.",
    "storage_scope": "Hash production class versus benchmark-only CSC/binary-search storage for the same Takahashi recurrence. Changing scalar precision scales, alternating construction order, separate excluded allocation sample and warm-up. Shared input factor/L copy, dense oracle, result checks and destruction excluded. Both objects may coexist; no RSS comparison.",
    "allocation_scope": "Requested C++ operator new/new[] only, including Eigen sparse arrays that use new[]. Excludes direct malloc, including Eigen dense malloc paths. Hooks remain installed during storage timing but counters are disabled for timed samples.",
    "validation": "Batches check requested entries against the current accessor and full matrix-solve residuals. Every compact stored entry is compared against the production hash class and an independent dense inverse at each changing scale. Both experiments report agreement errors.",
    "sources": {},
}
for name in sources + ["julia/benchmarks/native_compact_selected_probe.hpp", "julia/benchmarks/native_allocation_counter.hpp",
                       "julia/benchmarks/nonlinear_models.hpp", "core/laplace/sparse_huu_factorization.hpp",
                       "core/laplace/reverse_hessian_trace_contraction.hpp", "include/quadra/stats/laplace.hpp"]:
    metadata["sources"][name] = hashlib.sha256((root / name).read_bytes()).hexdigest()
(output / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
