#!/usr/bin/env python3
"""Build and run native allocation probes, separately from Julia/JIT memory."""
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
parser.add_argument("--n", type=int, default=2000)
parser.add_argument("--fixed", type=int, default=12)
parser.add_argument("--trace-repeats", type=int, default=31)
parser.add_argument("--sparse-repeats", type=int, default=7)
parser.add_argument("--output", default="build/julia-benchmarks/native-allocations")
args = parser.parse_args()
if min(args.n, args.fixed, args.trace_repeats, args.sparse_repeats) < 1 or args.n < 2:
    parser.error("positive sizes/repeats required; n must exceed one")
root = Path(__file__).resolve().parents[2]
output = (root / args.output).resolve()
output.mkdir(parents=True, exist_ok=True)
compiler = os.environ.get("CXX", "c++")
flags = ["-std=c++17", "-O3", "-pthread", "-I.", "-Iexternal/eigen", "-Iexternal/had", "-Iexternal/LBFGSpp/include"]
source = "julia/benchmarks/native_allocations.cpp"
results = {}
with tempfile.TemporaryDirectory(prefix="quadra-native-allocations-") as temporary:
    executable = str(Path(temporary) / ("probe.exe" if os.name == "nt" else "probe"))
    subprocess.run([compiler, *flags, source, "-o", executable], cwd=root, check=True)
    for mode in ["trace", "sensitivity", "sparse_old", "sparse_selected"]:
        repeats = args.trace_repeats if mode in ("trace", "sensitivity") else args.sparse_repeats
        # Each mode gets a fresh native process; no Julia or reference-AD JIT.
        completed = subprocess.run([executable, mode, str(args.n), str(args.fixed), str(repeats)],
                                   cwd=root, text=True, capture_output=True, check=True)
        (output / (mode + ".csv")).write_text(completed.stdout)
        rows = list(csv.DictReader(completed.stdout.splitlines()))
        if len(rows) != 1:
            raise RuntimeError("unexpected probe output: " + completed.stdout)
        results[mode] = rows[0]
        print(mode, rows[0])
old, selected = results["sparse_old"], results["sparse_selected"]
# Both sparse modes independently check against the analytic chain inverse.
cpu = platform.processor()
if platform.system() == "Darwin":
    brand = subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"], text=True,
                           capture_output=True, check=False)
    if brand.returncode == 0:
        cpu = brand.stdout.strip()
metadata = {
    "cpu": cpu, "machine": platform.machine(), "os": platform.platform(),
    "compiler": subprocess.check_output([compiler, "--version"], text=True).splitlines()[0],
    "flags": flags, "nrandom": args.n, "nfixed_directions": args.fixed,
    "trace_repeats": args.trace_repeats, "sparse_repeats": args.sparse_repeats,
    "allocation_scope": "C++ operator new/new[] requested allocations; excludes direct malloc and Eigen allocations. Profile sample is separate from timing. Hooks remain installed during timing.",
    "eigen_guard": "Retained trace sample forbids Eigen malloc after warm-up; assertions are required. This is the contraction kernel, not the whole marginal-gradient call.",
    "rss_scope": "Fresh native process per mode; high-water RSS includes model/factor setup and C++ runtime, no Julia/JIT. Zero means unavailable on this platform. Trace mode contains both fresh and retained kernels, so its RSS is not a paired memory comparison.",
    "trace_measurement": "Alternating fresh/reused timing order at changing parameter points, analytic partial trace-gradient checks outside timing; setup and primal replay excluded.",
    "sensitivity_measurement": "Alternating old per-direction owned solves and retained solve_into loop for a sparse SPD precision with changing RHS columns. Independent linear-system residual checks; factorization/setup excluded. Warm retained loop forbids Eigen malloc and asserts zero C++ new calls. Retained direction bytes and scratch bytes exclude factors.",
    "sparse_measurement": "Identity-pattern Hdot across all columns, repeated fixed directions, old dense inverse-column trace vs one selected inverse per point; numeric derivative entries change across both directions and iterations. Exact independent AR-chain diagonal-inverse check. Separate process/timings are not paired kernel samples.",
    "production_strategy": "Production estimates selected storage from factor fill and limits that strategy to the smaller of the old dense payload and a 64 MiB estimate. Otherwise all active traces share exact streamed inverse columns. The sparse probe deliberately uses a low-fill case.",
    "dense_payload_note": "The old trace materializes nrandom*nrandom doubles per direction; the selected path avoids that payload. Operator-new counters do not include this Eigen/malloc payload.",
    "sparse_speed_ratio": float(old["trace_ms"]) / float(selected["trace_ms"]),
    "sources": {},
}
for name in [source, "julia/benchmarks/native_allocation_counter.hpp", "julia/benchmarks/native_trace_fixture.hpp", "core/laplace/reverse_hessian_trace_contraction.hpp",
             "core/laplace/sparse_huu_factorization.hpp", "core/autodiff/laplace_graph_plan.hpp", "core/had_quadra.hpp",
             "include/quadra/stats/laplace.hpp"]:
    metadata["sources"][name] = hashlib.sha256((root / name).read_bytes()).hexdigest()
(output / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
