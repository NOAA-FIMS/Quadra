#!/usr/bin/env python3
"""Matched native full fits for connected sparse models, without new engine code."""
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
parser.add_argument("--sizes", default="80,200")
parser.add_argument("--repeats", type=int, default=5)
parser.add_argument("--output", default="build/julia-benchmarks/native_connected_suite.csv")
args = parser.parse_args()
sizes = [int(n) for n in args.sizes.split(",")]
if not sizes or min(sizes) < 48 or args.repeats < 1:
    parser.error("sizes >= 48 and positive repeats required")
root = Path(__file__).resolve().parents[2]
output = (root / args.output).resolve()
output.parent.mkdir(parents=True, exist_ok=True)
compiler = os.environ.get("CXX", "c++")
flags = ["-std=c++17", "-O3", "-pthread", "-I.", "-Iexternal/eigen",
         "-Iexternal/had", "-Iexternal/LBFGSpp/include"]
source = "julia/benchmarks/native_connected_suite.cpp"
rows = []
with tempfile.TemporaryDirectory(prefix="quadra-connected-suite-") as temporary:
    executable = str(Path(temporary) / ("suite.exe" if os.name == "nt" else "suite"))
    subprocess.run([compiler, *flags, source, "-o", executable], cwd=root, check=True)
    for n in sizes:
        for kind in ["connected", "fill"]:
            completed = subprocess.run([executable, str(n), kind, str(args.repeats)],
                                       cwd=root, text=True, capture_output=True)
            if completed.returncode:
                raise RuntimeError(f"native fit failed for n={n}, {kind}:\n{completed.stdout}\n{completed.stderr}")
            lines = [line for line in completed.stdout.splitlines()
                     if line.startswith(("model,nrandom,", "connected,", "fill,"))]
            case_rows = list(csv.DictReader(lines))
            if len(case_rows) != 2:
                raise RuntimeError("unexpected native fit output: " + completed.stdout)
            rows.extend(case_rows)
            for row in case_rows:
                print(row, flush=True)
with output.open("w", newline="") as stream:
    writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
    writer.writeheader()
    writer.writerows(rows)
metadata = {
    "sizes": sizes, "repeats": args.repeats, "os": platform.platform(),
    "cpu": platform.processor(), "compiler": subprocess.check_output([compiler, "--version"], text=True).splitlines()[0],
    "flags": flags,
    "model": "Binomial/20 with 13 fixed coordinates. Unit lower-triangular innovation prior, primary lag 1 coefficient .4; extra lags share coefficient .2. All effects form one connected precision graph. connected uses round(sqrt(n)); fill uses lags 3,17,43.",
    "routes": "Same public stats evaluator/optimizer, exact score, one worker and all directions active. Directional disables only the general sparse direct route using sparse_trace_memory_cap_bytes=0; integrated uses its default record cap and selected-fill budget.",
    "measurement": "Alternating route order after one excluded warm-up per route; median native evaluator construction plus full fit. Model/data construction, result checks, destruction, compiler/JIT and Julia/FFI overhead excluded. No allocation instrumentation. Phase estimates and fit payloads describe the median sample.",
    "stopping": "Native outer gradient norm <=1e-5, max 300 iterations; inner mode tolerance 1e-10; same starts for both routes.",
    "validation": "Every fit must converge; paired fitted parameters agree within 1e-4 and objectives within 1e-6. Both median fitted scores are checked against reoptimized marginal-value differences within 2e-4. Run connected_reference.jl for independent model implementation checks.",
    "memory": "Selected estimate/budget are initial-curvature strategy diagnostics, not measured total/peak memory. trace_workspace_bytes excludes graphs/factors/other buffers. Over-budget selected fill uses bounded inverse-column seeds; record-cap/unsupported-entry failures retain exact directional fallback.",
    "sources": {},
}
for name in [source, "julia/benchmarks/nonlinear_models.hpp", "include/quadra/stats/laplace.hpp",
             "core/laplace/exact_laplace_gradient_engine.hpp", "core/laplace/laplace_trace_adjoint.hpp",
             "core/laplace/sparse_huu_factorization.hpp", "core/laplace/reusable_total_hdot_tape.hpp",
             "core/laplace/reverse_hessian_trace_contraction.hpp", "core/had_quadra.hpp"]:
    metadata["sources"][name] = hashlib.sha256((root / name).read_bytes()).hexdigest()
output.with_suffix(".json").write_text(json.dumps(metadata, indent=2) + "\n")
