#!/usr/bin/env python3
"""Profile setup versus warm gradients; excludes Julia and counts only C++ new."""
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
parser.add_argument("--label", default="current")
parser.add_argument("--repeats", type=int, default=11)
parser.add_argument("--high-fill", action="store_true")
parser.add_argument("--output", default="build/julia-benchmarks")
args = parser.parse_args()
if args.repeats < 1 or not args.label.replace("_", "").isalnum():
    parser.error("positive repeats and an alphanumeric label required")
root = Path(__file__).resolve().parents[2]
output = (root / args.output).resolve()
output.mkdir(parents=True, exist_ok=True)
compiler = os.environ.get("CXX", "c++")
flags = ["-std=c++17", "-O3", "-pthread", "-I.", "-Iexternal/eigen",
         "-Iexternal/had", "-Iexternal/LBFGSpp/include"]
source = "julia/benchmarks/native_gradient_profile.cpp"
rows = []
with tempfile.TemporaryDirectory(prefix="quadra-gradient-profile-") as temporary:
    executable = str(Path(temporary) / ("profile.exe" if os.name == "nt" else "profile"))
    subprocess.run([compiler, *flags, source, "-o", executable], cwd=root, check=True)
    cases = [(200, 1, 0, ""), (200, 12, 0, ""), (200, 1, 190, "")]
    if args.high_fill:
        cases = [(200, 12, 1, "3,17,43")]
    for n, k, lag, extras in cases:
        completed = subprocess.run([executable, str(n), str(k), str(lag), str(args.repeats), extras],
                                   cwd=root, text=True, capture_output=True, check=True)
        # Graph discovery diagnostics precede the CSV header.
        lines = completed.stdout.splitlines()
        header = next(i for i, line in enumerate(lines) if line.startswith("nrandom,nfixed,"))
        row, = csv.DictReader(lines[header:])
        rows.append(row)
        print(row, flush=True)
path = output / f"native_gradient_{args.label}.csv"
with path.open("w", newline="") as stream:
    writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
    writer.writeheader()
    writer.writerows(rows)
metadata = {
    "label": args.label, "repeats": args.repeats, "os": platform.platform(),
    "high_fill": args.high_fill,
    "cpu": platform.processor(), "compiler": subprocess.check_output([compiler, "--version"], text=True).splitlines()[0],
    "flags": flags,
    "scope": "Binomial/20 GLMM; setup is one fresh evaluator construction, gradient rows are median wall-time samples at changing parameters after warm-up. Other columns describe the same median sample. Setup has no repetition and is descriptive only.",
    "allocation_scope": "C++ operator new/new[] requested allocations only; excludes direct malloc and Eigen. Hooks are enabled during the timed evaluations. Does not establish a zero-allocation whole gradient.",
    "phases": "Sensitivity, Hdot and trace are included in evaluate_ms; model construction and numeric result destruction excluded.",
    "sources": {},
}
for name in [source, "julia/benchmarks/native_allocation_counter.hpp", "julia/benchmarks/nonlinear_models.hpp",
             "include/quadra/stats/laplace.hpp", "core/laplace/sparse_huu_factorization.hpp"]:
    metadata["sources"][name] = hashlib.sha256((root / name).read_bytes()).hexdigest()
path.with_suffix(".json").write_text(json.dumps(metadata, indent=2) + "\n")
