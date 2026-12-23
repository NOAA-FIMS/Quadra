#!/usr/bin/env python3
"""Compare existing native engines before considering a Julia backend change."""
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
parser.add_argument("--n", type=int, default=200)
parser.add_argument("--repeats", type=int, default=31)
parser.add_argument("--streamed-high-fill", action="store_true")
parser.add_argument("--output", default="build/julia-benchmarks/native_reuse_audit.csv")
args = parser.parse_args()
if args.n < 24 or args.repeats < 2:
    parser.error("n >= 24 and repeats >= 2 required")
if args.streamed_high_fill and args.n < 48:
    parser.error("streamed high-fill cases require n >= 48")
root = Path(__file__).resolve().parents[2]
output = (root / args.output).resolve()
output.parent.mkdir(parents=True, exist_ok=True)
compiler = os.environ.get("CXX", "c++")
flags = ["-std=c++17", "-O3", "-pthread", "-I.", "-Iexternal/eigen",
         "-Iexternal/had", "-Iexternal/LBFGSpp/include"]
source = "julia/benchmarks/native_reuse_audit.cpp"
rows = []
with tempfile.TemporaryDirectory(prefix="quadra-reuse-audit-") as temporary:
    executable = str(Path(temporary) / ("audit.exe" if os.name == "nt" else "audit"))
    subprocess.run([compiler, *flags, source, "-o", executable], cwd=root, check=True)
    cases = [(1, 0, ""), (12, 0, ""), (1, 1, ""), (1, args.n - 10, ""), (12, args.n - 10, "")]
    if args.streamed_high_fill:
        cases = [(1, 1, "3,17,43"), (12, 1, "3,17,43"), (12, 1, str(round(args.n ** .5)))]
    for k, lag, extras in cases:
        command = [executable, str(args.n), str(k), str(lag), str(args.repeats)]
        if args.streamed_high_fill:
            command += [extras, "streamed"]
        completed = subprocess.run(command,
                                   cwd=root, text=True, capture_output=True)
        if completed.returncode:
            raise RuntimeError(f"native audit failed for k={k}, lag={lag}:\n{completed.stdout}\n{completed.stderr}")
        lines = completed.stdout.splitlines()
        header = next(i for i, line in enumerate(lines) if line.startswith("nrandom,nfixed,"))
        row, = csv.DictReader(lines[header:])
        rows.append(row)
        print(row, flush=True)
with output.open("w", newline="") as stream:
    writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
    writer.writeheader()
    writer.writerows(rows)
metadata = {
    "nrandom": args.n, "repeats": args.repeats, "os": platform.platform(),
    "streamed_high_fill": args.streamed_high_fill,
    "cpu": platform.processor(), "compiler": subprocess.check_output([compiler, "--version"], text=True).splitlines()[0],
    "flags": flags,
    "current": "quadra::stats::ExactLaplaceEvaluator::evaluate_from_objective, as used by JuliaLaplaceRuntime",
    "candidate": "Existing restricted reverse contraction and adjoint helper, seeded by streamed inverse columns when streamed_high_fill is true; otherwise existing SparseExactLaplaceIterationWorkspace. Persistent Hdot pool, all fixed directions active, one worker, no dropped entries.",
    "scope": "Changing-point binomial/20 gradient stage at identical solved modes, curvature, mixed derivatives and envelope gradients. Alternating call order after one excluded warm-up per path; median wall times. Mode solve, mixed derivatives, Julia, JIT, compilation and full optimization excluded. Candidate includes per-point workspace/factor construction, but reuses its Hdot pool. Current path also returns objective and mode diagnostics; candidate returns only gradient. This is an integration candidate probe, not an end-to-end engine ranking.",
    "validation": "Every point compares both exact native gradients within absolute 1e-7. First and last timed points additionally compare against central differences of reoptimized marginal values within 2e-4. Both differences are reported. Finite differences reuse the current native value solver, so are not a fully independent model implementation.",
    "allocations": "C++ operator new/new[] requested calls/bytes for the median-time sample; excludes Eigen/direct malloc. Hooks remain enabled during timing. No whole-process or peak-memory comparison.",
    "integration_gates": "Full-fit convergence and independent model references; high-fill selected-inverse memory bounds; topology/failure recovery; lifecycle/concurrency; actual Julia wrapper overhead. Do not switch production based on this isolated probe.",
    "sources": {},
}
for name in [source, "julia/benchmarks/native_allocation_counter.hpp", "julia/benchmarks/nonlinear_models.hpp",
             "include/quadra/stats/laplace.hpp", "core/laplace/sparse_exact_laplace_iteration_workspace.hpp",
             "core/laplace/laplace_trace_adjoint.hpp",
             "core/laplace/reusable_total_hdot_tape.hpp", "core/laplace/reverse_hessian_trace_contraction.hpp",
             "core/laplace/had_quadra_replay_reuse_lazy_implicit_hdot_provider.hpp",
             "core/laplace/sparse_huu_factorization.hpp", "core/had_quadra.hpp"]:
    metadata["sources"][name] = hashlib.sha256((root / name).read_bytes()).hexdigest()
output.with_suffix(".json").write_text(json.dumps(metadata, indent=2) + "\n")
