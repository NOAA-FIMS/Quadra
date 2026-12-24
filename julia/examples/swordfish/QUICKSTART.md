# Run the swordfish example

Jon: the easiest route is the **QuadraSwordfish ZIP**, which includes the source
and exact normalized input used for the demonstration. Extract the ZIP first;
do not run scripts from inside the archive. This is a focused source bundle,
not a precompiled application or a full repository checkout.

## 1. Check prerequisites

You need Julia **1.10+**, Python **3.11+**, and a **C++17 compiler**. R, TMB,
Stock Synthesis, and a separately installed Quadra Julia package are not needed.
The launcher uses the Quadra source included in this folder.

On macOS/Linux, these should print version information:

```bash
julia --version
python3 --version
c++ --version
```

On Windows, `python --version` may be the appropriate Python command. Use a
C++17-capable GCC toolchain; the tested Windows CI setup uses MSYS2 UCRT64 GCC.
If it is installed under `C:\msys64`, open PowerShell and set:

```powershell
$env:CXX = 'C:\msys64\ucrt64\bin\g++.exe'
$env:Path = 'C:\msys64\ucrt64\bin;' + $env:Path
```

Adjust those paths to your installation. `CXX` and `PYTHON` each take a single
executable path, rather than a command with extra arguments. The launcher checks
for a compiler but does not install one or change system settings.

## 2. Run one command

Open a terminal in the extracted **QuadraSwordfish** folder, beside
`Project.toml` and `README_FIRST.md`, then run:

```bash
julia julia/examples/swordfish/run.jl
```

The launcher:

1. Checks that the input and compiler are available.
2. Creates `.venv-swordfish-report` and installs Python rendering dependencies
   there, leaving global Python packages alone.
3. Activates the included Julia project and installs its dependencies.
4. Compiles/caches the native C++ model, fits the 84-coordinate example, and
   calculates the confidence bands.
5. Writes a new, timestamped results folder and prints the report location.

The first run needs internet access for Julia/Python dependencies. Model input
is already included; no observations are fetched. Expect a few minutes for the
uncertainty calculation, plus installation/compilation time. The measured local
uncertainty run took about two minutes; other computers can differ.

If `julia` is not on PATH on macOS/Linux, try:

```bash
"$HOME/.juliaup/bin/julia" julia/examples/swordfish/run.jl
```

You can also invoke `run.jl` with its full path from another working directory.

## 3. Open the results

Under `output/swordfish-julia/<timestamp>/`, open:

- **`assessment.pdf`**: the eight-page report with uncertainty bands.
- **`assessment.html`**: the self-contained browser version.
- **`charts/`**: individual SVG/PNG figures for presentations.
- **`historical_uncertainty.csv`**: estimates, SEs and 95% endpoints.
- **`run.toml`**, **`report_checks.json`**, and the uncertainty summaries:
  convergence, numerical checks and provenance.

When included, `reference/assessment.pdf` and `reference/assessment.html` are
the previously generated reports for comparison. They are never substituted
for a fresh run. `HANDOFF_MANIFEST.json` records the input hash and the source
snapshot included in the ZIP. Floating-point results may vary slightly across
toolchains; success means convergence and numerical validation, not identical
PDF bytes or timings.

## Useful variations

For a faster first smoke run without uncertainty:

```bash
julia julia/examples/swordfish/run.jl --uncertainty false
```

Choose a named output folder (it must not already exist):

```bash
julia julia/examples/swordfish/run.jl --output output/swordfish-julia/jon-first-run
```

Use a different normalized input:

```bash
julia julia/examples/swordfish/run.jl --input /path/to/swordfish.json
```

The default adds a small deterministic `0.000001*sin(i)` offset to the input's
fitted coordinates to demonstrate optimization. Use `--start-offset 0` to retain
the supplied starts exactly. Use `--help` for launcher options and the main
[example guide](README.md) for modeling details and the lower-level entry point.

## If something stops

| Message/problem | What to do |
| --- | --- |
| `julia: command not found` | Use the full Julia executable path or the Juliaup command above. |
| Python too old/not found | Install Python 3.11+; set `PYTHON` to its executable before the first run. |
| `No module named venv` / `ensurepip` | Your Python installation needs its venv/pip support; enable that support, then rerun. |
| C++ compiler missing | Make a C++17 compiler available; set `CXX` to its executable path. |
| `Input JSON missing` | Use the handoff ZIP or pass `--input`; a Git clone alone omits the local ignored input. |
| Output folder already exists | Omit `--output` for a fresh timestamped folder, or choose a new name. |
| Dependency download fails | Check internet access and retry; completed environment setup is reused. |
| Fit/curvature validation fails | Keep the log and `run` outputs; do not treat partial output as a completed assessment. |

These are historical 1975-2021 results and pointwise local parameter-confidence
intervals, not a current official assessment or future-prediction bands.
