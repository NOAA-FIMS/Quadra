# Releasing Quadra.jl

The first target is an experimental `0.1.0` registered in Julia General. The
Julia package lives at this repository's root; no repository split is required.
The package UUID is `a6de9b82-84a7-49e5-99f8-e2df6a7c4f10`; retain it after registration.

Performance feature work is frozen for this candidate. Use the public API in
`julia/README.md` and the consolidated `0.1.0` candidate notes in `CHANGELOG.md`;
benchmark prototypes under `julia/benchmarks` are not alternate supported engines.

## Candidate checkpoint — December 23, 2026

This checkpoint records local validation before publication, not live release or
registration status. The reviewed commit and its CI/registry records determine
the final publication state.

- The isolated `julia/check_install.jl` run passed all 744 Julia checks from a
  local-git-installed source copy in a fresh depot, including native compilation
  and the nine-example suite. The run used Julia 1.13.4 on macOS, with newly
  resolved ForwardDiff 1.5.1 and Optim 1.13.3. It does not certify the other CI
  platforms/Julia versions.
- `git diff --check` passed. Required vendored Eigen/Core and LBFGSpp headers are
  already tracked. Generated Python bytecode is ignored and excluded from the
  disposable installation fixture.
- The public repository is accessible. General's `Q/Quadra` package/version
  metadata was absent when checked, so `0.1.0` remains the initial target.
- Local and remote `main` were at preparation commit `348cbaa`. At this checkpoint
  candidate changes were uncommitted; new source/header/test files must be included in the
  reviewed commit. Existing green CI on the older preparation code does not
  validate this uncommitted candidate.
- Remaining gates at this checkpoint: review/commit the candidate, push it for the complete CI
  matrix, then request registration on the exact approved commit. No candidate
  commit, push, registration comment or release tag was created by this check.

## Release gates

- The project owner selected NOAA/FIMS licensing: GPL-3.0-or-later for
  copyrightable first-party contributions. `LICENSE` is the unchanged FIMS GPL
  text, with the government-work notice in `NOAA_NOTICE.md`. Preserve both and
  all third-party notices; see `THIRD_PARTY_NOTICE.md`.
- Package source, examples, tests, workflows, and documentation are committed.
  Include `external/eigen/Eigen/Core` and all existing vendored dependency files.
- `.github/workflows/julia.yml` passes on all six matrix jobs: Julia 1.10 and
  current stable on Linux, macOS, and Windows. The workflow installs a compiler
  on Windows and tests from a new depot and local git-installed source copy.
- The public API and limitations in `julia/README.md` match the release.
  `Project.toml` and `CHANGELOG.md` have the intended version and release notes.
- Check the intended `Quadra` name against General's existing names and name
  similarity rules. Public General package/version metadata for `Q/Quadra` was
  absent when checked on 2026-12-23; the full similarity checks still run during
  registration. Recheck before publishing, and never register an already-used
  version. Keep `name = "Quadra"` in Project.toml (without `.jl`).
- GitHub repository is publicly accessible and the Registrator GitHub App is
  enabled for this repository. TagBot needs Actions enabled and permission to
  write repository contents; its workflow uses `GITHUB_TOKEN`.

Run local checks from the repository root:

```bash
julia --startup-file=no --threads=2 --project=. -e 'using Pkg; Pkg.test()'
julia --startup-file=no --threads=2 julia/check_install.jl
git diff --check
```

The clean-install check copies the package's source payload (including vendored
headers), creates a temporary local git repository, installs it via `Pkg.add`
into a fresh depot, precompiles, exercises a model, and runs the full test suite. It downloads
registered Julia dependencies and their artifacts into that fresh depot, so
network access is required for a first clean installation.
It includes current uncommitted package changes so it can be used during release
preparation. Git is required for this maintainer check, not for ordinary native
model compilation. It does not publish or change the user's Julia environment.
Generated Python bytecode/cache directories are removed only from the temporary
source copy before it is force-added to the installation fixture.

Before staging the release commit, review tracked diffs and untracked source
files. The runtime additions include new headers, Julia sources, fixtures and
examples; committing only tracked modifications would omit required files.
Exclude local executables, reports, build outputs and Python caches. Do not use a
blanket force-add in the working repository: that workaround belongs only to the
disposable installation fixture for vendored Eigen's `Core` header.

```bash
git diff --check
git diff --stat
git ls-files --others --exclude-standard
```

## Registration

1. Merge the reviewed release commit and wait for all required CI jobs to pass.
2. On that exact commit in GitHub, post:

   ```text
   @JuliaRegistrator register

   Release notes:
   Initial experimental Julia interface to Quadra's C++ engine. Includes joint
   derivatives, persistent exact Laplace gradients and native mixed-effects
   fitting, sparse random precision/solves, runtime data inputs, native build
   caching, and validated statistical/population/recruitment examples. Julia
   callables use ForwardDiff/Optim separately. A local C++17 compiler is required;
   marginal Hessians/covariance currently difference exact marginal gradients.
   ```

3. Inspect the General registration PR and address its checks. The repository
   currently ends in `/Quadra.git`, whereas AutoMerge expects
   `/Quadra.jl.git`; this may require manual review. Do not rename the shared
   C++ repository solely to satisfy this automated convention without a project
   decision. New package registrations normally have a three-day waiting period.
4. After General merges, TagBot creates the corresponding tag and GitHub release.
   It can also be triggered manually through GitHub Actions if needed. Do not
   create an inconsistent version tag before the registered commit is settled.
5. Verify installation in a fresh environment with `Pkg.add("Quadra")`, load
   `Quadra`, and run the shipped example suite from the installed package tree.

Registering and publishing are external actions. The files prepared here do not
by themselves register the package or create a public release.

## Release references

- [General registration requirements](https://github.com/JuliaRegistries/General#registering-a-package-in-general)
- [AutoMerge checks](https://juliaregistries.github.io/RegistryCI.jl/stable/guidelines/)
- [Registrator](https://github.com/JuliaRegistries/Registrator.jl)
- [TagBot](https://github.com/JuliaRegistries/TagBot)

## Later releases

Increment `version` in `Project.toml`, describe behavior and compatibility changes
in `CHANGELOG.md`, rerun the release gates, and register the reviewed commit.
Keep the public API limited to documented exports; model struct fields and native
ABI entry points are implementation details. Changes to the native ABI must
increment its version and update the Julia check together.
