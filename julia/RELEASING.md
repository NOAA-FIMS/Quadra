# Releasing Quadra.jl

The first target is an experimental `0.1.0` registered in Julia General. The
Julia package lives at this repository's root; no repository split is required.
The package UUID is `a6de9b82-84a7-49e5-99f8-e2df6a7c4f10`; retain it after registration.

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
  similarity rules. An exact-name search of General on 2026-12-10 found no
  `Quadra` entry; the full similarity checks still run during registration. Keep `name = "Quadra"` in Project.toml (without `.jl`).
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
into a fresh depot, precompiles, exercises a model, and runs the full test suite.
It includes current uncommitted package changes so it can be used during release
preparation. Git is required for this maintainer check, not for ordinary native
model compilation. It does not publish or change the user's Julia environment.

## Registration

1. Merge the reviewed release commit and wait for all required CI jobs to pass.
2. On that exact commit in GitHub, post:

   ```text
   @JuliaRegistrator register

   Release notes:
   Initial experimental Julia interface to Quadra's C++ engine. Includes joint
   objective derivatives, native Laplace values and modes, runtime data inputs,
   and seven validated examples. A local C++17 compiler is required.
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
