# Release Notes

All notable changes to EulerLagrange.jl.

This package is pre-1.0, so *every* minor release is potentially breaking in the sense of
[SemVer](https://semver.org) for `0.x` versions. The sections below name what actually
changed, so that a compat-only bump can be told apart from a rename or a change in results.

This file was started on 2026-08-31. 28 versions were released before it, the most recent
`v0.5.1`, and none of them are written up here: the record of that history is `git log` and the
tags. It is named as a gap rather than reconstructed, because a changelog assembled after the
fact loses exactly the reasoning that makes it worth keeping.

## [Unreleased]

## [0.5.4] — 2026-12-29

### Bug Fixes

- **Generated functions for parameterized systems work with `Symbolics` 7.56.3+ (`fast_toexpr` codegen).**
  `substitute_parameters` now identifies parameter arguments from the trailing `length(params)`
  slots of the generated signature instead of matching `kₚ` symbol names, so hashed argument names
  (`__argₛᵧₘ…`) are stripped from the signature and rewritten to `params.k` in the body without
  causing a `BoundsError` on evaluation.

### Changed

- Added `test/quality/explicit_imports.jl` using `ExplicitImports.test_explicit_imports` (with
  `ExplicitImports = "1.15"` in `test/Project.toml`) and removed five unused explicit imports
  (`StateVariable`, `AlgebraicVariable`, `FnType`, `Sym`, `_lode_default_v̄`) from
  `src/EulerLagrange.jl`.

- The `[compat]` floor of Aqua in `test/Project.toml` is raised from `0.8` to `0.8.14`. Test
  environment only: the CI Downgrade job resolves the root and test projects together at their
  lower bounds, and Aqua 0.8.0 to 0.8.13 read `TypeName.mt`, which Julia 1.12 does not have, so
  the piracy check errors with a `FieldError`. Aqua 0.8.14 is the first release that reads
  `Core.methodtable` on Julia 1.12. The test suite passes at all floors.

- The docs accept `GeometricIntegrators` 0.19: in `docs/Project.toml` its bound goes from
  `"0.18.5"` to `"0.18.6, 0.19"`. The new floor 0.18.6 is the first release that accepts
  `GeometricBase` 0.15, which the package requires; 0.18.0–0.18.5 require `GeometricBase` 0.14,
  so the old floor could not resolve. `GeometricIntegrators` 0.19 exchanges the meaning of
  `SymplecticEulerA` and `SymplecticEulerB`; the docs call only `Gauss(1)`, so no page changes.
  Docs environment only.

## [0.5.3] — 2026-10-24

### Changed

- **Julia 1.12 is the floor** (`[compat] julia = "1.12"`, from 1.11). A patch release, because no
  API changes: a caller on Julia 1.11 can no longer install this version.
  Nothing in the package's code or tests changes: no workaround for the older floor existed, and
  the test suite is unchanged.

- CI uploads coverage from the `Julia 1 - ubuntu-latest` job instead of `Julia min`, and a test
  job saves the Julia cache only when it succeeds.

- K1 is fixed and leaves `KNOWN_ISSUES.md`, which has no other entry and is deleted. The docs
  environment resolves again, because GeometricIntegrators 0.18.6 accepts `GeometricBase = "0.15"`,
  so the `Documentation` job and the `Doctests - ubuntu-latest` check pass on `main`. Nothing in
  this repository changes for it.

- The `[compat]` floor of RuntimeGeneratedFunctions is raised from `0.5` to `0.5.9`. Compat only:
  every Symbolics 7 release requires RuntimeGeneratedFunctions 0.5.9 or later, so 0.5.0 to 0.5.8
  could never install beside `Symbolics = "7"`, and the declared floor was false. The resolved
  environments do not change.

- The `symbolize(p, name)` method that returns a symbolic `p` unchanged has no type parameter
  any more. Its `where T` was unbound for a `Symbolics.Arr` argument, which Aqua reported (issue
  #27). The method accepts the same arguments and dispatch is unchanged. Aqua's unbound-argument
  check is no longer marked broken: Julia 1.14 does not report this method, so the broken mark
  failed the nightly job as an unexpected pass.

- Nine test files leave the top level of `test/`, because the test convention keeps a file there
  only where it mirrors `src/<name>.jl`. The two that test one source file now carry its name:
  `test/hamiltonian_general.jl` is `test/hamiltonian.jl` and `test/lagrangian_general.jl` is
  `test/lagrangian_common.jl`. The seven that test several source files, all directly in `src/`,
  move to `test/integration/`: `test/hamiltonian_particle.jl`, `test/hamiltonian_oscillator.jl`,
  `test/lagrangian_particle.jl`, `test/lagrangian_lotka_volterra.jl`,
  `test/lagrangian_solar_system.jl`, `test/cse_tests.jl` and `test/signature_tests.jl` are now
  `test/integration/<name>.jl`. `test/hamiltonian_particle.jl` tests only `src/hamiltonian.jl`
  too, but that path is taken. The tests, their labels and their order in `runtests.jl` are
  unchanged.

## [0.5.2]

### Changed

- The `[compat]` floors are raised to `GeometricBase = "0.15.0"`, `GeometricEquations = "0.21.5"`
  and `julia = "1.11"`, because GeometricBase 0.15 declares its stubs public and requires Julia 1.11.

- `test/lagrangian_solar_system.jl` no longer allocates the unread second momentum buffer `ṗ₂`,
  which clears fatou's one `unused-binding` finding in `test/`. The test checks the same values.

- Every tracked file is now Unicode NFC-normalised. Nine stored `ẋ` (43 times), `ṗ` (21), `ż` (15),
  `ḡ` (12), `ū` (7) and `ṽ` (6) as a base letter plus a combining mark, inherited from macOS rather
  than chosen. `q̇`, `v̄`, `f̄`, `f̃`, `p̃` and `ψ̃` have no precomposed codepoint and are unchanged.

  Nothing about the compiled code changes: Julia's parser normalises identifiers to NFC, so the
  symbols were already precomposed and dispatch, field names and method resolution are untouched.
  No string literal was affected, and the repository contains no doctests at all. What changes is
  that the source now matches what a keyboard, an editor search, a `grep` pattern or an automated
  replacement produces — in an NFD file a pattern typed in NFC matches nothing at all, silently.

  Every changed file is exactly the NFC normalisation of its predecessor, `docs/src/caveats.md`
  among them. Two further `ż` occurrences carry a tilde as well: `ż̃` composes its dot and keeps
  the tilde, there being no fully precomposed form, so a grep for `ż` in the old files found 17
  where 15 are counted above.

- Test suite reorganised. Dependencies moved from `[extras]`/`[targets]` to `test/Project.toml`
  (with `[sources]` for the package). Two wrapper files removed; seven test files now listed directly
  in `test/runtests.jl` with `@safetestset`. Total: ten existing test files (unchanged) plus new
  `test/quality/aqua.jl`. Aqua code-quality checks marked broken: issue #26 (ambiguities), #27
  (unbound type parameter). `Project.toml` gains `LinearAlgebra = "1"` compat entry, enforced by
  Aqua's deps_compat check (issue #28). `test/symbolize_tests.jl` renamed to `test/symbolics.jl`.
  No source changes.

- `test/Project.toml` no longer carries a `[compat]` entry for `GeometricEquations`, which the
  root `Project.toml` also depends on. The test environment contains the package, so the root's
  bound (`GeometricEquations = "0.21"`) already applies there; the removed `"0.21.4"` could only
  narrow it, and the tests then ran on narrower bounds than the package claims. The rule: the test
  and docs environments carry no `[compat]` entry for a dependency of the root. Test-only bounds
  are unchanged.
